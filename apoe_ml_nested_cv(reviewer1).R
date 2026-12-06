library(caret)
library(nnet)
library(MASS)
library(kernlab)
library(randomForest)
library(readxl)
library(ggplot2)

# ----------------------------------------------------------------------------
# SETTINGS
# ----------------------------------------------------------------------------
file_path     <- NULL            # e.g. "C:/data/analysis_file.xlsx"; NULL = choose
SEED          <- 20261106
TASKS         <- c("four_class") # add "carrier" for APOE4 carrier vs non-carrier
MODELS        <- c("Multinomial", "LDA", "SVM", "RandomForest")

OUTER_FOLDS   <- 5               # outer (evaluation) folds
OUTER_REPEATS <- 10              # outer repeats (new random fold assignment each)
INNER_FOLDS   <- 3               # inner (tuning) folds; small because the
INNER_REPEATS <- 2               # smallest class has only ~4 training members
TUNE_METRIC   <- "BalAcc"        # inner tuning criterion: macro balanced accuracy

N_BOOT        <- 2000            # bootstrap resamples for the intervals
N_SIM         <- 2000            # simulations for the random-guessing references
OUT_DIR       <- "APOE_ML_Results"

if (is.null(file_path)) {
  message("Select the Excel file (ID, genotype code, amyloid, tau)")
  file_path <- file.choose()
}
dir.create(OUT_DIR, showWarnings = FALSE)
writeLines(c(R.version.string, capture.output(sessionInfo())),
           file.path(OUT_DIR, "session_info.txt"))

# ----------------------------------------------------------------------------
# 1. DATA
# ----------------------------------------------------------------------------
raw <- as.data.frame(read_excel(file_path))
dat <- data.frame(ID = as.character(raw[[1]]),
                  Genotype_Code = raw[[2]],
                  Amyloid = as.numeric(raw[[3]]),
                  Tau = as.numeric(raw[[4]]),
                  stringsAsFactors = FALSE)
dat <- dat[complete.cases(dat), ]
if (anyDuplicated(dat$ID) > 0) {
  stop("Some participant IDs appear more than once. Resampling must be at the ",
       "participant level: keep one row per participant before running.")
}

dat$Genotype <- factor(dat$Genotype_Code, levels = c(1, 2, 3, 4),
                       labels = c("APOE23", "APOE33", "APOE34", "APOE44"))
dat$APOE4_Status <- factor(ifelse(dat$Genotype_Code %in% c(1, 2),
                                  "NonCarrier", "Carrier"),
                           levels = c("NonCarrier", "Carrier"))
cat("Participants:", nrow(dat), "(one row each)\n")
print(table(dat$Genotype))

# ----------------------------------------------------------------------------
# 2. METRIC FUNCTIONS (all from a K x K confusion matrix, rows = observed)
# ----------------------------------------------------------------------------
cm_from_codes <- function(o, p, K) {
  matrix(tabulate((o - 1L) * K + p, nbins = K * K), nrow = K, byrow = TRUE)
}

metric_vector <- function(cm, labs) {
  n  <- sum(cm)
  tp <- diag(cm)
  fn <- rowSums(cm) - tp
  fp <- colSums(cm) - tp
  tn <- n - tp - fn - fp
  sens <- ifelse(tp + fn > 0, tp / (tp + fn), NA_real_)
  spec <- ifelse(tn + fp > 0, tn / (tn + fp), NA_real_)
  prec <- ifelse(tp + fp > 0, tp / (tp + fp), NA_real_)
  # F1 is 0 for a class that is never predicted (precision undefined)
  f1 <- ifelse(is.na(sens), NA_real_,
               ifelse(is.na(prec) | (prec + sens) == 0, 0,
                      2 * prec * sens / (prec + sens)))
  bal <- (sens + spec) / 2
  c(accuracy                = sum(tp) / n,
    macro_balanced_accuracy = mean(bal, na.rm = TRUE),
    macro_sensitivity       = mean(sens, na.rm = TRUE),
    macro_specificity       = mean(spec, na.rm = TRUE),
    macro_f1                = mean(f1, na.rm = TRUE),
    setNames(sens, paste0("sensitivity_", labs)),
    setNames(spec, paste0("specificity_", labs)),
    setNames(f1,   paste0("f1_", labs)))
}

# Used by caret for inner-loop tuning: macro balanced accuracy
bal_acc_summary <- function(data, lev = NULL, model = NULL) {
  lev <- levels(data$obs)
  K <- length(lev)
  o <- as.integer(factor(data$obs, levels = lev))
  p <- as.integer(factor(data$pred, levels = lev))
  mv <- metric_vector(cm_from_codes(o, p, K), lev)
  c(BalAcc = unname(mv["macro_balanced_accuracy"]),
    Accuracy = unname(mv["accuracy"]))
}

# Metrics averaged over the outer repeats, for the participants in idx.
# pred_mat: participants x repeats matrix of predicted class codes.
avg_metrics <- function(o, pred_mat, idx, K, labs) {
  vs <- sapply(seq_len(ncol(pred_mat)), function(r) {
    metric_vector(cm_from_codes(o[idx], pred_mat[idx, r], K), labs)
  })
  rowMeans(vs)
}

# Resample participants WITHIN each class (keeps every class present)
strat_boot_idx <- function(o) {
  unlist(lapply(split(seq_along(o), o), function(ii) {
    ii[sample.int(length(ii), length(ii), replace = TRUE)]
  }), use.names = FALSE)
}

# ----------------------------------------------------------------------------
# 3. MODEL SPECIFICATIONS (hyperparameters are tuned in the INNER loop only)
# ----------------------------------------------------------------------------
model_specs <- list(
  Multinomial  = list(method = "multinom",
                      grid = data.frame(decay = c(0, 1e-4, 1e-3, 1e-2, 1e-1)),
                      extra = list(trace = FALSE)),
  LDA          = list(method = "lda", grid = NULL, extra = list()),
  SVM          = list(method = "svmRadial",
                      grid = expand.grid(sigma = c(0.05, 0.25, 1),
                                         C = c(0.5, 2, 8)),
                      extra = list()),
  RandomForest = list(method = "rf",
                      grid = data.frame(mtry = 1:2),
                      extra = list(ntree = 300))
)

# ----------------------------------------------------------------------------
# 4. ONE FULL NESTED-CV ANALYSIS FOR ONE TASK
# ----------------------------------------------------------------------------
run_task <- function(task) {
  cat("\n=====================================================\n")
  cat("TASK:", task, "\n")
  cat("=====================================================\n")

  d <- dat
  d$y <- if (task == "four_class") d$Genotype else d$APOE4_Status
  d <- d[, c("ID", "y", "Amyloid", "Tau")]
  d$y <- droplevels(d$y)
  n <- nrow(d); labs <- levels(d$y); K <- length(labs)
  o <- as.integer(d$y)
  form <- reformulate(c("Amyloid", "Tau"), response = "y")
  cls_counts <- table(d$y)
  print(cls_counts)

  # --- reference levels ------------------------------------------------------
  nir <- max(cls_counts) / n
  cat(sprintf("Majority-class (no-information) rate: %.1f%% | uniform random guessing: %.1f%% | class-proportion random guessing: %.1f%%\n",
              100 * nir, 100 / K, 100 * sum((cls_counts / n)^2)))

  # --- stratified, participant-level outer folds -----------------------------
  set.seed(SEED)
  outer_train <- createMultiFolds(d$y, k = OUTER_FOLDS, times = OUTER_REPEATS)
  fold_names <- names(outer_train)

  # check: within each repeat every participant is in exactly one test fold
  for (r in seq_len(OUTER_REPEATS)) {
    nm_r <- fold_names[grepl(sprintf("Rep%02d$", r), fold_names)]
    test_all <- unlist(lapply(outer_train[nm_r], function(tr) setdiff(seq_len(n), tr)))
    stopifnot(length(test_all) == n, !anyDuplicated(test_all))
  }
  fold_dist <- do.call(rbind, lapply(fold_names, function(nm) {
    tr <- outer_train[[nm]]; te <- setdiff(seq_len(n), tr)
    rbind(
      data.frame(task = task, fold = nm, set = "train", n = length(tr),
                 setNames(as.list(as.integer(table(d$y[tr]))), labs)),
      data.frame(task = task, fold = nm, set = "test", n = length(te),
                 setNames(as.list(as.integer(table(d$y[te]))), labs)))
  }))
  write.csv(fold_dist, file.path(OUT_DIR, paste0(task, "_fold_class_distributions.csv")),
            row.names = FALSE)

  # --- nested CV --------------------------------------------------------------
  oof <- list(); tunes <- list()
  for (ci in seq_along(fold_names)) {
    nm <- fold_names[ci]
    tr <- outer_train[[nm]]
    te <- setdiff(seq_len(n), tr)
    rep_i  <- as.integer(sub(".*Rep", "", nm))
    fold_i <- sub("\\..*", "", nm)

    for (mn in MODELS) {
      sp <- model_specs[[mn]]
      ctrl <- trainControl(method = "repeatedcv", number = INNER_FOLDS,
                           repeats = INNER_REPEATS, classProbs = TRUE,
                           summaryFunction = bal_acc_summary,
                           allowParallel = FALSE)
      set.seed(SEED + ci)          # same inner folds for every model
      fit <- do.call(train, c(
        list(form, data = d[tr, ], method = sp$method,
             preProcess = c("center", "scale"),   # learned on the training fold only
             trControl = ctrl, metric = TUNE_METRIC, tuneGrid = sp$grid),
        sp$extra))
      pred <- predict(fit, newdata = d[te, ])     # test fold scaled with training values
      oof[[length(oof) + 1L]] <- data.frame(
        task = task, model = mn, repeat_id = rep_i, fold = fold_i,
        ID = d$ID[te], obs = d$y[te], pred = pred)
      bt <- fit$bestTune
      tunes[[length(tunes) + 1L]] <- data.frame(
        task = task, model = mn, repeat_id = rep_i, fold = fold_i,
        selected = paste(names(bt), unlist(bt), sep = " = ", collapse = ", "))
    }
    cat(sprintf("  outer fold %d of %d done (%s)\n", ci, length(fold_names), nm))
  }
  oof_df <- do.call(rbind, oof)
  write.csv(oof_df, file.path(OUT_DIR, paste0(task, "_out_of_fold_predictions.csv")),
            row.names = FALSE)
  write.csv(do.call(rbind, tunes),
            file.path(OUT_DIR, paste0(task, "_selected_hyperparameters.csv")),
            row.names = FALSE)

  # --- participants x repeats matrices of out-of-fold predictions ------------
  pred_mats <- lapply(MODELS, function(mn) {
    m <- matrix(NA_integer_, n, OUTER_REPEATS)
    s <- oof_df[oof_df$model == mn, ]
    m[cbind(match(s$ID, d$ID), s$repeat_id)] <- as.integer(factor(s$pred, levels = labs))
    stopifnot(!anyNA(m))
    m
  })
  names(pred_mats) <- MODELS

  # --- metrics with participant-level stratified bootstrap intervals ----------
  res <- list()
  for (mn in MODELS) {
    pm <- pred_mats[[mn]]
    point <- avg_metrics(o, pm, seq_len(n), K, labs)
    per_rep <- sapply(seq_len(OUTER_REPEATS), function(r) {
      metric_vector(cm_from_codes(o, pm[, r], K), labs)
    })
    set.seed(SEED + 1000)
    boot <- replicate(N_BOOT, avg_metrics(o, pm, strat_boot_idx(o), K, labs))
    ci <- apply(boot, 1, quantile, probs = c(0.025, 0.975), na.rm = TRUE)
    res[[mn]] <- data.frame(task = task, model = mn, metric = names(point),
                            estimate = unname(point),
                            ci_lower = ci[1, ], ci_upper = ci[2, ],
                            sd_across_repeats = apply(per_rep, 1, sd),
                            row.names = NULL)
  }
  res_long <- do.call(rbind, res)
  write.csv(res_long, file.path(OUT_DIR, paste0(task, "_results_long.csv")),
            row.names = FALSE)

  # --- reference classifiers on the same metrics -------------------------------
  set.seed(SEED + 2000)
  maj <- which.max(tabulate(o, K))
  prop <- tabulate(o, K) / n
  base_maj <- metric_vector(cm_from_codes(o, rep(maj, n), K), labs)
  base_uni <- rowMeans(replicate(N_SIM, metric_vector(
    cm_from_codes(o, sample.int(K, n, replace = TRUE), K), labs)))
  base_prop <- rowMeans(replicate(N_SIM, metric_vector(
    cm_from_codes(o, sample.int(K, n, replace = TRUE, prob = prop), K), labs)))
  macro_names <- c("accuracy", "macro_balanced_accuracy", "macro_sensitivity",
                   "macro_specificity", "macro_f1")
  base <- data.frame(
    task = task,
    baseline = c("Majority-class rate (no-information rate)",
                 "Uniform random guessing (1 / number of classes)",
                 "Class-proportion random guessing"),
    rbind(base_maj[macro_names], base_uni[macro_names], base_prop[macro_names]),
    row.names = NULL)
  write.csv(base, file.path(OUT_DIR, paste0(task, "_reference_levels.csv")),
            row.names = FALSE)

  # --- formatted summary table --------------------------------------------------
  fmt <- function(e, lo, hi) sprintf("%.3f [%.3f, %.3f]", e, lo, hi)
  summ <- do.call(rbind, lapply(MODELS, function(mn) {
    s <- res_long[res_long$model == mn & res_long$metric %in% macro_names, ]
    g <- function(m) s[s$metric == m, ]
    data.frame(
      Model = mn,
      Accuracy = fmt(g("accuracy")$estimate, g("accuracy")$ci_lower, g("accuracy")$ci_upper),
      Macro_balanced_accuracy = fmt(g("macro_balanced_accuracy")$estimate,
                                    g("macro_balanced_accuracy")$ci_lower,
                                    g("macro_balanced_accuracy")$ci_upper),
      Macro_sensitivity = fmt(g("macro_sensitivity")$estimate,
                              g("macro_sensitivity")$ci_lower, g("macro_sensitivity")$ci_upper),
      Macro_specificity = fmt(g("macro_specificity")$estimate,
                              g("macro_specificity")$ci_lower, g("macro_specificity")$ci_upper),
      Macro_F1 = fmt(g("macro_f1")$estimate, g("macro_f1")$ci_lower, g("macro_f1")$ci_upper),
      Accuracy_CI_lower_above_no_information_rate =
        g("accuracy")$ci_lower > nir,
      stringsAsFactors = FALSE)
  }))
  write.csv(summ, file.path(OUT_DIR, paste0(task, "_summary_table.csv")),
            row.names = FALSE)

  old <- options(width = 220)
  cat("\nNESTED CROSS-VALIDATION RESULTS (", OUTER_FOLDS, "-fold x ",
      OUTER_REPEATS, " repeats; bootstrap 95% intervals)\n", sep = "")
  print(summ, row.names = FALSE)
  cat("\nReference levels (same metrics):\n")
  print(base, row.names = FALSE, digits = 3)

  # per-class sensitivity (so the small class is visible)
  per_class <- res_long[grepl("^sensitivity_", res_long$metric), ]
  per_class$estimate_ci <- fmt(per_class$estimate, per_class$ci_lower, per_class$ci_upper)
  cat("\nPer-class sensitivity:\n")
  print(per_class[, c("model", "metric", "estimate_ci")], row.names = FALSE)
  options(old)

  # --- pooled confusion matrices (counts averaged over repeats) ----------------
  cm_rows <- do.call(rbind, lapply(MODELS, function(mn) {
    pm <- pred_mats[[mn]]
    cm <- Reduce(`+`, lapply(seq_len(OUTER_REPEATS),
                             function(r) cm_from_codes(o, pm[, r], K))) / OUTER_REPEATS
    data.frame(model = mn, Observed = rep(labs, each = K),
               Predicted = rep(labs, times = K), Count = as.vector(t(cm)))
  }))
  write.csv(cm_rows, file.path(OUT_DIR, paste0(task, "_confusion_matrices.csv")),
            row.names = FALSE)
  cm_rows$Observed <- factor(cm_rows$Observed, levels = rev(labs))
  cm_rows$Predicted <- factor(cm_rows$Predicted, levels = labs)
  p_cm <- ggplot(cm_rows, aes(Predicted, Observed, fill = Count)) +
    geom_tile(colour = "white") +
    geom_text(aes(label = sprintf("%.1f", Count)), size = 4) +
    facet_wrap(~ model) +
    labs(title = "Out-of-fold confusion matrices (counts averaged over repeats)",
         x = "Predicted", y = "Observed") +
    theme_classic(base_size = 13)
  ggsave(file.path(OUT_DIR, paste0(task, "_confusion_matrices.png")), p_cm,
         width = 9, height = 7, dpi = 300)

  # --- performance figure with reference lines ---------------------------------
  pl <- res_long[res_long$metric %in% c("accuracy", "macro_balanced_accuracy"), ]
  pl$metric_label <- ifelse(pl$metric == "accuracy", "Accuracy", "Macro balanced accuracy")
  refs <- do.call(rbind, lapply(seq_len(nrow(base)), function(i) {
    data.frame(metric_label = c("Accuracy", "Macro balanced accuracy"),
               value = c(base$accuracy[i], base$macro_balanced_accuracy[i]),
               reference = base$baseline[i])
  }))
  p_perf <- ggplot(pl, aes(model, estimate)) +
    geom_hline(data = refs, aes(yintercept = value, linetype = reference),
               colour = "grey30") +
    geom_errorbar(aes(ymin = ci_lower, ymax = ci_upper), width = 0.15) +
    geom_point(size = 3) +
    facet_wrap(~ metric_label) +
    labs(title = paste("Nested cross-validation performance:", task),
         x = NULL, y = "Estimate (95% bootstrap interval)", linetype = NULL) +
    theme_classic(base_size = 13) +
    theme(legend.position = "bottom", legend.direction = "vertical",
          axis.text.x = element_text(angle = 30, hjust = 1))
  ggsave(file.path(OUT_DIR, paste0(task, "_performance.png")), p_perf,
         width = 10, height = 7, dpi = 300)

  invisible(list(summary = summ, results = res_long, baselines = base))
}

# ----------------------------------------------------------------------------
# 5. RUN
# ----------------------------------------------------------------------------
all_out <- lapply(TASKS, run_task)
names(all_out) <- TASKS

writeLines(c(
  paste("Run:", format(Sys.time(), "%Y-%m-%d %H:%M")),
  R.version.string,
  paste("Participants:", nrow(dat), "(one row per participant; resampling at the participant level)"),
  paste0("Outer evaluation: ", OUTER_FOLDS, "-fold stratified cross-validation repeated ",
         OUTER_REPEATS, " times (caret::createMultiFolds, stratified on the class)."),
  paste0("Inner tuning: ", INNER_FOLDS, "-fold cross-validation repeated ",
         INNER_REPEATS, " times inside each outer training set; criterion = macro balanced accuracy. ",
         "The outer test fold is never used for tuning."),
  "Preprocessing: centering and scaling estimated within each training fold (inner and outer) and applied to the matching validation/test data.",
  "Metrics: each participant is predicted once per outer repeat; metrics are computed on the pooled out-of-fold predictions of each repeat and averaged over repeats.",
  paste0("Intervals: ", N_BOOT, " bootstrap resamples of participants, resampled within class, applied to the repeat-averaged metrics (2.5th and 97.5th percentiles)."),
  "Macro averages are unweighted means over classes. F1 is set to 0 for a class that is never predicted.",
  paste0("Reference levels: majority-class (no-information) rate, uniform random guessing (1 / number of classes), and class-proportion random guessing (", N_SIM, " simulations)."),
  "No variable-importance analysis is reported for any model."),
  file.path(OUT_DIR, "analysis_notes.txt"))
cat("\nResults saved in:", normalizePath(OUT_DIR), "\n")
