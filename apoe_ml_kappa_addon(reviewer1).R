# ----------------------------------------------------------------------------
# SETTINGS
# ----------------------------------------------------------------------------
oof_path <- NULL      # e.g. "APOE_ML_Results/four_class_out_of_fold_predictions.csv"
                      # NULL = choose the file
SEED   <- 20261106
N_BOOT <- 2000

if (is.null(oof_path)) {
  message("Select the *_out_of_fold_predictions.csv file")
  oof_path <- file.choose()
}

# ----------------------------------------------------------------------------
# 1. READ AND CHECK THE PREDICTIONS
# ----------------------------------------------------------------------------
oof <- read.csv(oof_path, stringsAsFactors = FALSE)
need <- c("task", "model", "repeat_id", "ID", "obs", "pred")
if (!all(need %in% names(oof))) {
  stop("The file must contain the columns: ", paste(need, collapse = ", "))
}
task <- unique(oof$task)
if (length(task) != 1) stop("The file contains more than one task.")
out_dir <- dirname(oof_path)

labs <- sort(unique(c(oof$obs, oof$pred)))     
K <- length(labs)

first <- oof[!duplicated(oof$ID), ]          
ids <- first$ID
o <- as.integer(factor(first$obs, levels = labs))
same_obs <- factor(oof$obs, levels = labs) ==
  factor(first$obs[match(oof$ID, first$ID)], levels = labs)
if (!all(same_obs)) stop("A participant has different observed classes in different rows.")

models  <- unique(oof$model)
rep_ids <- sort(unique(oof$repeat_id))
R <- length(rep_ids)
cat("Task:", task, "| participants:", length(ids), "| models:",
    paste(models, collapse = ", "), "| repeats:", R, "\n")

pm_list <- lapply(models, function(mn) {
  s <- oof[oof$model == mn, ]
  if (nrow(s) != length(ids) * R) {
    stop("Model ", mn, ": expected one prediction per participant per repeat (",
         length(ids) * R, " rows) but found ", nrow(s), ".")
  }
  m <- matrix(NA_integer_, length(ids), R)
  m[cbind(match(s$ID, ids), match(s$repeat_id, rep_ids))] <-
    as.integer(factor(s$pred, levels = labs))
  if (anyNA(m)) stop("Model ", mn, ": some participants are missing a prediction.")
  m
})
names(pm_list) <- models

# ----------------------------------------------------------------------------
# 2. KAPPA
# ----------------------------------------------------------------------------
cm_from_codes <- function(o, p, K) {
  matrix(tabulate((o - 1L) * K + p, nbins = K * K), nrow = K, byrow = TRUE)
}

kappa_from_cm <- function(cm) {
  n  <- sum(cm)
  po <- sum(diag(cm)) / n
  pe <- sum(rowSums(cm) * colSums(cm)) / n^2
  if (pe >= 1) return(NA_real_)
  (po - pe) / (1 - pe)
}

accuracy_from_cm <- function(cm) sum(diag(cm)) / sum(cm)

kappa_by_repeat <- function(o, pm, idx, K) {
  vapply(seq_len(ncol(pm)), function(r) {
    kappa_from_cm(cm_from_codes(o[idx], pm[idx, r], K))
  }, numeric(1))
}

strat_boot_idx <- function(o) {
  unlist(lapply(split(seq_along(o), o), function(ii) {
    ii[sample.int(length(ii), length(ii), replace = TRUE)]
  }), use.names = FALSE)
}

res <- do.call(rbind, lapply(models, function(mn) {
  pm <- pm_list[[mn]]
  per_rep <- kappa_by_repeat(o, pm, seq_along(o), K)
  set.seed(SEED + 1000)
  boot <- replicate(N_BOOT, mean(kappa_by_repeat(o, pm, strat_boot_idx(o), K),
                                 na.rm = TRUE))
  ci <- quantile(boot, c(0.025, 0.975), na.rm = TRUE)
  data.frame(task = task, model = mn, metric = "cohens_kappa",
             estimate = mean(per_rep, na.rm = TRUE),
             ci_lower = unname(ci[1]), ci_upper = unname(ci[2]),
             sd_across_repeats = sd(per_rep), row.names = NULL)
}))

# ----------------------------------------------------------------------------
# 3. SAVE (new files; originals are left alone)
# ----------------------------------------------------------------------------
write.csv(res, file.path(out_dir, paste0(task, "_kappa_results.csv")), row.names = FALSE)

long_path <- file.path(out_dir, paste0(task, "_results_long.csv"))
if (file.exists(long_path)) {
  long <- read.csv(long_path, stringsAsFactors = FALSE)

  for (mn in models) {
    acc <- mean(vapply(seq_len(R), function(r) {
      accuracy_from_cm(cm_from_codes(o, pm_list[[mn]][, r], K))
    }, numeric(1)))
    old <- long$estimate[long$model == mn & long$metric == "accuracy"]
    if (length(old) == 1 && abs(acc - old) > 1e-6) {
      warning("Accuracy for ", mn, " recomputed from the predictions (",
              round(acc, 4), ") differs from the saved results (", round(old, 4), ").")
    }
  }
  write.csv(rbind(long, res[, names(long)]),
            file.path(out_dir, paste0(task, "_results_long_with_kappa.csv")),
            row.names = FALSE)
}

sum_path <- file.path(out_dir, paste0(task, "_summary_table.csv"))
if (file.exists(sum_path)) {
  summ <- read.csv(sum_path, stringsAsFactors = FALSE)
  k_txt <- setNames(sprintf("%.3f [%.3f, %.3f]", res$estimate, res$ci_lower, res$ci_upper),
                    res$model)
  summ$Cohens_kappa <- unname(k_txt[summ$Model])
  write.csv(summ, file.path(out_dir, paste0(task, "_summary_table_with_kappa.csv")),
            row.names = FALSE)
}

# ----------------------------------------------------------------------------
# 4. PRINT
# ----------------------------------------------------------------------------
show <- data.frame(
  Model = res$model,
  Kappa = sprintf("%.3f", res$estimate),
  CI_95 = sprintf("[%.3f, %.3f]", res$ci_lower, res$ci_upper),
  SD_across_repeats = sprintf("%.3f", res$sd_across_repeats),
  Interval_includes_0 = res$ci_lower <= 0 & res$ci_upper >= 0)
cat("\nCOHEN'S KAPPA (mean over", R, "outer repeats; bootstrap 95% interval)\n")
print(show, row.names = FALSE)
cat("\nFiles written to:", normalizePath(out_dir), "\n")
