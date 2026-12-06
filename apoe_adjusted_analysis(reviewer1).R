library(readxl)
library(car)
library(effectsize)

# ----------------------------------------------------------------------------
# SETTINGS
# ----------------------------------------------------------------------------
merged_amyloid_path   <- NULL    # merged file for the amyloid analysis; NULL = choose
merged_tau_path       <- NULL    # merged file for the tau analysis
USE_SEPARATE_TAU_FILE <- FALSE   # FALSE = use the same merged file for both
                                 # outcomes; TRUE = you will be asked for a
                                 # second (tau-run) merged file

# Column names. NULL = find automatically by name; set a name to override.
COL_ALLELE   <- NULL   # allele score / genotype column
COL_AMYLOID  <- NULL
COL_TAU      <- NULL
COL_SEX      <- NULL
COL_AGE      <- NULL
COL_EDU      <- NULL
COL_SCANDATE <- NULL   # default: SCANDATE
COL_LESION   <- NULL   # default: WM_LESION_FRACTION

# Covariates in the adjusted models (internal names: Sex, Age, Education,
# ScanYear, Lesion). Delete any you do not want.
COVARIATES   <- c("Sex", "Age", "Education", "ScanYear", "Lesion")

SCAN_YEAR_AS <- "numeric"  # "numeric" = year as one number (1 df);
                           # "factor"  = each year its own level, ordered
                           #             chronologically (earliest = reference)
LOG_LESION   <- TRUE       # TRUE = log of the lesion fraction (lesion measures
                           # are skewed); FALSE = lesion fraction in percent
SEX_LABELS   <- NULL       # optional recode, e.g. c("1" = "Male", "2" = "Female")

CONF_LEVEL        <- 0.95
CORRECTION_METHOD <- "holm"   # applied within each version (see notes at end)
OUT_DIR           <- "APOE_Adjusted_Results"

GENO_LEVELS <- c("3/3", "2/3", "3/4", "4/4")   # first level = reference
VERSIONS    <- c("Unadjusted (all patients)",
                 "Unadjusted (adjusted-model sample)",
                 "Adjusted")

if (is.null(merged_amyloid_path)) {
  message("Select the MERGED file for the AMYLOID analysis")
  merged_amyloid_path <- file.choose()
}
if (is.null(merged_tau_path)) {
  if (USE_SEPARATE_TAU_FILE) {
    message("Select the MERGED file for the TAU analysis")
    merged_tau_path <- file.choose()
  } else {
    merged_tau_path <- merged_amyloid_path
  }
}
dir.create(OUT_DIR, showWarnings = FALSE)
writeLines(c(R.version.string, capture.output(sessionInfo())),
           file.path(OUT_DIR, "session_info.txt"))

# Direction labels (written into every results row)
DIR_GENO <- "Difference = genotype minus 3/3 reference"
DIR_LIN  <- "Slope = change in outcome per +1 APOE4 allele"
DIR_CAT  <- "Difference = genotype minus 3/3 reference (0 alleles)"
DIR_CAR  <- "Difference = APOE4 carrier minus 3/3 non-carrier"
DIR_NONE <- "Omnibus (no direction)"

# ----------------------------------------------------------------------------
# HELPERS: reading and recoding
# ----------------------------------------------------------------------------
`%||%` <- function(a, b) if (is.null(a)) b else a

read_merged <- function(path) {
  ext <- tolower(tools::file_ext(path))
  if (ext %in% c("xlsx", "xls", "xlsm")) {
    as.data.frame(read_excel(path))
  } else if (ext %in% c("csv", "txt")) {
    read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
  } else {
    stop("Unsupported file type: ", ext, " (use .csv or .xlsx)")
  }
}

detect_col <- function(df, pattern, label) {
  hits <- grep(pattern, names(df), ignore.case = TRUE, value = TRUE)
  if (length(hits) == 1) return(hits)
  stop(if (length(hits) == 0) "Could not find" else "More than one column matches",
       " the ", label, " column",
       if (length(hits) > 1) paste0(" (", paste(hits, collapse = ", "), ")"),
       ". Columns present: ", paste(names(df), collapse = ", "),
       ". Set the matching COL_ setting at the top of the script.")
}

# Reads ISO dates, US dates (m/d/Y) and Excel serial numbers
parse_date_flex <- function(x) {
  x <- trimws(as.character(x))
  x[x %in% c("", "NA", "N/A")] <- NA
  out <- rep(as.Date(NA), length(x))
  is_num <- !is.na(x) & grepl("^[0-9]+(\\.[0-9]+)?$", x)
  out[is_num] <- as.Date(as.numeric(x[is_num]), origin = "1899-12-30")
  for (fmt in c("%Y-%m-%d", "%m/%d/%Y", "%Y/%m/%d", "%d-%b-%Y")) {
    idx <- is.na(out) & !is.na(x) & !is_num
    if (any(idx)) out[idx] <- as.Date(x[idx], format = fmt)
  }
  out
}

# Allele score -> genotype text "2/3","3/3","3/4","4/4" (others stay as found).
# Accepts "3/4", "34", "e3/e4", or the 1-4 code (1=2/3, 2=3/3, 3=3/4, 4=4/4).
parse_allele <- function(x) {
  digits <- gsub("[^0-9]", "", trimws(as.character(x)))
  digits[digits == ""] <- NA
  n2 <- sum(nchar(digits) == 2, na.rm = TRUE)
  n1 <- sum(nchar(digits) == 1, na.rm = TRUE)
  if (n2 >= n1) {                       # text style: 33, 34, 3/4, e3/e4
    ok <- !is.na(digits) & grepl("^[234]{2}$", digits)
    a <- suppressWarnings(as.integer(substr(digits, 1, 1)))
    b <- suppressWarnings(as.integer(substr(digits, 2, 2)))
    return(ifelse(ok, paste0(pmin(a, b), "/", pmax(a, b)), NA_character_))
  }
  present <- unique(digits[!is.na(digits)])      # code style: 1..4
  if ("0" %in% present || !any(c("3", "4") %in% present)) {
    stop("The allele score looks like an APOE4 allele COUNT (0/1/2) or is ",
         "ambiguous. This script needs the genotype: either text (3/4) or the ",
         "1-4 code (1 = 2/3, 2 = 3/3, 3 = 3/4, 4 = 4/4), because 2/3 and 3/3 ",
         "both have zero APOE4 alleles. Values found: ",
         paste(sort(present), collapse = ", "))
  }
  unname(c("1" = "2/3", "2" = "3/3", "3" = "3/4", "4" = "4/4")[digits])
}

# Build the analysis data for one outcome from one merged file
build_data <- function(path, outcome_label, outcome_pattern, outcome_col) {
  raw <- read_merged(path)
  col_allele <- COL_ALLELE %||% detect_col(raw, "allele|genotype|apoe", "allele score")
  col_y      <- outcome_col %||% detect_col(raw, outcome_pattern, outcome_label)

  d <- data.frame(ID = raw[[1]], stringsAsFactors = FALSE)
  d$Y <- suppressWarnings(as.numeric(raw[[col_y]]))
  d$Genotype_chr <- parse_allele(raw[[col_allele]])
  d$Genotype <- factor(d$Genotype_chr, levels = GENO_LEVELS)

  if ("Sex" %in% COVARIATES) {
    sx <- trimws(as.character(raw[[COL_SEX %||% detect_col(raw, "sex|gender", "sex")]]))
    if (!is.null(SEX_LABELS)) sx <- unname(SEX_LABELS[sx])
    d$Sex <- factor(sx)
  }
  if ("Age" %in% COVARIATES) {
    d$Age <- suppressWarnings(as.numeric(raw[[COL_AGE %||% detect_col(raw, "^age", "age")]]))
  }
  if ("Education" %in% COVARIATES) {
    d$Education <- suppressWarnings(as.numeric(raw[[COL_EDU %||% detect_col(raw, "edu", "education")]]))
  }
  if ("ScanYear" %in% COVARIATES) {
    dt <- parse_date_flex(raw[[COL_SCANDATE %||% detect_col(raw, "^scandate$", "SCANDATE")]])
    yr <- as.integer(format(dt, "%Y"))
    d$ScanYear <- if (SCAN_YEAR_AS == "factor") {
      factor(yr, levels = sort(unique(yr[!is.na(yr)])))   # chronological order
    } else {
      yr
    }
  }
  if ("Lesion" %in% COVARIATES) {
    les <- suppressWarnings(as.numeric(
      raw[[COL_LESION %||% detect_col(raw, "^wm_lesion_fraction$", "lesion fraction")]]))
    d$Lesion <- if (LOG_LESION) {
      les[!is.na(les) & les <= 0] <- NA        # log needs positive values
      log(les)
    } else {
      100 * les                                # percent of cerebral white matter
    }
  }

  # APOE4 variables. 2/3 is left missing in the dosage and carrier variables,
  # so those models automatically exclude 2/3.
  d$e4_dosage <- unname(c("3/3" = 0, "3/4" = 1, "4/4" = 2)[as.character(d$Genotype)])
  d$Genotype_Dosage <- factor(as.character(d$Genotype), levels = c("3/3", "3/4", "4/4"))
  d$e4_carrier <- factor(
    ifelse(d$Genotype == "3/3", "Non-carrier",
           ifelse(d$Genotype %in% c("3/4", "4/4"), "APOE4 carrier", NA)),
    levels = c("Non-carrier", "APOE4 carrier"))

  d_all <- d[!is.na(d$Y) & !is.na(d$Genotype), , drop = FALSE]
  d_cc  <- d_all[complete.cases(d_all[, COVARIATES, drop = FALSE]), , drop = FALSE]

  miss <- vapply(COVARIATES, function(cv) sum(is.na(d_all[[cv]])), numeric(1))
  flow <- data.frame(
    outcome = outcome_label, file = basename(path),
    rows_in_file = nrow(raw),
    with_outcome_and_genotype = nrow(d_all),
    complete_cases_for_adjusted_models = nrow(d_cc),
    dropped_for_missing_covariates = nrow(d_all) - nrow(d_cc))
  for (cv in COVARIATES) flow[[paste0("missing_", cv)]] <- miss[[cv]]

  counts <- rbind(
    data.frame(outcome = outcome_label, sample = "all patients",
               as.data.frame(table(Genotype = d_all$Genotype_chr), responseName = "n")),
    data.frame(outcome = outcome_label, sample = "adjusted-model sample",
               as.data.frame(table(Genotype = d_cc$Genotype_chr), responseName = "n")))

  list(all = d_all, cc = d_cc, flow = flow, counts = counts)
}

# ----------------------------------------------------------------------------
# HELPERS: models and results
# ----------------------------------------------------------------------------
coef_table <- function(fit) {
  cf <- summary(fit)$coefficients
  ci <- confint(fit, level = CONF_LEVEL)[rownames(cf), , drop = FALSE]
  data.frame(term = rownames(cf), estimate = cf[, "Estimate"],
             se = cf[, "Std. Error"], df = fit$df.residual,
             ci_lower = ci[, 1], ci_upper = ci[, 2],
             statistic = cf[, "t value"], p_value = cf[, "Pr(>|t|)"],
             row.names = NULL, stringsAsFactors = FALSE)
}

mk <- function(outcome, model, version, kind, estimate_type, contrast,
               direction, n, estimate = NA_real_, se = NA_real_, df = NA_real_,
               df_den = NA_real_, ci_lower = NA_real_, ci_upper = NA_real_,
               statistic = NA_real_, p_value = NA_real_) {
  data.frame(outcome = outcome, model = model, version = version, kind = kind,
             estimate_type = estimate_type, contrast = contrast,
             direction = direction, n = n, estimate = estimate, se = se,
             df = df, df_den = df_den, ci_lower = ci_lower, ci_upper = ci_upper,
             statistic = statistic, p_value = p_value, stringsAsFactors = FALSE)
}

fit_model <- function(d, term, adjusted) {
  covs <- if (adjusted && length(COVARIATES) > 0) paste0("`", COVARIATES, "`") else NULL
  lm(as.formula(paste("Y ~", paste(c(term, covs), collapse = " + "))), data = d)
}

lm_rows <- function(outcome, version, sp, fit) {
  ct <- coef_table(fit)
  ct <- ct[ct$term %in% names(sp$labels), , drop = FALSE]
  if (nrow(ct) == 0) return(NULL)
  mk(outcome, sp$name, version, "estimate", sp$estimate_type,
     unname(sp$labels[ct$term]), sp$direction, nobs(fit),
     estimate = ct$estimate, se = ct$se, df = ct$df, ci_lower = ct$ci_lower,
     ci_upper = ct$ci_upper, statistic = ct$statistic, p_value = ct$p_value)
}

# Omnibus type-II F test + partial eta-squared with a TWO-SIDED 95% CI
omnibus_rows <- function(outcome, version, sp, fit) {
  tab <- car::Anova(fit, type = 2)
  if (!(sp$term %in% rownames(tab))) return(NULL)
  f <- tab[sp$term, "F value"]; d1 <- tab[sp$term, "Df"]; d2 <- tab["Residuals", "Df"]
  out <- mk(outcome, paste(sp$name, "- omnibus"), version, "omnibus F", "F test",
            paste("Overall effect of", sp$term), DIR_NONE, nobs(fit),
            statistic = f, df = d1, df_den = d2, p_value = tab[sp$term, "Pr(>F)"])
  es <- tryCatch(effectsize::F_to_eta2(f, d1, d2, ci = CONF_LEVEL,
                                       alternative = "two.sided"),
                 error = function(e) NULL)
  if (!is.null(es)) {
    out <- rbind(out, mk(outcome, paste(sp$name, "- omnibus"), version,
                         "effect size", "Partial eta squared",
                         paste("Overall effect of", sp$term), DIR_NONE, nobs(fit),
                         estimate = es$Eta2_partial, ci_lower = es$CI_low,
                         ci_upper = es$CI_high))
  }
  out
}

specs <- list(
  list(key = "geno", name = "Genotype model", term = "Genotype", omnibus = TRUE,
       estimate_type = "Mean difference", direction = DIR_GENO,
       labels = c("Genotype2/3" = "2/3 - 3/3 (reference)",
                  "Genotype3/4" = "3/4 - 3/3 (reference)",
                  "Genotype4/4" = "4/4 - 3/3 (reference)")),
  list(key = "lin", name = "Linear dosage model", term = "e4_dosage", omnibus = FALSE,
       estimate_type = "Slope (per allele)", direction = DIR_LIN,
       labels = c("e4_dosage" = "Per additional APOE4 allele (0, 1, 2)")),
  list(key = "cat", name = "Categorical dosage model", term = "Genotype_Dosage",
       omnibus = FALSE, estimate_type = "Mean difference", direction = DIR_CAT,
       labels = c("Genotype_Dosage3/4" = "3/4 - 3/3 (reference)",
                  "Genotype_Dosage4/4" = "4/4 - 3/3 (reference)")),
  list(key = "car", name = "APOE4 carrier model", term = "e4_carrier",
       omnibus = FALSE, estimate_type = "Mean difference", direction = DIR_CAR,
       labels = c("e4_carrierAPOE4 carrier" = "APOE4 carrier - 3/3 non-carrier"))
)

vif_rows <- function(outcome, sp, fit) {
  v <- tryCatch(car::vif(fit), error = function(e) NULL)
  if (is.null(v)) return(NULL)
  if (is.matrix(v)) {
    data.frame(outcome = outcome, model = sp$name, term = rownames(v),
               GVIF = v[, "GVIF"], Df = v[, "Df"],
               GVIF_adjusted = v[, ncol(v)], row.names = NULL)
  } else {
    data.frame(outcome = outcome, model = sp$name, term = names(v), GVIF = v,
               Df = 1, GVIF_adjusted = sqrt(v), row.names = NULL)
  }
}

diag_row <- function(outcome, sp, fit) {
  n <- nobs(fit)
  cd <- cooks.distance(fit)
  data.frame(
    outcome = outcome, model = sp$name, n = n,
    max_cooks_distance = max(cd), n_cooks_above_4_over_n = sum(cd > 4 / n),
    shapiro_p_residuals = if (n >= 3 && n <= 5000) shapiro.test(residuals(fit))$p.value else NA_real_,
    breusch_pagan_p = tryCatch(car::ncvTest(fit)$p, error = function(e) NA_real_))
}

robust_rows <- function(outcome, sp, fit) {
  if (!(requireNamespace("sandwich", quietly = TRUE) &&
        requireNamespace("lmtest", quietly = TRUE))) return(NULL)
  vc <- sandwich::vcovHC(fit, type = "HC3")
  ct <- lmtest::coeftest(fit, vcov. = vc)
  ci <- lmtest::coefci(fit, vcov. = vc, level = CONF_LEVEL)
  tt <- intersect(names(sp$labels), rownames(ct))
  if (length(tt) == 0) return(NULL)
  data.frame(outcome = outcome, model = sp$name, contrast = unname(sp$labels[tt]),
             estimate = ct[tt, "Estimate"], se_HC3 = ct[tt, "Std. Error"],
             ci_lower_HC3 = ci[tt, 1], ci_upper_HC3 = ci[tt, 2],
             p_HC3 = ct[tt, "Pr(>|t|)"], row.names = NULL)
}

# ----------------------------------------------------------------------------
# 1. BUILD THE DATA
# ----------------------------------------------------------------------------
datasets <- list(
  Amyloid = build_data(merged_amyloid_path, "Amyloid", "amyloid", COL_AMYLOID),
  Tau     = build_data(merged_tau_path,     "Tau",     "tau",     COL_TAU)
)

flow   <- do.call(rbind, lapply(datasets, function(x) x$flow))
counts <- do.call(rbind, lapply(datasets, function(x) x$counts))
write.csv(flow, file.path(OUT_DIR, "sample_flow.csv"), row.names = FALSE)
write.csv(counts, file.path(OUT_DIR, "genotype_counts_by_sample.csv"), row.names = FALSE)
print(flow, row.names = FALSE)
print(counts, row.names = FALSE)

# ----------------------------------------------------------------------------
# 2. FIT EVERYTHING
# ----------------------------------------------------------------------------
rows <- list(); vifs <- list(); diags <- list(); robust <- list(); covfx <- list()
add <- function(x) if (!is.null(x)) rows[[length(rows) + 1L]] <<- x

for (outcome in names(datasets)) {
  d_all <- datasets[[outcome]]$all
  d_cc  <- datasets[[outcome]]$cc
  if (nrow(d_cc) < 20) {
    warning("Only ", nrow(d_cc), " complete cases for ", outcome,
            "; adjusted models may be unreliable.")
  }
  data_by_version <- list(d_all, d_cc, d_cc)
  adjusted_flag   <- c(FALSE, FALSE, TRUE)

  for (i in seq_along(VERSIONS)) {
    v <- VERSIONS[i]
    fits <- lapply(specs, function(sp) fit_model(data_by_version[[i]], sp$term, adjusted_flag[i]))
    names(fits) <- vapply(specs, function(sp) sp$key, character(1))

    for (sp in specs) {
      fit <- fits[[sp$key]]
      add(lm_rows(outcome, v, sp, fit))
      if (sp$omnibus) add(omnibus_rows(outcome, v, sp, fit))
    }

    # linearity of dosage: linear vs categorical on the same patients
    an <- anova(fits$lin, fits$cat)
    add(mk(outcome, "Linearity of dosage (linear vs categorical)", v,
           "diagnostic", "F test (model comparison)", "Departure from linear dosage",
           DIR_NONE, nobs(fits$cat), statistic = an[2, "F"], df = an[2, "Df"],
           df_den = an[2, "Res.Df"], p_value = an[2, "Pr(>F)"]))

    if (adjusted_flag[i]) {                       # checks on the adjusted models
      for (sp in specs) {
        fit <- fits[[sp$key]]
        vifs[[length(vifs) + 1L]]     <- vif_rows(outcome, sp, fit)
        diags[[length(diags) + 1L]]   <- diag_row(outcome, sp, fit)
        robust[[length(robust) + 1L]] <- robust_rows(outcome, sp, fit)
        ct <- coef_table(fit)
        keep <- grepl(paste0("^(", paste(COVARIATES, collapse = "|"), ")"), ct$term)
        if (any(keep)) {
          covfx[[length(covfx) + 1L]] <- cbind(outcome = outcome, model = sp$name,
                                               n = nobs(fit), ct[keep, , drop = FALSE])
        }
      }
    }
  }
}

master <- do.call(rbind, rows)

# ----------------------------------------------------------------------------
# 3. MULTIPLICITY: Holm within each version
# ----------------------------------------------------------------------------
master$p_adjusted <- NA_real_
family_sizes <- c()
for (v in VERSIONS) {
  idx <- master$version == v & master$kind %in% c("estimate", "omnibus F") &
    !is.na(master$p_value)
  master$p_adjusted[idx] <- p.adjust(master$p_value[idx], method = CORRECTION_METHOD)
  family_sizes[v] <- sum(idx)
}

# ----------------------------------------------------------------------------
# 4. SIDE-BY-SIDE TABLE
# ----------------------------------------------------------------------------
est <- master[master$kind == "estimate", ]
key <- c("outcome", "model", "contrast")
pick <- function(ver, suffix) {
  x <- est[est$version == ver, c(key, "n", "estimate", "se", "ci_lower", "ci_upper",
                                 "p_value", "p_adjusted")]
  names(x)[-(1:3)] <- paste0(names(x)[-(1:3)], "_", suffix)
  x
}
side <- Reduce(function(a, b) merge(a, b, by = key, all = TRUE, sort = FALSE),
               list(pick(VERSIONS[1], "unadj_all"), pick(VERSIONS[2], "unadj_cc"),
                    pick(VERSIONS[3], "adj")))
side <- side[order(match(side$outcome, names(datasets)),
                   match(side$model, vapply(specs, function(s) s$name, character(1))),
                   match(side$contrast, unique(est$contrast))), ]
side$pct_change_adj_vs_unadj_cc <-
  100 * (side$estimate_adj - side$estimate_unadj_cc) / abs(side$estimate_unadj_cc)
direction_lookup <- unique(est[, c("model", "direction")])
side$direction <- direction_lookup$direction[match(side$model, direction_lookup$model)]

fmt_p <- function(p) ifelse(is.na(p), "NA", ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
fmt_cell <- function(e, s, lo, hi, p, pa) {
  sprintf("%.4f (SE %.4f); 95%% CI %.4f to %.4f; p = %s; Holm p = %s",
          e, s, lo, hi, fmt_p(p), fmt_p(pa))
}
side_fmt <- data.frame(
  Outcome  = side$outcome, Model = side$model, Contrast = side$contrast,
  Direction = side$direction,
  n_unadjusted = side$n_unadj_cc, n_adjusted = side$n_adj,
  Unadjusted_same_sample = fmt_cell(side$estimate_unadj_cc, side$se_unadj_cc,
                                    side$ci_lower_unadj_cc, side$ci_upper_unadj_cc,
                                    side$p_value_unadj_cc, side$p_adjusted_unadj_cc),
  Adjusted = fmt_cell(side$estimate_adj, side$se_adj, side$ci_lower_adj,
                      side$ci_upper_adj, side$p_value_adj, side$p_adjusted_adj),
  Percent_change = round(side$pct_change_adj_vs_unadj_cc, 1),
  Unadjusted_all_patients = fmt_cell(side$estimate_unadj_all, side$se_unadj_all,
                                     side$ci_lower_unadj_all, side$ci_upper_unadj_all,
                                     side$p_value_unadj_all, side$p_adjusted_unadj_all),
  n_all_patients = side$n_unadj_all,
  stringsAsFactors = FALSE)

# ----------------------------------------------------------------------------
# 5. SAVE
# ----------------------------------------------------------------------------
write.csv(master, file.path(OUT_DIR, "results_long.csv"), row.names = FALSE)
write.csv(side, file.path(OUT_DIR, "side_by_side.csv"), row.names = FALSE)
write.csv(side_fmt, file.path(OUT_DIR, "side_by_side_formatted.csv"), row.names = FALSE)
write.csv(do.call(rbind, covfx), file.path(OUT_DIR, "adjusted_covariate_effects.csv"),
          row.names = FALSE)
write.csv(do.call(rbind, vifs), file.path(OUT_DIR, "vif.csv"), row.names = FALSE)
write.csv(do.call(rbind, diags), file.path(OUT_DIR, "model_diagnostics.csv"),
          row.names = FALSE)
if (length(robust) > 0 && !all(vapply(robust, is.null, logical(1)))) {
  write.csv(do.call(rbind, robust), file.path(OUT_DIR, "robust_hc3_adjusted.csv"),
            row.names = FALSE)
}

writeLines(c(
  paste("Run:", format(Sys.time(), "%Y-%m-%d %H:%M")),
  R.version.string,
  paste("Amyloid file:", basename(merged_amyloid_path)),
  paste("Tau file:", basename(merged_tau_path)),
  paste("Covariates:", paste(COVARIATES, collapse = ", ")),
  paste("Scan year coded as:", SCAN_YEAR_AS,
        if (SCAN_YEAR_AS == "factor") "(chronological levels, earliest = reference)" else ""),
  paste("Lesion fraction entered as:",
        if (LOG_LESION) "natural log of the fraction" else "percent of cerebral white matter"),
  "Missing data: complete cases for the adjusted models; the middle unadjusted version uses the same patients.",
  "Genotype models use 2/3, 3/3, 3/4, 4/4 (reference 3/3); dosage and carrier models exclude 2/3.",
  paste0(CORRECTION_METHOD, " correction applied within each version. Family sizes: ",
         paste(names(family_sizes), family_sizes, sep = " = ", collapse = "; "), "."),
  "Percent_change = (adjusted - unadjusted same sample) / |unadjusted same sample| x 100.",
  "Direction: see the 'direction' column; all differences are comparison group minus reference."),
  file.path(OUT_DIR, "analysis_notes.txt"))

# ----------------------------------------------------------------------------
# 6. PRINT
# ----------------------------------------------------------------------------
old_width <- options(width = 200)
cat("\nUNADJUSTED (same patients) vs ADJUSTED\n")
show <- data.frame(
  Outcome = side$outcome, Model = side$model, Contrast = side$contrast,
  n = side$n_adj,
  Unadj_est = sprintf("%.4f", side$estimate_unadj_cc),
  Unadj_CI = sprintf("%.4f to %.4f", side$ci_lower_unadj_cc, side$ci_upper_unadj_cc),
  Unadj_p = fmt_p(side$p_value_unadj_cc),
  Adj_est = sprintf("%.4f", side$estimate_adj),
  Adj_CI = sprintf("%.4f to %.4f", side$ci_lower_adj, side$ci_upper_adj),
  Adj_p = fmt_p(side$p_value_adj), Adj_Holm_p = fmt_p(side$p_adjusted_adj),
  Pct_change = round(side$pct_change_adj_vs_unadj_cc, 1))
print(show, row.names = FALSE)
cat("\nHolm family sizes:", paste(names(family_sizes), family_sizes, sep = " = ",
                                   collapse = "; "), "\n")
cat("Results saved in:", normalizePath(OUT_DIR), "\n")
options(old_width)
