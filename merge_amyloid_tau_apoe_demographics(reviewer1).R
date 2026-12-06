# ============================================================================
# MERGE THE AMYLOID, TAU, APOE AND DEMOGRAPHICS SPREADSHEETS INTO ONE FILE
# ============================================================================
# You are prompted for FOUR spreadsheets, in this order:
#   1. the AMYLOID spreadsheet       (CEREBRAL_WHITE_MATTER_SUVR -> "Amyloid-Value")
#   2. the TAU spreadsheet           (CEREBRAL_WHITE_MATTER_SUVR -> "Tau-Value")
#   3. the APOE spreadsheet          (needs PTID and genotype)
#   4. the DEMOGRAPHICS spreadsheet  (needs PTID, and any of SEX, AGE, EDUCATION)
#
# The script
#   - keeps only rows with VISCODE = 4_init, TRACER = FTP or FBP, and
#     IMAGE_RESOLUTION containing 6mm (applied to the amyloid and tau files);
#   - merges amyloid, tau and APOE on PTID (and on VISCODE as well when a
#     PTID appears more than once), and renames PTID to "Subject ID";
#   - recodes genotype: 2/3 = 1, 3/3 = 2, 3/4 = 3, 4/4 = 4, and renames the
#     column "Allele Score";
#   - keeps only "Subject ID", "Allele Score", "Amyloid-Value", "Tau-Value";
#   - THEN, after that participant selection is final, looks in the
#     DEMOGRAPHICS spreadsheet for columns named SEX, AGE and EDUCATION
#     (whichever of the three are present) and adds them as extra columns
#     for the participants already selected -- it does not change who is
#     kept or dropped;
#   - saves the result as an Excel spreadsheet.
#
# NOTHING IS PRINTED THAT CONTAINS PARTICIPANT IDs: the console and log show
# row counts and genotype counts only.
# The output file contains participant-level data. Keep it secure and do not
# share it or paste it into other tools (see the ADNI Data Use Agreement).
# ============================================================================

library(readxl)

# ----------------------------------------------------------------------------
# SETTINGS
# ----------------------------------------------------------------------------
amyloid_path     <- NULL    # NULL = you will be asked to choose the file
tau_path         <- NULL
apoe_path        <- NULL
demographics_path <- NULL
OUTPUT_FILE      <- "merged_amyloid_tau_apoe_demographics.xlsx"  # saved in the working folder

KEEP_VISCODE            <- "4_init"
KEEP_TRACERS            <- c("FTP", "FBP")
KEEP_RESOLUTION_PATTERN <- "6\\s*mm"     # matches 6mm, 6MM, 6 mm

# "inner" = keep only participants present in all three (amyloid/tau/APOE) spreadsheets
# "full"  = keep everyone; cells are blank where a spreadsheet has no data
# (this setting does NOT affect demographics -- see Section 6: demographics
# are matched onto whichever participants this merge already selected)
MERGE_TYPE     <- "inner"

# If a PTID still has several rows in one spreadsheet after the filters, keep
# the "earliest" or the "latest" scan (needs a SCANDATE column; otherwise the
# first row is kept). Also used to resolve repeat rows in the demographics
# spreadsheet (e.g. AGE recorded at more than one visit).
DUPLICATE_RULE <- "earliest"

if (is.null(amyloid_path)) {
  message("STEP 1 of 4: select the AMYLOID spreadsheet")
  amyloid_path <- file.choose()
}
if (is.null(tau_path)) {
  message("STEP 2 of 4: select the TAU spreadsheet")
  tau_path <- file.choose()
}
if (is.null(apoe_path)) {
  message("STEP 3 of 4: select the APOE spreadsheet")
  apoe_path <- file.choose()
}
if (is.null(demographics_path)) {
  message("STEP 4 of 4: select the DEMOGRAPHICS spreadsheet (SEX / AGE / EDUCATION)")
  demographics_path <- file.choose()
}
if (!requireNamespace("writexl", quietly = TRUE)) {
  stop("The 'writexl' package is needed to save the Excel file. ",
       "Run install.packages(\"writexl\") once, then run this script again.")
}

# ----------------------------------------------------------------------------
# HELPERS
# ----------------------------------------------------------------------------
# Reads .xlsx/.xls (first sheet) or .csv, everything as text. Stops with a clear
# message if a "CSV" is really an Excel file; reads UTF-16 text files.
read_sheet <- function(path) {
  ext <- tolower(tools::file_ext(path))
  sig <- readBin(path, "raw", n = 4)
  if (ext %in% c("xlsx", "xls", "xlsm")) {
    df <- as.data.frame(read_excel(path, col_types = "text"))
  } else if (ext %in% c("csv", "txt")) {
    if (length(sig) >= 2 && sig[1] == as.raw(0x50) && sig[2] == as.raw(0x4B)) {
      stop("'", basename(path), "' is an Excel file saved with a .csv name. ",
           "Re-save it as .xlsx or choose the real CSV.")
    }
    enc <- "UTF-8"
    if (length(sig) >= 2 &&
        ((sig[1] == as.raw(0xFF) && sig[2] == as.raw(0xFE)) ||
         (sig[1] == as.raw(0xFE) && sig[2] == as.raw(0xFF)))) enc <- "UTF-16"
    df <- read.csv(path, colClasses = "character", check.names = FALSE,
                   stringsAsFactors = FALSE, fileEncoding = enc,
                   na.strings = c("", "NA"))
  } else {
    stop("Unsupported file type '", ext, "' (use .xlsx or .csv): ", basename(path))
  }
  names(df) <- trimws(names(df))
  df
}

# Case-insensitive column lookup; returns the real column name (or NA)
find_col <- function(df, name, label, required = TRUE) {
  hit <- which(toupper(names(df)) == toupper(name))
  if (length(hit) == 0) {
    if (required) {
      stop("Could not find a column named '", name, "' in the ", label,
           " spreadsheet. Columns present: ", paste(names(df), collapse = ", "))
    }
    return(NA_character_)
  }
  if (length(hit) > 1) {
    warning("More than one column named '", name, "' in the ", label,
            " spreadsheet; using the first.")
  }
  names(df)[hit[1]]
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

# Genotype text -> standard "a/b" with a <= b (e.g. "4/3" -> "3/4"); else NA
normalize_genotype <- function(x) {
  s <- gsub("[^0-9/]", "", trimws(as.character(x)))
  s[s == ""] <- NA
  s <- ifelse(!is.na(s) & !grepl("/", s, fixed = TRUE) & nchar(s) == 2,
              paste0(substr(s, 1, 1), "/", substr(s, 2, 2)), s)
  vapply(strsplit(s, "/", fixed = TRUE), function(p) {
    if (length(p) == 2 && all(p %in% c("2", "3", "4"))) {
      paste(sort(p), collapse = "/")
    } else {
      NA_character_
    }
  }, character(1))
}

flow <- list()    # row counts for the log (no participant IDs)

# Prepare one Berkeley-style spreadsheet (amyloid or tau)
prepare_berkeley <- function(path, label, value_new_name) {
  df <- read_sheet(path)
  n_file <- nrow(df)

  cols <- c(PTID = find_col(df, "PTID", label),
            VISCODE = find_col(df, "VISCODE", label),
            TRACER = find_col(df, "TRACER", label),
            IMAGE_RESOLUTION = find_col(df, "IMAGE_RESOLUTION", label))
  vcol <- find_col(df, "CEREBRAL_WHITE_MATTER_SUVR", label, required = FALSE)
  if (is.na(vcol)) {
    cand <- grep("WHITE|CEREB", names(df), ignore.case = TRUE, value = TRUE)
    stop("Could not find 'CEREBRAL_WHITE_MATTER_SUVR' in the ", label,
         " spreadsheet. Possible columns: ", paste(cand, collapse = ", "))
  }
  # standardize the key column names and rename the value column
  idx <- match(cols, names(df))
  names(df)[idx] <- names(cols)
  names(df)[names(df) == vcol] <- value_new_name

  df$PTID <- trimws(df$PTID)
  df <- df[!is.na(df$PTID) & df$PTID != "", , drop = FALSE]

  # VISCODE, TRACER and IMAGE_RESOLUTION filters
  n_valid <- nrow(df)
  df <- df[toupper(trimws(df$VISCODE)) %in% toupper(KEEP_VISCODE), , drop = FALSE]
  n_visit <- nrow(df)
  df <- df[toupper(trimws(df$TRACER)) %in% toupper(KEEP_TRACERS), , drop = FALSE]
  n_tracer <- nrow(df)
  df <- df[grepl(KEEP_RESOLUTION_PATTERN, df$IMAGE_RESOLUTION, ignore.case = TRUE),
           , drop = FALSE]
  n_res <- nrow(df)

  # value column to numbers (-4 is a missing-value code)
  v <- suppressWarnings(as.numeric(df[[value_new_name]]))
  v[!is.na(v) & v == -4] <- NA
  df[[value_new_name]] <- v

  # several rows for one PTID after the filters: keep one scan per PTID
  n_dup <- length(unique(df$PTID[duplicated(df$PTID)]))
  if (n_dup > 0) {
    date_col <- find_col(df, "SCANDATE", label, required = FALSE)
    if (!is.na(date_col)) {
      df <- df[order(df$PTID, parse_date_flex(df[[date_col]])), , drop = FALSE]
      df <- if (DUPLICATE_RULE == "latest") {
        df[!duplicated(df$PTID, fromLast = TRUE), , drop = FALSE]
      } else {
        df[!duplicated(df$PTID), , drop = FALSE]
      }
    } else {
      warning(n_dup, " PTIDs have several rows in the ", label,
              " spreadsheet and there is no SCANDATE column; keeping the first row.")
      df <- df[!duplicated(df$PTID), , drop = FALSE]
    }
  }

  flow[[label]] <<- c(rows_in_file = n_file, valid_PTID = n_valid,
                      after_VISCODE = n_visit, after_TRACER = n_tracer,
                      after_IMAGE_RESOLUTION = n_res,
                      PTIDs_with_repeats_resolved = n_dup,
                      rows_kept = nrow(df))
  if (nrow(df) == 0) {
    stop("No rows remain in the ", label, " spreadsheet after the VISCODE, ",
         "TRACER and IMAGE_RESOLUTION filters. Check the values in those columns.")
  }
  df
}

# Prepare the demographics spreadsheet: find PTID plus whichever of
# SEX / AGE / EDUCATION are present (none are required -- it adds whatever
# it finds), collapse down to one row per PTID.
prepare_demographics <- function(path, label = "demographics") {
  df <- read_sheet(path)
  n_file <- nrow(df)

  ptid_col <- find_col(df, "PTID", label)
  visit_col <- find_col(df, "VISCODE", label, required = FALSE)
  sex_col  <- find_col(df, "SEX", label, required = FALSE)
  age_col  <- find_col(df, "AGE", label, required = FALSE)
  edu_col  <- find_col(df, "EDUCATION", label, required = FALSE)

  found <- c(SEX = !is.na(sex_col), AGE = !is.na(age_col), EDUCATION = !is.na(edu_col))
  if (!any(found)) {
    stop("None of 'SEX', 'AGE' or 'EDUCATION' were found in the ", label,
         " spreadsheet. Columns present: ", paste(names(df), collapse = ", "))
  }
  if (!all(found)) {
    warning("The ", label, " spreadsheet is missing: ",
            paste(names(found)[!found], collapse = ", "),
            ". Those column(s) will be left blank in the output.")
  }

  rename_map <- c(PTID = ptid_col)
  if (!is.na(visit_col)) rename_map <- c(rename_map, VISCODE = visit_col)
  if (!is.na(sex_col))   rename_map <- c(rename_map, Sex = sex_col)
  if (!is.na(age_col))   rename_map <- c(rename_map, Age = age_col)
  if (!is.na(edu_col))   rename_map <- c(rename_map, Education = edu_col)
  idx <- match(rename_map, names(df))
  names(df)[idx] <- names(rename_map)

  df$PTID <- trimws(df$PTID)
  df <- df[!is.na(df$PTID) & df$PTID != "", , drop = FALSE]
  n_valid <- nrow(df)

  # if several rows per PTID, prefer the KEEP_VISCODE row when available
  if (anyDuplicated(df$PTID) > 0 && "VISCODE" %in% names(df)) {
    at_visit <- df[toupper(trimws(df$VISCODE)) %in% toupper(KEEP_VISCODE), , drop = FALSE]
    if (nrow(at_visit) > 0) df <- at_visit
  }

  # resolve any remaining duplicates the same way as the PET spreadsheets
  n_dup <- length(unique(df$PTID[duplicated(df$PTID)]))
  if (n_dup > 0) {
    date_col <- find_col(df, "SCANDATE", label, required = FALSE)
    if (!is.na(date_col)) {
      df <- df[order(df$PTID, parse_date_flex(df[[date_col]])), , drop = FALSE]
      df <- if (DUPLICATE_RULE == "latest") {
        df[!duplicated(df$PTID, fromLast = TRUE), , drop = FALSE]
      } else {
        df[!duplicated(df$PTID), , drop = FALSE]
      }
    } else {
      warning(n_dup, " PTIDs have several rows in the ", label,
              " spreadsheet with no SCANDATE column to break the tie; ",
              "keeping the first row for each.")
      df <- df[!duplicated(df$PTID), , drop = FALSE]
    }
  }

  keep <- c("PTID", intersect(c("Sex", "Age", "Education"), names(df)))
  flow[[label]] <<- c(rows_in_file = n_file, valid_PTID = n_valid,
                      PTIDs_with_repeats_resolved = n_dup,
                      rows_kept = nrow(df))
  df[, keep, drop = FALSE]
}

# ----------------------------------------------------------------------------
# 1. READ AND PREPARE THE AMYLOID AND TAU SPREADSHEETS
# ----------------------------------------------------------------------------
amyloid <- prepare_berkeley(amyloid_path, "amyloid", "Amyloid-Value")
tau     <- prepare_berkeley(tau_path,     "tau",     "Tau-Value")

apoe <- read_sheet(apoe_path)
n_apoe_rows <- nrow(apoe)
apoe_cols <- c(PTID = find_col(apoe, "PTID", "APOE"),
               genotype = find_col(apoe, "genotype", "APOE"))
apoe_vis <- find_col(apoe, "VISCODE", "APOE", required = FALSE)
names(apoe)[match(apoe_cols, names(apoe))] <- names(apoe_cols)
if (!is.na(apoe_vis)) names(apoe)[names(apoe) == apoe_vis] <- "VISCODE"
apoe$PTID <- trimws(apoe$PTID)
apoe <- apoe[!is.na(apoe$PTID) & apoe$PTID != "", , drop = FALSE]
apoe$genotype <- normalize_genotype(apoe$genotype)

# genotype is fixed for a person: repeated rows with the same genotype are
# collapsed. If a PTID has different genotypes on different rows, only the
# VISCODE rows matching KEEP_VISCODE are used.
apoe_pg <- unique(apoe[, c("PTID", "genotype")])
n_conflict <- length(unique(apoe_pg$PTID[duplicated(apoe_pg$PTID)]))
if (n_conflict > 0 && "VISCODE" %in% names(apoe)) {
  sub <- apoe[toupper(trimws(apoe$VISCODE)) %in% toupper(KEEP_VISCODE), , drop = FALSE]
  apoe_pg <- unique(sub[, c("PTID", "genotype")])
  n_conflict <- length(unique(apoe_pg$PTID[duplicated(apoe_pg$PTID)]))
}
if (n_conflict > 0) {
  stop(n_conflict, " participants have different genotypes on different rows of ",
       "the APOE spreadsheet. Resolve these in the spreadsheet and run again.")
}
flow[["apoe"]] <- c(rows_in_file = n_apoe_rows,
                    participants_with_genotype = nrow(apoe_pg))

# ----------------------------------------------------------------------------
# 2. MERGE AMYLOID + TAU + APOE ON PTID (AND VISCODE WHEN NEEDED)
# ----------------------------------------------------------------------------
all_rows <- (MERGE_TYPE == "full")
repeated <- anyDuplicated(amyloid$PTID) > 0 || anyDuplicated(tau$PTID) > 0
keys <- if (repeated) c("PTID", "VISCODE") else "PTID"

merged <- merge(amyloid, tau, by = keys, all = all_rows,
                suffixes = c("_amyloid", "_tau"))
merged <- merge(merged, apoe_pg, by = "PTID", all = all_rows)

names(merged)[names(merged) == "PTID"] <- "Subject ID"

# ----------------------------------------------------------------------------
# 3. GENOTYPE -> ALLELE SCORE  (2/3 = 1, 3/3 = 2, 3/4 = 3, 4/4 = 4)
# ----------------------------------------------------------------------------
score_map <- c("2/3" = 1, "3/3" = 2, "3/4" = 3, "4/4" = 4)
merged$`Allele Score` <- unname(score_map[merged$genotype])
n_unmapped <- sum(is.na(merged$`Allele Score`) & !is.na(merged$genotype))
if (n_unmapped > 0) {
  warning(n_unmapped, " rows have a genotype other than 2/3, 3/3, 3/4 or 4/4 ",
          "(for example 2/2 or 2/4); their Allele Score is left blank.")
}

# ----------------------------------------------------------------------------
# 4. KEEP ONLY THE FOUR CORE COLUMNS -- participant selection is final here
# ----------------------------------------------------------------------------
keep_cols <- c("Subject ID", "Allele Score", "Amyloid-Value", "Tau-Value")
final <- merged[, keep_cols, drop = FALSE]
rownames(final) <- NULL

n_participants <- nrow(final)

# ----------------------------------------------------------------------------
# 5. READ THE DEMOGRAPHICS SPREADSHEET (does not affect who was selected above)
# ----------------------------------------------------------------------------
demographics <- prepare_demographics(demographics_path, "demographics")

# ----------------------------------------------------------------------------
# 6. ADD SEX / AGE / EDUCATION FOR THE PARTICIPANTS ALREADY SELECTED
# ----------------------------------------------------------------------------
# Left join by participant ID only: this step never adds or removes rows
# from 'final' -- a participant with no matching row in the demographics
# spreadsheet simply gets NA in the new column(s).
final <- merge(final, demographics, by.x = "Subject ID", by.y = "PTID",
               all.x = TRUE, all.y = FALSE)
stopifnot(nrow(final) == n_participants)  # safety check: row count must not change

demo_cols_added <- intersect(c("Sex", "Age", "Education"), names(final))
n_demo_matched  <- sum(stats::complete.cases(final[, demo_cols_added, drop = FALSE]))

# ----------------------------------------------------------------------------
# 7. SAVE AND REPORT (counts only; no participant IDs)
# ----------------------------------------------------------------------------
writexl::write_xlsx(final, OUTPUT_FILE)

n_complete <- sum(complete.cases(final[, keep_cols, drop = FALSE]))
geno_counts <- table(factor(final$`Allele Score`, levels = 1:4,
                            labels = c("2/3", "3/3", "3/4", "4/4")),
                     useNA = "ifany")

log_lines <- c(
  paste("Run:", format(Sys.time(), "%Y-%m-%d %H:%M")),
  paste("Amyloid file:", basename(amyloid_path)),
  paste("Tau file:", basename(tau_path)),
  paste("APOE file:", basename(apoe_path)),
  paste("Demographics file:", basename(demographics_path)),
  paste0("Filters: VISCODE = ", paste(KEEP_VISCODE, collapse = ", "),
         "; TRACER = ", paste(KEEP_TRACERS, collapse = " or "),
         "; IMAGE_RESOLUTION matches '", KEEP_RESOLUTION_PATTERN, "'"),
  paste0("Merge keys (amyloid/tau/APOE): ", paste(keys, collapse = " + "),
         " (", MERGE_TYPE, " merge)"),
  "",
  "Rows at each step:",
  paste0("  amyloid:      ", paste(names(flow$amyloid), flow$amyloid, sep = " = ", collapse = "; ")),
  paste0("  tau:          ", paste(names(flow$tau), flow$tau, sep = " = ", collapse = "; ")),
  paste0("  apoe:         ", paste(names(flow$apoe), flow$apoe, sep = " = ", collapse = "; ")),
  paste0("  demographics: ", paste(names(flow$demographics), flow$demographics, sep = " = ", collapse = "; ")),
  "",
  paste("Participants selected (amyloid + tau + APOE):", n_participants),
  paste("Demographic columns added:", paste(demo_cols_added, collapse = ", ")),
  paste("Participants with a complete demographic match:", n_demo_matched,
        "out of", n_participants),
  paste("Rows with all four core values present:", n_complete),
  paste("Rows with a genotype outside 2/3, 3/3, 3/4, 4/4:", n_unmapped),
  paste("Allele Score counts:",
        paste(names(geno_counts), as.integer(geno_counts), sep = " = ", collapse = "; ")),
  paste("Saved to:", normalizePath(OUTPUT_FILE))
)
writeLines(log_lines, "merge_log.txt")
cat(paste(log_lines, collapse = "\n"), "\n")
