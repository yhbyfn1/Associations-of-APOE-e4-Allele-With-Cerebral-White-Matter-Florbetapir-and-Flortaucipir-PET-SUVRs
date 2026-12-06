# ============================================================================
# MERGE UC BERKELEY WHITE MATTER VOLUMES + SCANDATE INTO THE ANALYSIS FILE
# AND COMPUTE THE WHITE MATTER LESION FRACTION
# ============================================================================
# INPUT 1  Analysis file (.xlsx or .csv), one row per patient:
#          subject ID (first column), allele score, amyloid, tau, sex, age,
#          education.
# INPUT 2  UC Berkeley file (.csv or .xlsx), usually several rows per patient
#          (one per scan). Needs: a patient ID column (PTID, or RID), a scan
#          date column (SCANDATE), the white matter hypointensity VOLUME and
#          the cerebral white matter VOLUME (column names set below).
#
# OUTPUT   merged_output/merged_data.csv (and .xlsx if the writexl package is
#          installed) = the analysis file plus these new columns:
#            SCANDATE
#            <HYPO_COLUMN>                 white matter hypointensity volume
#            CEREBRAL_WHITE_MATTER_VOLUME  cerebral white matter volume
#            WM_LESION_FRACTION            hypointensity volume divided by
#                                          cerebral white matter volume
#            Berkeley_VISCODE, n_berkeley_scans, Berkeley_source_file
#          plus merge_report.txt and unmatched_ids.csv.
# All three volume columns come from the SAME scan row.
# ============================================================================

library(tidyverse)
library(readxl)

# ----------------------------------------------------------------------------
# SETTINGS
# ----------------------------------------------------------------------------
main_path      <- NULL    # e.g. "C:/data/analysis_file.xlsx"; NULL = choose
berkeley_paths <- NULL    # one path, or c("file1.csv", "file2.csv") if the
                          # Berkeley data come in several files; NULL = choose
MAIN_ID_COL    <- NULL    # name of the ID column in the analysis file;
                          # NULL = use the first column

# Column names in the Berkeley file (change if your file names them differently)
HYPO_COLUMN <- "WM_HYPOINTENSITIES_VOLUME"

# Cerebral white matter volume. Use ONE column name, or several (for example
# left and right hemisphere): several columns are added together.
#   CEREBRAL_WM_COLUMNS <- c("LEFT_CEREBRAL_WHITE_MATTER_VOLUME",
#                            "RIGHT_CEREBRAL_WHITE_MATTER_VOLUME")
CEREBRAL_WM_COLUMNS <- "CEREBRAL_WHITE_MATTER_VOLUME"

# Berkeley files have one row per scan. Which scan should be attached?
#   "first" = earliest scan with all volumes;  "last" = latest scan
# (applied AFTER the visit filter below)
SCAN_RULE      <- "first"

# Visit code to keep. Only Berkeley rows whose VISCODE (or VISCODE2) equals
# this value are used, so every patient is standardized to the same visit
# ("4_init" = initial visit). If a patient still has several rows at that
# visit, SCAN_RULE picks one. NULL = no visit filter.
VISCODE_KEEP   <- "4_init"

# Optional extra Berkeley columns to bring along IF they exist in the file,
# e.g. c("WM_HYPOINTENSITIES_SUVR"). NULL = none.
EXTRA_BERKELEY_COLS <- NULL

OUT_DIR        <- "merged_output"

if (is.null(main_path)) {
  message("Select the ANALYSIS file (ID, allele score, amyloid, tau, sex, age, education)")
  main_path <- file.choose()
}
if (is.null(berkeley_paths)) {
  message("Select the UC BERKELEY file")
  berkeley_paths <- file.choose()
}
dir.create(OUT_DIR, showWarnings = FALSE)

# ----------------------------------------------------------------------------
# HELPERS
# ----------------------------------------------------------------------------
read_any <- function(path, all_text = FALSE) {
  ext <- tolower(tools::file_ext(path))
  if (ext %in% c("xlsx", "xls", "xlsm")) {
    if (all_text) read_excel(path, col_types = "text") else read_excel(path)
  } else if (ext %in% c("csv", "txt")) {
    if (all_text) {
      read_csv(path, col_types = cols(.default = col_character()),
               show_col_types = FALSE)
    } else {
      read_csv(path, show_col_types = FALSE)
    }
  } else {
    stop("Unsupported file type: ", ext, " (use .xlsx or .csv)")
  }
}

# Case-insensitive column lookup; returns the real column name (or NA)
find_col <- function(df, candidates, required = TRUE, label = candidates[1]) {
  hit <- match(toupper(candidates), toupper(names(df)))
  hit <- hit[!is.na(hit)]
  if (length(hit) == 0) {
    if (required) {
      stop("Could not find a '", label, "' column. Columns present: ",
           paste(names(df), collapse = ", "))
    }
    return(NA_character_)
  }
  names(df)[hit[1]]
}

# Reads ISO dates (2019-05-14), US dates (5/14/2019) and Excel serial numbers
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

# Read one Berkeley file into a standard format
read_berkeley <- function(path) {
  b <- read_any(path, all_text = TRUE)
  ptid_col <- find_col(b, c("PTID", "SUBJECT_ID", "SUBJECT"), required = FALSE)
  rid_col  <- find_col(b, "RID", required = FALSE)
  if (is.na(ptid_col) && is.na(rid_col)) {
    stop("No patient ID column (PTID or RID) in ", basename(path))
  }
  date_col <- find_col(b, c("SCANDATE", "SCAN_DATE", "EXAMDATE"),
                       label = "SCANDATE")

  # visit code filter: a row is kept if VISCODE or VISCODE2 equals VISCODE_KEEP
  vc_cols <- vapply(c("VISCODE", "VISCODE2"),
                    function(cc) find_col(b, cc, required = FALSE),
                    character(1))
  vc_cols <- unname(vc_cols[!is.na(vc_cols)])
  viscode_ok <- rep(TRUE, nrow(b))
  if (!is.null(VISCODE_KEEP)) {
    if (length(vc_cols) == 0) {
      stop("VISCODE_KEEP is set but there is no VISCODE or VISCODE2 column in ",
           basename(path), ". Set VISCODE_KEEP <- NULL to skip the visit filter.")
    }
    viscode_ok <- Reduce(`|`, lapply(vc_cols, function(cc) {
      toupper(trimws(b[[cc]])) %in% toupper(VISCODE_KEEP)
    }))
  }

  # volume columns
  hypo_col <- find_col(b, HYPO_COLUMN, required = FALSE)
  cwm_cols <- vapply(CEREBRAL_WM_COLUMNS,
                     function(cc) find_col(b, cc, required = FALSE),
                     character(1))
  if (is.na(hypo_col) || any(is.na(cwm_cols))) {
    missing_cols <- c(if (is.na(hypo_col)) HYPO_COLUMN,
                      CEREBRAL_WM_COLUMNS[is.na(cwm_cols)])
    cand <- grep("HYPO|WHITE|WM|CEREB", names(b), ignore.case = TRUE,
                 value = TRUE)
    stop("Could not find: ", paste(missing_cols, collapse = ", "), " in ",
         basename(path), ". Possible white matter columns: ",
         paste(cand, collapse = ", "),
         ". Set HYPO_COLUMN / CEREBRAL_WM_COLUMNS to the right names.")
  }

  num <- function(v) {
    v <- suppressWarnings(as.numeric(v))
    v[!is.na(v) & v == -4] <- NA          # -4 is a missing-value code
    v
  }
  hypo <- num(b[[hypo_col]])
  # several cerebral white matter columns are added; any missing -> NA
  cwm_mat <- do.call(cbind, lapply(cwm_cols, function(cc) num(b[[cc]])))
  cwm <- rowSums(cwm_mat)
  frac <- ifelse(!is.na(hypo) & !is.na(cwm) & cwm > 0, hypo / cwm, NA_real_)

  out <- tibble(
    Berkeley_source_file = basename(path),
    .ptid = if (!is.na(ptid_col)) toupper(trimws(b[[ptid_col]]))
            else rep(NA_character_, nrow(b)),
    .rid  = if (!is.na(rid_col)) suppressWarnings(as.integer(b[[rid_col]]))
            else rep(NA_integer_, nrow(b)),
    Berkeley_VISCODE = if (length(vc_cols) > 0) trimws(b[[vc_cols[1]]])
                       else rep(NA_character_, nrow(b)),
    VISCODE_MATCH   = viscode_ok,
    SCANDATE        = parse_date_flex(b[[date_col]]),
    HYPO_VALUE      = hypo,
    CWM_VALUE       = cwm,
    LESION_FRACTION = frac
  )
  for (e in EXTRA_BERKELEY_COLS) {
    ec <- find_col(b, e, required = FALSE)
    if (!is.na(ec)) out[[e]] <- num(b[[ec]])
  }
  out
}

# ----------------------------------------------------------------------------
# 1. READ THE TWO DATASETS
# ----------------------------------------------------------------------------
main <- read_any(main_path)
id_main <- if (is.null(MAIN_ID_COL)) names(main)[1] else MAIN_ID_COL
if (!(id_main %in% names(main))) stop("ID column '", id_main, "' not found.")
main$.id_raw <- trimws(as.character(main[[id_main]]))

berk <- bind_rows(lapply(berkeley_paths, read_berkeley))

cat("Analysis file:", basename(main_path), "-", nrow(main), "rows;",
    "ID column used:", id_main, "\n")
cat("Berkeley data:", nrow(berk), "scan rows from",
    length(berkeley_paths), "file(s)\n")
if (!is.null(VISCODE_KEEP)) {
  cat("Visit filter:", paste(VISCODE_KEEP, collapse = ", "), "-",
      sum(berk$VISCODE_MATCH), "of", nrow(berk), "rows kept\n")
  if (sum(berk$VISCODE_MATCH) == 0) {
    stop("No Berkeley rows have VISCODE/VISCODE2 equal to ",
         paste(VISCODE_KEEP, collapse = ", "), ". Values present: ",
         paste(head(sort(unique(berk$Berkeley_VISCODE)), 15), collapse = ", "))
  }
}

if (anyDuplicated(main$.id_raw[!is.na(main$.id_raw)]) > 0) {
  warning("Some patient IDs are repeated in the analysis file; each repeat ",
          "will receive the same Berkeley values.")
}

# ----------------------------------------------------------------------------
# 2. WORK OUT WHICH ID TO MATCH ON
# ----------------------------------------------------------------------------
# PTID looks like 002_S_1280; RID is the last number (1280).
key_ptid_main <- toupper(main$.id_raw)
key_rid_main  <- suppressWarnings(as.integer(sub("^.*_S_", "", main$.id_raw)))

n_match_ptid <- sum(!is.na(key_ptid_main) & key_ptid_main %in% berk$.ptid)
n_match_rid  <- sum(!is.na(key_rid_main) & key_rid_main %in% berk$.rid)

if (n_match_ptid == 0 && n_match_rid == 0) {
  stop("No patient IDs in the analysis file match the Berkeley data. ",
       "Compare head(main$.id_raw) with the Berkeley PTID/RID values.")
}
if (n_match_ptid >= n_match_rid) {
  main$.key <- key_ptid_main
  berk$.key <- berk$.ptid
  key_used  <- "PTID"
} else {
  main$.key <- key_rid_main
  berk$.key <- berk$.rid
  key_used  <- "RID"
}
cat("Matching on:", key_used, "\n")

# ----------------------------------------------------------------------------
# 3. KEEP ONE SCAN PER PATIENT (all volumes taken from that same scan)
# ----------------------------------------------------------------------------
berk_valid <- berk %>%
  filter(VISCODE_MATCH, !is.na(.key), !is.na(HYPO_VALUE), !is.na(CWM_VALUE),
         !is.na(LESION_FRACTION), !is.na(SCANDATE))

scan_counts <- berk_valid %>% count(.key, name = "n_berkeley_scans")

same_date_dups <- berk_valid %>%
  count(.key, SCANDATE) %>%
  filter(n > 1)

berk_ordered <- berk_valid %>% arrange(.key, SCANDATE)
berk_one <- if (SCAN_RULE == "first") {
  berk_ordered %>% group_by(.key) %>% slice_head(n = 1) %>% ungroup()
} else if (SCAN_RULE == "last") {
  berk_ordered %>% group_by(.key) %>% slice_tail(n = 1) %>% ungroup()
} else {
  stop("SCAN_RULE must be \"first\" or \"last\"")
}

berk_one <- berk_one %>%
  select(-.ptid, -.rid, -VISCODE_MATCH) %>%
  left_join(scan_counts, by = ".key")

# ----------------------------------------------------------------------------
# 4. MERGE
# ----------------------------------------------------------------------------
merged <- main %>% left_join(berk_one, by = ".key")

unmatched <- merged %>%
  filter(is.na(LESION_FRACTION)) %>%
  transmute(patient_id = .id_raw)

merged <- merged %>%
  select(-.key, -.id_raw) %>%
  relocate(SCANDATE, Berkeley_VISCODE, HYPO_VALUE, CWM_VALUE,
           LESION_FRACTION, n_berkeley_scans, Berkeley_source_file,
           .after = last_col()) %>%
  rename(all_of(c(setNames("HYPO_VALUE", HYPO_COLUMN),
                  CEREBRAL_WHITE_MATTER_VOLUME = "CWM_VALUE",
                  WM_LESION_FRACTION = "LESION_FRACTION")))

# ----------------------------------------------------------------------------
# 5. SAVE AND REPORT
# ----------------------------------------------------------------------------
write_csv(merged, file.path(OUT_DIR, "merged_data.csv"))
if (requireNamespace("writexl", quietly = TRUE)) {
  writexl::write_xlsx(merged, file.path(OUT_DIR, "merged_data.xlsx"))
}
write_csv(unmatched, file.path(OUT_DIR, "unmatched_ids.csv"))

n_matched <- sum(!is.na(merged$WM_LESION_FRACTION))
report <- c(
  paste("Run:", format(Sys.time(), "%Y-%m-%d %H:%M")),
  paste("Analysis file:", basename(main_path), "-", nrow(main), "rows"),
  paste("Berkeley file(s):", paste(basename(berkeley_paths), collapse = ", "),
        "-", nrow(berk), "scan rows,", nrow(berk_valid),
        "with all volumes and a scan date"),
  paste("Matched on:", key_used),
  paste("Visit filter (VISCODE/VISCODE2):",
        if (is.null(VISCODE_KEEP)) "none" else paste(VISCODE_KEEP, collapse = ", ")),
  paste("Scan rule within that visit:", SCAN_RULE, "scan per patient"),
  paste("Hypointensity volume column:", HYPO_COLUMN),
  paste("Cerebral white matter volume column(s):",
        paste(CEREBRAL_WM_COLUMNS, collapse = " + ")),
  "Lesion fraction = hypointensity volume / cerebral white matter volume",
  paste("Patients with a lesion fraction after merge:", n_matched, "of",
        nrow(merged)),
  paste("Patients with no Berkeley match or missing volumes:",
        nrow(unmatched), "(see unmatched_ids.csv)"),
  paste("Patients with more than one Berkeley scan:",
        sum(scan_counts$n_berkeley_scans > 1, na.rm = TRUE)),
  paste("Patients with two or more scans on the SAME date:",
        nrow(same_date_dups)),
  paste("Scan date range of attached scans:",
        paste(range(merged$SCANDATE, na.rm = TRUE), collapse = " to ")),
  paste("Lesion fraction range:",
        paste(signif(range(merged$WM_LESION_FRACTION, na.rm = TRUE), 3),
              collapse = " to "))
)
writeLines(report, file.path(OUT_DIR, "merge_report.txt"))
cat("\n", paste(report, collapse = "\n "), "\n", sep = "")

head(merged)
