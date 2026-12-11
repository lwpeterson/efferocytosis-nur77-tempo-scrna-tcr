# run_all_clonality.R -- TCR clonality analysis (Fig. 4f, Extended Data Figs. 4c and 5d): tables and reference figures.
#
# Usage:   Rscript run_all_clonality.R          (from any directory)      or      source("run_all_clonality.R") in an R session
#
# Default (FROM_GEO <- FALSE): runs from the files kept in clonality_deposit/input/ (the cell contig tables and the hashtag key per barcode).
#   Nothing has to be downloaded. R packages: tidyverse.
# FROM_GEO <- TRUE: first rebuilds those input files from the Cell Ranger files in GEO (GSE357870: filtered_feature_bc_matrix.h5 and
#   all_contig_annotations.csv.gz of the four libraries, saved with their GEO names in GEO_DIR; list in geo_data/README.md), checks that they are
#   identical to the committed ones, and runs the analysis on the rebuilt files. Needs Seurat (Read10X_h5 only).
# Outputs: results/clonality/ (new; written only by this script). results_deposited/clonality/ holds the results of the submission and is never
#   written to; at the end the two are compared (results/clonality/comparison_to_deposited.csv).
#
# ---- settings (uncomment to change; or set an environment variable of the same name) --------------------------------------------------------
# FROM_GEO    <- FALSE
# GEO_DIR     <- "geo_data"            # folder with the files downloaded from GEO (default: geo_data/ in this package)
# RESULTS_DIR <- "results/clonality"
# CLEAN_RESULTS <- FALSE               # TRUE: delete RESULTS_DIR first if a previous run created it
# ---------------------------------------------------------------------------------------------------------------------------------------------
if (!exists("ROOT")) {
  .f <- gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)), fixed = TRUE)
  ROOT <- if (length(.f)) dirname(normalizePath(.f[1])) else if (!is.null(sys.frame(1)$ofile)) dirname(normalizePath(sys.frame(1)$ofile)) else getwd()
  rm(.f)
}
if (!file.exists(file.path(ROOT, "run_all_clonality.R"))) stop("Run from the package directory (the folder with run_all_clonality.R).")
.get <- function(var, default) { if (exists(var, envir = globalenv(), inherits = FALSE)) return(get(var, envir = globalenv())); v <- Sys.getenv(var, ""); if (nzchar(v)) v else default }
.flag <- function(x) if (is.character(x)) toupper(x) %in% c("TRUE", "T", "1", "YES") else isTRUE(x)
FROM_GEO      <- .flag(.get("FROM_GEO", FALSE))
CLEAN_RESULTS <- .flag(.get("CLEAN_RESULTS", FALSE))
GEO_DIR       <- normalizePath(.get("GEO_DIR", file.path(ROOT, "geo_data")), mustWork = FALSE)
RESULTS_DIR   <- normalizePath(.get("RESULTS_DIR", file.path(ROOT, "results", "clonality")), mustWork = FALSE)
DEPOSITED_DIR <- file.path(ROOT, "results_deposited", "clonality")
say <- function(...) message(format(Sys.time(), "[%H:%M:%S] "), ...)

need <- c("tidyverse", if (FROM_GEO) c("Seurat"))
if (length(miss <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)])) stop("Missing R packages: ", paste(miss, collapse = ", "), call. = FALSE)

# clean results directory
marker <- file.path(RESULTS_DIR, ".written_by_run_all")
if (dir.exists(RESULTS_DIR) && length(list.files(RESULTS_DIR, all.files = TRUE, no.. = TRUE))) {
  if (CLEAN_RESULTS && file.exists(marker)) unlink(RESULTS_DIR, recursive = TRUE)
  else stop("RESULTS_DIR (", RESULTS_DIR, ") is not empty. Choose a new RESULTS_DIR, or set CLEAN_RESULTS <- TRUE to delete a previous run's output.", call. = FALSE)
}
dir.create(RESULTS_DIR, recursive = TRUE, showWarnings = FALSE); invisible(file.create(marker))

# the clonality scripts use paths relative to clonality_deposit/
old_wd <- setwd(file.path(ROOT, "clonality_deposit"))
CLONALITY_OUT <- RESULTS_DIR
CLONALITY_INPUT <- if (FROM_GEO) file.path(RESULTS_DIR, "input") else "input"
Sys.setenv(GEO_DIR = GEO_DIR)
tryCatch({
if (FROM_GEO) {
  source("R/geo_files.R")
  needed <- do.call(rbind, lapply(unlist(geo_libraries), function(lib) data.frame(library = lib, file = c("filtered_feature_bc_matrix.h5", "all_contig_annotations.csv"))))
  needed$path <- mapply(geo_file, needed$library, needed$file)
  if (anyNA(needed$path)) stop("Input files not found in '", GEO_DIR, "'. Download these from GEO (GSE357870) into that folder (or set GEO_DIR); GEO names are ",
       "GSM<id>_<library>.<file>, and .gz files need not be unzipped:\n  ", paste(paste0(needed$library, ".", needed$file)[is.na(needed$path)], collapse = "\n  "), call. = FALSE)
  say("Rebuilding the input files from the GEO files in ", GEO_DIR)
  source("R/prepare_inputs.R")
  committed <- list.files("input", pattern = "^(contigs_.*|barcode_hashtags)\\.csv$", recursive = TRUE)
  chk <- data.frame(file = committed, status = vapply(committed, function(f) {
    b <- file.path(CLONALITY_INPUT, f)
    if (!file.exists(b)) "not rebuilt" else if (unname(tools::md5sum(file.path("input", f))) == unname(tools::md5sum(b))) "identical" else "DIFFERENT" }, ""))
  utils::write.csv(chk, file.path(RESULTS_DIR, "inputs_rebuilt_vs_committed.csv"), row.names = FALSE); say("Rebuilt inputs vs committed:"); print(table(chk$status))
}

say("Running the clonality analysis on ", CLONALITY_INPUT)
source("R/analysis.R")
writeLines(capture.output(sessionInfo()), file.path(RESULTS_DIR, "sessionInfo.txt"))

# compare with the submitted results
dep <- list.files(DEPOSITED_DIR, pattern = "\\.csv$", recursive = TRUE)
dep <- dep[!dep %in% "file_index.csv"]
cmp <- do.call(rbind, lapply(dep, function(f) {
  a <- file.path(DEPOSITED_DIR, f); b <- file.path(RESULTS_DIR, f)
  if (!file.exists(b)) return(data.frame(file = f, status = "not regenerated", detail = ""))
  if (unname(tools::md5sum(a)) == unname(tools::md5sum(b))) return(data.frame(file = f, status = "identical", detail = ""))
  ra <- suppressMessages(readr::read_csv(a, col_types = readr::cols(.default = "c"), progress = FALSE)); rb <- suppressMessages(readr::read_csv(b, col_types = readr::cols(.default = "c"), progress = FALSE))
  if (!identical(dim(ra), dim(rb)) || !identical(names(ra), names(rb)))
    return(data.frame(file = f, status = "DIFFERENT", detail = paste0("shape deposited ", paste(dim(ra), collapse = "x"), " vs new ", paste(dim(rb), collapse = "x"))))
  detail <- character(); same <- TRUE
  for (i in seq_along(ra)) {
    x <- ra[[i]]; y <- rb[[i]]; if (identical(x, y)) next
    nx <- suppressWarnings(as.numeric(x)); ny <- suppressWarnings(as.numeric(y))
    if (identical(is.na(nx), is.na(x)) && identical(is.na(ny), is.na(y))) {
      rel <- max(abs(nx - ny) / pmax(abs(nx), 1e-300), na.rm = TRUE)
      if (!isTRUE(all.equal(nx, ny, tolerance = 1e-8))) { same <- FALSE; detail <- c(detail, sprintf("%s: %d rows differ, max rel diff %.2g", names(ra)[i], sum(x != y, na.rm = TRUE), rel)) }
    } else { same <- FALSE; detail <- c(detail, sprintf("%s: %d rows differ (text)", names(ra)[i], sum(x != y | is.na(x) != is.na(y)))) }
  }
  data.frame(file = f, status = if (same) "equal (numeric tolerance 1e-8)" else "DIFFERENT", detail = paste(detail, collapse = " | "))
}))
utils::write.csv(cmp, file.path(RESULTS_DIR, "comparison_to_deposited.csv"), row.names = FALSE)
say("Compared with results_deposited/clonality:"); print(table(cmp$status))
if (any(cmp$status == "DIFFERENT")) warning("Files that differ from the submitted results: see ", file.path(RESULTS_DIR, "comparison_to_deposited.csv"), call. = FALSE)
say("Finished. Results: ", RESULTS_DIR)
}, finally = setwd(old_wd))
