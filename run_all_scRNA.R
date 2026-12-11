# run_all_scRNA.R -- scRNA-seq figure panels, statistics and cell-type marker table (Fig. 4b-e, Extended Data Figs. 4-5).
#
# Usage:   Rscript run_all_scRNA.R          (from any directory)      or      source("run_all_scRNA.R") in an R session
#
# Default: runs scRNAseq_deposit/scripts/Figures_from_annotated_object.R on the annotated Seurat object deposited in GEO (GSE357870):
#   save GSE357870_Lance_SelectedExperiments_CD4_Annotated.rds in geo_data/ (or the folder GEO_DIR). Takes about a minute (faster with 'presto').
# RUN_PROCESSING <- TRUE: also rebuilds the annotated object from the GEO count matrices (GSE357870_RAW/*.h5 saved in GEO_DIR) with
#   scripts/Manuscript.scRNA.R. This is the long, memory-hungry path; clusters and labels should be compared with the GEO object (see README).
# Outputs: results/scRNA/ (and results/scRNA_from_matrices/ when processing); results_deposited/scRNA/ holds the results of the submission and is
#   never written to. Statistics tables are compared with it at the end (results/scRNA/comparison_to_deposited.csv); PDFs are not compared byte for byte.
#
# ---- settings (uncomment to change; or set an environment variable of the same name) --------------------------------------------------------
# GEO_DIR        <- "geo_data"           # folder with the files downloaded from GEO (default: geo_data/ in this package)
# RESULTS_DIR    <- "results/scRNA"
# RUN_PROCESSING <- FALSE
# CLEAN_RESULTS  <- FALSE                # TRUE: delete RESULTS_DIR first if a previous run created it
# ---------------------------------------------------------------------------------------------------------------------------------------------
if (!exists("ROOT")) {
  .f <- gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)), fixed = TRUE)
  ROOT <- if (length(.f)) dirname(normalizePath(.f[1])) else if (!is.null(sys.frame(1)$ofile)) dirname(normalizePath(sys.frame(1)$ofile)) else getwd()
  rm(.f)
}
if (!file.exists(file.path(ROOT, "run_all_scRNA.R"))) stop("Run from the package directory (the folder with run_all_scRNA.R).")
.get <- function(var, default) { if (exists(var, envir = globalenv(), inherits = FALSE)) return(get(var, envir = globalenv())); v <- Sys.getenv(var, ""); if (nzchar(v)) v else default }
.flag <- function(x) if (is.character(x)) toupper(x) %in% c("TRUE", "T", "1", "YES") else isTRUE(x)
RUN_PROCESSING <- .flag(.get("RUN_PROCESSING", FALSE))
CLEAN_RESULTS  <- .flag(.get("CLEAN_RESULTS", FALSE))
GEO_DIR        <- normalizePath(.get("GEO_DIR", file.path(ROOT, "geo_data")), mustWork = FALSE)
RESULTS_DIR    <- normalizePath(.get("RESULTS_DIR", file.path(ROOT, "results", "scRNA")), mustWork = FALSE)
DEPOSITED_DIR  <- file.path(ROOT, "results_deposited", "scRNA")
OBJECT <- file.path(GEO_DIR, "GSE357870_Lance_SelectedExperiments_CD4_Annotated.rds")
say <- function(...) message(format(Sys.time(), "[%H:%M:%S] "), ...)

need <- c("Seurat", "dplyr", "tidyr", "ggplot2", "ggrepel", if (RUN_PROCESSING) c("hdf5r", "SoupX", "scDblFinder", "SingleCellExperiment", "BiocParallel", "future"))
if (length(miss <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)])) stop("Missing R packages: ", paste(miss, collapse = ", "), call. = FALSE)
# versions: the figure outputs were produced with Seurat 5.5.0 (R 4.6.0); the processing script was run with Seurat 5.4.0 (R 4.5.2). Other versions may change results.
tested <- list(R = c("4.5.2", "4.6.0"), Seurat = c("5.4.0", "5.5.0"))
have <- c(R = as.character(getRversion()), Seurat = as.character(utils::packageVersion("Seurat")))
for (v in names(tested)) if (!have[[v]] %in% tested[[v]])
  warning(v, " ", have[[v]], " was not tested with this analysis (tested: ", paste(tested[[v]], collapse = ", "), "); compare results/ with results_deposited/ (comparison_to_deposited.csv).", call. = FALSE)
if (!file.exists(OBJECT)) stop("Annotated object not found: ", OBJECT, "\nDownload GSE357870_Lance_SelectedExperiments_CD4_Annotated.rds from GEO (GSE357870) into ", GEO_DIR, " (or set GEO_DIR).", call. = FALSE)

clean_dir <- function(d) {
  marker <- file.path(d, ".written_by_run_all")
  if (dir.exists(d) && length(list.files(d, all.files = TRUE, no.. = TRUE))) {
    if (CLEAN_RESULTS && file.exists(marker)) unlink(d, recursive = TRUE)
    else stop(d, " is not empty. Choose a new RESULTS_DIR, or set CLEAN_RESULTS <- TRUE to delete a previous run's output.", call. = FALSE)
  }
  dir.create(d, recursive = TRUE, showWarnings = FALSE); invisible(file.create(marker))
}
compare_csv <- function(dep_dir, new_dir) {
  dep <- list.files(dep_dir, pattern = "\\.csv$", recursive = TRUE)
  do.call(rbind, lapply(dep, function(f) {
    a <- file.path(dep_dir, f); b <- file.path(new_dir, f)
    if (!file.exists(b)) return(data.frame(file = f, status = "not regenerated"))
    if (unname(tools::md5sum(a)) == unname(tools::md5sum(b))) return(data.frame(file = f, status = "identical"))
    ra <- suppressMessages(readr::read_csv(a, col_types = readr::cols(.default = "c"), progress = FALSE)); rb <- suppressMessages(readr::read_csv(b, col_types = readr::cols(.default = "c"), progress = FALSE))
    same <- identical(dim(ra), dim(rb)) && identical(names(ra), names(rb)) && all(vapply(seq_along(ra), function(i) {
      x <- ra[[i]]; y <- rb[[i]]; nx <- suppressWarnings(as.numeric(x)); ny <- suppressWarnings(as.numeric(y))
      if (identical(x, y)) TRUE else if (identical(is.na(nx), is.na(x)) && identical(is.na(ny), is.na(y))) isTRUE(all.equal(nx, ny, tolerance = 1e-8)) else FALSE }, logical(1)))
    data.frame(file = f, status = if (same) "equal (numeric tolerance 1e-8)" else "DIFFERENT")
  }))
}

# ---- 1. figures, statistics and markers from the annotated object ---------------------------------------------------------------------------
clean_dir(RESULTS_DIR)
Sys.setenv(GEO_DIR = GEO_DIR, SCRNA_OUT = RESULTS_DIR)
say("Figures from the annotated object: ", OBJECT)
sys.source(file.path(ROOT, "scRNAseq_deposit", "scripts", "Figures_from_annotated_object.R"), envir = new.env(parent = globalenv()), keep.source = FALSE)
cmp <- compare_csv(DEPOSITED_DIR, RESULTS_DIR)
utils::write.csv(cmp, file.path(RESULTS_DIR, "comparison_to_deposited.csv"), row.names = FALSE)
say("Compared with results_deposited/scRNA:"); print(table(cmp$status))
if (any(cmp$status == "DIFFERENT")) warning("Files that differ from the submitted results: see ", file.path(RESULTS_DIR, "comparison_to_deposited.csv"), call. = FALSE)

# ---- 2. optional: processing from the count matrices ----------------------------------------------------------------------------------------
if (RUN_PROCESSING) {
  proc_dir <- file.path(dirname(RESULTS_DIR), "scRNA_from_matrices"); clean_dir(proc_dir)
  source(file.path(ROOT, "scRNAseq_deposit", "scripts", "stage_geo_matrices.R"))
  stage_geo_matrices(GEO_DIR, file.path(proc_dir, "matrices"))
  Sys.setenv(MATRIX_DIR = file.path(proc_dir, "matrices"), SCRNA_OUT = proc_dir)
  say("Processing the count matrices (long; several GB of memory)")
  sys.source(file.path(ROOT, "scRNAseq_deposit", "scripts", "Manuscript.scRNA.R"), envir = new.env(parent = globalenv()), keep.source = FALSE)
  # annotation concordance with the deposited object (cells present in both)
  new <- readRDS(file.path(proc_dir, "CD4.Annotated.rds")); ref <- readRDS(OBJECT)
  shared <- intersect(colnames(new), colnames(ref))
  say("Cells: rebuilt ", ncol(new), ", GEO object ", ncol(ref), ", shared barcodes ", length(shared))
  if (length(shared)) { tab <- table(new$Cell.Types[match(shared, colnames(new))], ref$Cell.Types[match(shared, colnames(ref))]); print(tab)
    say("Cell.Types agreement among shared cells: ", round(100 * sum(diag(tab)) / sum(tab), 2), "%") }
  else { print(table(rebuilt = new$Cell.Types)); print(table(GEO = ref$Cell.Types)) }
}
writeLines(capture.output(sessionInfo()), file.path(RESULTS_DIR, "sessionInfo.txt"))
say("Finished. Results: ", RESULTS_DIR)
