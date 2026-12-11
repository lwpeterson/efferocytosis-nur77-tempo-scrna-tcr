## prepare_inputs.R
## Builds input/polyclonal/ and input/tclib/ from the Cell Ranger multi outputs downloaded from GEO (see R/geo_files.R).
## Both experiments are processed identically:
##   Contigs : library-level vdj_t/all_contig_annotations.csv, restricted to is_cell contigs.
##             (Productivity and chain are filtered later, in functions.R.)
##   Hashtag : each cell barcode is assigned to the hashtag with the highest UMI count in
##             filtered_feature_bc_matrix.h5 (Antibody Capture), if that count is > 0.
##             WT hashtags only; all other hashtags are dropped.
## Cell Ranger multi tag calls exist only for SR011178 (SR011038 was run without a [samples] section).
## For SR011178 they are used as a concordance check only (output/qc/polyclonal_hashtag_concordance.csv).
## Requires Seurat (Read10X_h5) and the filtered_feature_bc_matrix.h5 and all_contig_annotations.csv of the four libraries (GEO).
## Run by run_all_clonality.R with FROM_GEO <- TRUE (from the clonality_deposit/ folder). Writes to CLONALITY_INPUT (default input/);
## run_all_clonality.R points it at results/clonality/input so the committed input/ is not overwritten and can be compared.

suppressPackageStartupMessages({
  library(Seurat)
  library(tidyverse)
})
source("R/geo_files.R")

in_root  <- if (exists("CLONALITY_INPUT")) CLONALITY_INPUT else "input"
out_root <- if (exists("CLONALITY_OUT")) CLONALITY_OUT else file.path("..", "results", "clonality")
cohorts <- tribble(
  ~cohort,       ~core_dir,                     ~out_dir,                         ~wt_hashtags,   # core_dir: Cell Ranger tag calls kept in the repo
  "polyclonal",  "input/core/polyclonal_SR011178", file.path(in_root, "polyclonal"), 1:4,    # Hashtag_C0301-C0304
  "tclib",       "input/core/tclib_SR011038",      file.path(in_root, "tclib"),      10:13   # Hashtag_C0310-C0313
)

hashtag_number <- function(x) as.integer(str_match(x, "^Hashtag(\\d+)_")[, 2])

## Highest-UMI hashtag per barcode (all barcodes in the filtered matrix), before any WT filter
max_umi_calls <- function(h5_path, rt) {
  h5 <- Read10X_h5(h5_path)
  hto <- as.matrix(h5[["Antibody Capture"]])
  best <- apply(hto, 2, which.max)
  tibble(barcode = colnames(hto), run_type = rt,
         feature = rownames(hto)[best],
         umi = hto[cbind(best, seq_along(best))]) |>
    dplyr::filter(umi > 0) |>
    mutate(hashtag_num = hashtag_number(feature))
}

prepare_cohort <- function(cohort, core_dir, out_dir, wt_hashtags) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  libs <- geo_libraries[[cohort]]
  for (rt in c("bulk", "tempo")) {
    read_csv(geo_file(libs[[rt]], "all_contig_annotations.csv"), show_col_types = FALSE) |>
      dplyr::filter(is_cell %in% c(TRUE, "true", "True")) |>
      write_csv(file.path(out_dir, paste0("contigs_", rt, ".csv")))
  }

  calls <- map_dfr(c("bulk", "tempo"), \(rt) max_umi_calls(geo_file(libs[[rt]], "filtered_feature_bc_matrix.h5"), rt))
  calls |>
    dplyr::filter(hashtag_num %in% wt_hashtags) |>
    dplyr::select(barcode, run_type, hashtag_num) |>
    write_csv(file.path(out_dir, "barcode_hashtags.csv"))

  n <- sum(calls$hashtag_num %in% wt_hashtags)
  message(cohort, " inputs written to ", out_dir, ": ", n, " WT barcodes.")
  invisible(calls)
}

calls <- pmap(cohorts, \(cohort, core_dir, out_dir, wt_hashtags)
              prepare_cohort(cohort, core_dir, out_dir, wt_hashtags)) |>
  set_names(cohorts$cohort)

## Concordance of max-UMI assignment with Cell Ranger multi tag calls (SR011178 only)
tag_files <- file.path(cohorts$core_dir[1], c("bulk", "tempo"), "tag_calls_per_cell.csv")
if (all(file.exists(tag_files))) {
  cr <- map2_dfr(tag_files, c("bulk", "tempo"), \(f, rt)
    read_csv(f, show_col_types = FALSE) |>
      transmute(barcode = cell_barcode, run_type = rt, cr_num_features = num_features,
                cr_hashtag = as.integer(str_sub(feature_call, -2))))
  dir.create(file.path(out_root, "qc"), recursive = TRUE, showWarnings = FALSE)
  calls$polyclonal |>
    dplyr::select(barcode, run_type, max_umi_hashtag = hashtag_num) |>
    full_join(cr, by = c("barcode", "run_type")) |>
    mutate(cr_status = case_when(is.na(cr_num_features) ~ "no CR call",
                                 cr_num_features == 1 ~ "CR single call",
                                 TRUE ~ "CR multiple calls"),
           in_wt_max_umi = max_umi_hashtag %in% cohorts$wt_hashtags[[1]],
           in_wt_cr = cr_status == "CR single call" & cr_hashtag %in% cohorts$wt_hashtags[[1]]) |>
    dplyr::count(run_type, cr_status, in_wt_max_umi, in_wt_cr,
                 same_hashtag = max_umi_hashtag == cr_hashtag, name = "barcodes") |>
    write_csv(file.path(out_root, "qc", "polyclonal_hashtag_concordance.csv"))
}
