# stage_geo_matrices.R -- arranges the count matrices downloaded from GEO (GSE357870_RAW/) into the flat folder that Manuscript.scRNA.R reads.
# GEO names:    GSM<id>_<library>[_Hashtag<nn>_TotalSeqC | _Mouse_<n>].filtered_feature_bc_matrix.h5   (and .raw_feature_bc_matrix.h5)
# Script names: <library>[__Hashtag<nn>_TotalSeqC | __Mouse_<n>].filtered_feature_bc_matrix.h5          (no GSM prefix; "__" before the hashtag or mouse)
# Links (or copies, where links are not possible) are created, so no data is duplicated on disk.
stage_geo_matrices <- function(geo_dir, out_dir) {
  files <- list.files(geo_dir, pattern = "^GSM[0-9]+_.*\\.(filtered|raw)_feature_bc_matrix\\.h5$", full.names = TRUE)
  if (!length(files)) stop("No count matrices (GSM*_*.filtered_feature_bc_matrix.h5) in ", geo_dir, call. = FALSE)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  flat <- sub("^GSM[0-9]+_", "", basename(files))
  flat <- sub("_(Hashtag[0-9]+_TotalSeqC|Mouse_[0-9]+)\\.", "__\\1.", flat)
  keep <- !duplicated(flat)
  for (i in which(keep)) {
    dest <- file.path(out_dir, flat[i]); unlink(dest)
    if (!isTRUE(file.symlink(normalizePath(files[i]), dest))) file.copy(files[i], dest)
  }
  message("Staged ", sum(keep), " matrices in ", out_dir)
  invisible(file.path(out_dir, flat[keep]))
}
