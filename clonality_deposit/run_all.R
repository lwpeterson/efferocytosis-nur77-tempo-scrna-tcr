## run_all.R
## Reproduces the clonality analysis. Run from the clonality_deposit/ folder, in a fresh R session: source("run_all.R")
## Requirements: tidyverse; Seurat (Read10X_h5) for R/prepare_inputs.R.
## Inputs: the filtered_feature_bc_matrix.h5 and all_contig_annotations.csv(.gz) of the four libraries, from GEO (GSE357870),
## saved with their GEO names in geo_data/ at the repository root (or in the folder named by the environment variable GEO_DIR).

source("R/geo_files.R")
needed <- do.call(rbind, lapply(unlist(geo_libraries), function(lib)
  data.frame(library = lib, file = c("filtered_feature_bc_matrix.h5", "all_contig_annotations.csv"))))
needed$path <- mapply(geo_file, needed$library, needed$file)
if (anyNA(needed$path)) {
  stop("Input files not found in '", normalizePath(geo_dir, mustWork = FALSE), "'. Download these from GEO (GSE357870) into that folder ",
       "(or set GEO_DIR); the GEO names are GSM<id>_<library>.<file>, and .gz files need not be unzipped:\n  ",
       paste(paste0(needed$library, ".", needed$file)[is.na(needed$path)], collapse = "\n  "), call. = FALSE)
}

source("R/prepare_inputs.R")   # GEO files -> input/polyclonal, input/tclib
source("R/analysis.R")         # input/*   -> output/<cohort>_<key>/
