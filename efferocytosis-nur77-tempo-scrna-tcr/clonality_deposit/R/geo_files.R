## geo_files.R: locate the input files downloaded from GEO (series GSE357870).
## Save the files, with their GEO names, in geo_data/ at the repository root (the default, ../geo_data when run from
## clonality_deposit/), or point the environment variable GEO_DIR to the folder that holds them.
geo_dir <- Sys.getenv("GEO_DIR", unset = file.path("..", "geo_data"))

## Cell Ranger libraries behind each analysis (bulk = total CD4, tempo = Tempo-sorted)
geo_libraries <- list(
  polyclonal = c(bulk = "SR011178_0413-01_Bulk_control", tempo = "SR011178_0413-02_efferoWt"),
  tclib      = c(bulk = "SR011038_Tclib_Seq_Bulk",       tempo = "SR011038_Tclib_Seq_Tempo")
)

## Path of GSM<id>_<library>.<name>[.gz] in geo_dir, or NA if it is not there exactly once
geo_file <- function(library, name) {
  pattern <- paste0("^GSM[0-9]+_", library, "\\.", gsub(".", "\\.", name, fixed = TRUE), "(\\.gz)?$")
  hits <- list.files(geo_dir, pattern = pattern, full.names = TRUE)
  if (length(hits) == 1) hits else NA_character_
}
