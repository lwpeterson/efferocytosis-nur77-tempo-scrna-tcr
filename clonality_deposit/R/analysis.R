## analysis.R
## Runs the two clonality analyses: polyclonal and Tclib, with the CDR3 amino acid (aa) key.
## Polyclonal clonotype = TRA + TRB (cells need both chains). Tclib clonotype = TRA (TRB not sequenced).
## Shared code is in R/functions.R. Run from the clonality_deposit/ folder, after the
## prepare_inputs scripts: source("R/analysis.R")

source("R/functions.R")

settings <- tribble(
  ~input_dir,          ~cohort,      ~require_trb, ~out_dir,
  "input/polyclonal",  "Polyclonal", TRUE,         "output/polyclonal_aa",
  "input/tclib",       "Tclib",      FALSE,        "output/tclib_aa"
)

summary_tbl <- pmap(settings, run_analysis) |> list_rbind()
print(summary_tbl)
