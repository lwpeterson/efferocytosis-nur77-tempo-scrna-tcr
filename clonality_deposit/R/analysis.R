## analysis.R
## Runs the two clonality analyses: polyclonal and Tclib, with the CDR3 amino acid (aa) key.
## Polyclonal clonotype = TRA + TRB (cells need both chains). Tclib clonotype = TRA (TRB not sequenced).
## Shared code is in R/functions.R. Normally run by run_all_clonality.R (repository root); alone, run it from the clonality_deposit/ folder.
## Inputs: CLONALITY_INPUT (default input/, the committed contig tables and hashtag keys); outputs: CLONALITY_OUT (default ../results/clonality).

source("R/functions.R")

in_root  <- if (exists("CLONALITY_INPUT")) CLONALITY_INPUT else "input"
out_root <- if (exists("CLONALITY_OUT")) CLONALITY_OUT else file.path("..", "results", "clonality")
settings <- tribble(
  ~input_dir,                         ~cohort,      ~require_trb, ~out_dir,
  file.path(in_root, "polyclonal"),   "Polyclonal", TRUE,         file.path(out_root, "polyclonal_aa"),
  file.path(in_root, "tclib"),        "Tclib",      FALSE,        file.path(out_root, "tclib_aa")
)

summary_tbl <- pmap(settings, run_analysis) |> list_rbind()
print(summary_tbl)
