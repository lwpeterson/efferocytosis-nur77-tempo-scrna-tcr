# Results

Output of `scRNAseq_deposit/scripts/Figures_from_annotated_object.R` (via `run_all_scRNA.R`), run on the annotated object in GEO (GSE357870), wild-type cells only:

- Figure panels: `Fig4b.UMAP.pdf`, `Fig4c.CuratedMarkers.pdf`, `Fig4d.Effero.UMAP.pdf`, `Fig4e.Effero.CellTypePercent.pdf`,
  `ExtData4a.UMAP.ByCellType.pdf`, `ExtData4b.BMDC.UMAP.pdf`, `ExtData4c.CellTypePercent.ByMouse.pdf`,
  `ExtData4d.BMDC.CellTypePercent.pdf`, `ExtData5b.Tclib.UMAP.pdf`, `ExtData5c.Tclib.CellTypePercent.pdf`.
- Statistics: `Fig4e.PairedStats.csv`, `ExtData4d.PairedStats.csv`, `ExtData5c.PairedStats.csv` (mouse-paired t-tests, Holm-Sidak).
- `CellType.Fractions.ByMouse.csv`: cell-type percentages per sorted mouse sample.
- `Cell.Type.Markers.csv`: marker genes of the nine cell types (table of differentially expressed genes).
- `SessionInfo.txt`: R and package versions used.
