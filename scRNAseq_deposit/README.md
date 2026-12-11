# scRNA-seq analysis (Fig. 4, Extended Data Figs. 4-5)

Single-cell RNA analysis of total and Nur77-Tempo-blue CD4+ T cells from Nur77-Tempo mice co-cultured for 8 h with control
(BMDC) or efferocytic BM-APCs. The TCR clonality analysis is a separate branch (`../clonality_deposit/`).

## Data in GEO (GSE357870)

- `GSE357870_Lance_SelectedExperiments_CD4_Annotated.rds`: the annotated Seurat object (28,539 CD4 T cells; `Cell.Types` holds
  the final cell-type labels, plus the UMAP). It includes the MHC-II-deficient cells, which the scripts below remove.
- `GSE357870_Lance_SelectedExperiments_CD4_CellMetadata.csv.gz`: per-cell metadata (sample, hashtag, condition, cell type,
  cluster, TCR clonotype). `..._Mouse_Sample_Map.csv.gz`: sample key.
- Count matrices, TCR contig tables, feature references and FASTQ for each library (`GSE357870_RAW/`).

## Reproducing the figures and the cell-type marker table

From the repository root: `Rscript run_all_scRNA.R`. It runs `scripts/Figures_from_annotated_object.R` on the annotated object (save
`GSE357870_Lance_SelectedExperiments_CD4_Annotated.rds` from GEO in `geo_data/`, or in the folder named by `GEO_DIR`) and writes the figure panels, the paired
statistics and the marker genes of the nine cell types to `results/scRNA/`. `results_deposited/scRNA/` holds the submitted results and is never written to;
the CSV tables are compared with it at the end. Setting `RUN_PROCESSING <- TRUE` also rebuilds the annotated object from the GEO count matrices (below).

`Cell.Type.Markers.csv` (positive markers per cell type; `FindAllMarkers`, Wilcoxon, min.pct 0.1, log2FC threshold 0.1,
wild-type cells) is the table of differentially expressed genes of the annotated cell types.

## Processing from the count matrices (`scripts/Manuscript.scRNA.R`)

The script that builds the annotated object from the GEO count matrices (the sample/condition table is in the script; seed 42). `run_all_scRNA.R` with
`RUN_PROCESSING <- TRUE` links the downloaded `GSE357870_RAW/*.h5` matrices into the flat folder the script reads (`scripts/stage_geo_matrices.R`: the `GSM<id>_` prefix
removed and `__` before the hashtag or mouse number), runs the script into `results/scRNA_from_matrices/` and compares the rebuilt cell types with the GEO object. The script was run with R 4.5.2, Seurat 5.4.0 (SeuratObject 5.3.0), dplyr 1.2.0, tidyr 1.3.2, ggplot2 4.0.2, ggrepel
0.9.6; SoupX and scDblFinder are also required. Cell types are assigned in step 5 from the cluster numbers of the original
clustering, so the annotated object in GEO is the reference for the labels. This path has not been rerun from the repository layout; the figure and
marker tables above are the reproducible part.

| Run | Library | Hashtags | Matrices used |
|---|---|---|---|
| SR009080 | tempo_seq1 (pilot) | Mouse_1-5 | per-mouse filtered matrices |
| SR011178 | 0413-01_Bulk_control | 1-4; 6-9 | per-hashtag filtered matrices (Cell Ranger assignments) |
| SR011178 | 0413-02_efferoWt | 1-4 | per-hashtag filtered matrices |
| SR011178 | 0413-03_Mix_controls | 6-9 | per-hashtag filtered matrices |
| SR011038 | Tclib_Seq_Bulk, Tclib_Seq_Tempo | 10-13 | pooled filtered matrices; hashtags assigned in the script |

Other hashtagged samples in the same runs are present in the matrices and are removed before the final embedding.

1. Sample design table (mouse, hashtag, condition per sample).
2. Per-mouse (pilot) and per-hashtag (SR011178) matrices are read as Cell Ranger assigned them. For SR011038 (no Cell
   Ranger hashtag calls), hashtags are assigned from the antibody-capture counts (CLR normalisation, Seurat HTODemux,
   `positive.quantile = 0.99`) and only singlets are kept; cells are first filtered as in the core pipeline
   (gene-count IQR filter, UMI >= 100, mitochondrial <= 10%), ambient RNA is estimated with SoupX, and doublets are
   removed with scDblFinder.
3. The other experiments are filtered per experiment (gene and UMI IQR bounds, mitochondrial <= 10%). T cells are
   selected by Cd3d/Cd3e/Trac expression, and CD4 T cells by Cd4 or absence of Cd8a/Cd8b1.
4. Joint analysis of the CD4 cells: NormalizeData, 2,500 variable features, 30 PCs, layers split by experiment and
   integrated with CCAIntegration (PCs 1-25), UMAP, clusters at resolution 1.1, Wilcoxon cluster markers.
5. Cluster labels (nine cell types plus residual "Other"), then the MHC-II-deficient samples and "Other" cells are removed and
   the embedding and clustering are regenerated.
6. Figure panels and statistics (the same code as `Figures_from_annotated_object.R`).

## Outputs and figure map

| Panel | Output file in `results/scRNA/` (submitted copy: `results_deposited/scRNA/`) |
|---|---|
| Fig. 4b, 4c | `Fig4b.UMAP.pdf`, `Fig4c.CuratedMarkers.pdf` |
| Fig. 4d, 4e | `Fig4d.Effero.UMAP.pdf`, `Fig4e.Effero.CellTypePercent.pdf` and `Fig4e.PairedStats.csv` |
| Extended Data 4a, 4b | `ExtData4a.UMAP.ByCellType.pdf`, `ExtData4b.BMDC.UMAP.pdf`, `ExtData4c.CellTypePercent.ByMouse.pdf`, `ExtData4d.*` |
| Extended Data 5b, 5c | `ExtData5b.Tclib.UMAP.pdf`, `ExtData5c.Tclib.CellTypePercent.pdf` and `ExtData5c.PairedStats.csv` |

TCR enrichment and flow-cytometry panels are analysed separately.

## Supporting files

`supporting_data/` holds the Cell Ranger configs, QC metrics, hashtag calls and sample key for these libraries.

## Citation

GEO accession: GSE357870. Code archive, license and citation: see the top-level README.
