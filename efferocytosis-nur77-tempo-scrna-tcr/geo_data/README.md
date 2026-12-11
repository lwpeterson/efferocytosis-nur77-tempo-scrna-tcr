# geo_data/

Save here the files downloaded from GEO (series **GSE357870**), with their GEO names. This folder's contents are not committed.
The scripts look here by default (`../geo_data` from `clonality_deposit/` and `scRNAseq_deposit/`); set the environment variable
`GEO_DIR` to use another folder. `.gz` files need not be unzipped.

## For `clonality_deposit/` (`source("run_all.R")`)

| GEO sample | File to save |
|---|---|
| GSM10249233 | `GSM10249233_SR011178_0413-01_Bulk_control.all_contig_annotations.csv.gz` |
| GSM10249227 | `GSM10249227_SR011178_0413-01_Bulk_control.filtered_feature_bc_matrix.h5` |
| GSM10249232 | `GSM10249232_SR011178_0413-02_efferoWt.all_contig_annotations.csv.gz` |
| GSM10249226 | `GSM10249226_SR011178_0413-02_efferoWt.filtered_feature_bc_matrix.h5` |
| GSM10249230 | `GSM10249230_SR011038_Tclib_Seq_Bulk.all_contig_annotations.csv.gz` |
| GSM10249224 | `GSM10249224_SR011038_Tclib_Seq_Bulk.filtered_feature_bc_matrix.h5` |
| GSM10249229 | `GSM10249229_SR011038_Tclib_Seq_Tempo.all_contig_annotations.csv.gz` |
| GSM10249223 | `GSM10249223_SR011038_Tclib_Seq_Tempo.filtered_feature_bc_matrix.h5` |

## For `scRNAseq_deposit/scripts/Figures_from_annotated_object.R`

| File to save |
|---|
| `GSE357870_Lance_SelectedExperiments_CD4_Annotated.rds` |

## For `scRNAseq_deposit/scripts/Manuscript.scRNA.R` (processing from the count matrices)

The count matrices in `GSE357870_RAW/`; that script expects them in one flat folder named `<library>.filtered_feature_bc_matrix.h5`,
so remove the `GSM<id>_` prefix (see its header and `scRNAseq_deposit/README.md`).
