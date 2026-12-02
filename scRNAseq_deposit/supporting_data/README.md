# Supporting data (scRNA-seq libraries)

Small Cell Ranger files and the sample key for the libraries used in the scRNA-seq analysis, kept here for reviewers. The
count matrices, contigs and raw data are in GEO.

## `cellranger/<library>/`
Copied unchanged from the sequencing core's Cell Ranger multi outputs:

| File | Content |
|---|---|
| `config.csv` | Cell Ranger configuration (references, libraries, sample/hashtag map) |
| `qc_library_metrics.csv`, `qc_sample_metrics.csv` | Cell Ranger QC metrics (reads, cells, TCR recovery) |
| `tag_calls_per_cell.csv` | Cell Ranger hashtag call per cell barcode (SR009080 and SR011178 only; SR011038 was run without a `[samples]` section) |

Libraries: SR009080_tempo_seq1 (Cell Ranger 9.0.1; per-mouse layout, see `../README.md`); SR011038_Tclib_Seq_Bulk and
_Tempo; SR011178_0413-01_Bulk_control, -02_efferoWt and -03_Mix_controls (10.0.0).

## `metadata/sample_key.tsv`
Hashtag-to-sample key per library: mouse, APC treatment, APC genotype, sort group.
