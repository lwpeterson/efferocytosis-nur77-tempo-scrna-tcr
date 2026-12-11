# Clonality analysis package: bulk vs tempo+ T cells, polyclonal and Tclib

Compares clonal expansion in bulk and tempo+ CD4+ T cells from wild-type (WT) mice, in two
experiments. Clonotypes are defined by CDR3 amino acid sequence (aa), the analysis reported in the manuscript.

| Experiment | Core run | Bulk (sort) | Tempo+ (sort) | Clonotype |
|---|---|---|---|---|
| Polyclonal (negative control) | SR011178 | Bulk_control, hashtags 1-4, efferoA20 WT (total) | efferoWt, hashtags 1-4, efferoA20 WT (tempo reporter+) | Paired TRA + TRB |
| Tclib | SR011038 | Tclib_Seq_Bulk, hashtags 10-13, WT (total) | Tclib_Seq_Tempo, hashtags 10-13, WT (tempo reporter+) | TRA only (TRB not sequenced) |

**Replicate unit.** In the Tclib experiment each hashtag is one individual mouse (4 mice). In the polyclonal experiment each
hashtag is a group pooled from 4-6 littermates, so there are 4 pooled groups. Below, "mouse" (and the `mouse` column in the
tables) means one hashtag-defined sample: an individual mouse in Tclib and a pooled littermate group in polyclonal.

This folder is the `clonality_deposit/` part of the deposit. The single-cell RNA analysis (clustering,
cell-type annotation, Fig. 4 and Extended Data Figs. 4-5) is in `../scRNAseq_deposit/` and starts from the
same Cell Ranger runs. The two analyses share no files: clonality reads Cell Ranger contig tables and
hashtag calls directly and does not use the Seurat object.

## Upstream data flow

```
Core (10x Genomics Chromium 5' v3: GEX + V(D)J-T + TotalSeq-C hashtags)
  -> FASTQ                                        (GEO/SRA; not in this repo)
  -> Cell Ranger multi 10.0.0                     (run by the sequencing core)
       outs/ files copied verbatim into input/core/        (md5 in core_files_manifest.csv)
  -> R/prepare_inputs.R     -> input/polyclonal/, input/tclib/   (same steps for both experiments; kept in the repo)
  -> R/analysis.R           -> results/clonality/<cohort>_aa/{tables,figures}   (results_deposited/clonality/ holds the submitted results)
```

The Seurat/annotation steps that feed the scRNA figures are a separate branch from the same Cell
Ranger outputs (see `../scRNAseq_deposit/README.md`). Cell Ranger itself was run by the core, and the exact
command and sample sheets are not in this repo; `config.csv` in each `input/core/<experiment>/<sort>/`
is the Cell Ranger multi configuration used.

## Package contents

```
run_all_clonality.R           (repository root) runs the analysis and compares it with the submitted results
clonality_deposit/
  README.md                     this document (methods, provenance, results summary)
  geo_file_map.tsv              maps each input/core file to its GEO sample and md5
  LWP_10X_scRNATCRseq_log.tsv   lab key (sample, hashtag, genotype, APC, sort group)
  R/
    geo_files.R                   finds the downloaded GEO files (geo_data/, or the folder in GEO_DIR)
    prepare_inputs.R              GEO files -> input/{polyclonal,tclib}/ (only with FROM_GEO)
    functions.R                   shared analysis functions
    analysis.R                    runs the two analyses
  input/
    core/                  Cell Ranger configs, QC metrics and hashtag calls (the matrices and contig tables are in GEO)
    polyclonal/, tclib/    the input of the analysis: contigs_bulk.csv, contigs_tempo.csv (cell contigs from GEO) and barcode_hashtags.csv
results_deposited/clonality/     results of the submission (never written to)
  polyclonal_aa/, tclib_aa/
    tables/              Prism-ready CSV tables
    figures/             PDF figures
  qc/, sessionInfo.txt, file_index.csv (md5 of every file in input/, the results and R/ at deposit)
results/clonality/               written by run_all_clonality.R (same layout; not committed)
```

## How to reproduce

From the repository root: `Rscript run_all_clonality.R` (or `source("run_all_clonality.R")`). The analysis needs R and the tidyverse only.

- **Default:** the analysis runs from the files kept in `input/` (the filtered cell contig tables and the hashtag key per barcode),
  so nothing has to be downloaded. Outputs go to `results/clonality/` (a new folder; `results_deposited/clonality/` is never written to),
  and the tables are compared with the submitted ones (`results/clonality/comparison_to_deposited.csv`).
- **From GEO (`FROM_GEO <- TRUE`):** first rebuilds `input/` from the Cell Ranger files in GEO (series GSE357870): the
  `filtered_feature_bc_matrix.h5` and `all_contig_annotations.csv.gz` of the four libraries, saved with their GEO names and without
  unzipping in `geo_data/` at the repository root (listed in `geo_data/README.md` and `geo_file_map.tsv`) or in the folder `GEO_DIR`.
  The script lists missing files, reads the contig tables and the `.h5` hashtag counts with Seurat's `Read10X_h5` (Seurat is needed only
  here), writes the rebuilt inputs to `results/clonality/input/`, checks that they are identical to the committed ones
  (`inputs_rebuilt_vs_committed.csv`) and runs the analysis on them.
- Both modes reproduce the submitted tables exactly (checked 2026-12-11: 14 of 14 tables identical; the hashtag concordance check
  `qc/polyclonal_hashtag_concordance.csv` is written only from GEO).

## Software versions

Versions for this clonality analysis (full list in `results_deposited/clonality/sessionInfo.txt`): R 4.6.0, tidyverse 2.0.0,
Seurat 5.5.0 (only for `Read10X_h5`), Cell Ranger multi 10.0.0. The scRNA-seq analysis in
`../scRNAseq_deposit/` was run separately and has its own versions (R 4.5.2, Seurat 5.4.0 per the
manuscript Methods); the deposit as a whole therefore spans more than one environment. Across the whole
study Cell Ranger 9.0.1 (pilot SR009080) and 10.0.0 (all other runs) were used.

## Linking to GEO

`geo_file_map.tsv` has one row for each input file that is also in the GEO deposit (12 files: the filtered
`.h5` matrix, `all_contig_annotations.csv` and `feature_reference.csv` for each of the four libraries used here):
GEO series (GSE357870), GEO sample accession (GSM), Cell Ranger library, experiment, sort group, file name, md5, GEO
file name, whether the GEO copy matches the md5 (all 12 do, after decompressing the `.csv.gz` files), and the
path where to save it (`geo_data_path`). None of these 12 files is stored in this repository. The scripts need two file types per
library: `filtered_feature_bc_matrix.h5` and `all_contig_annotations.csv`. The Cell Ranger configs, QC metrics and hashtag calls
in `input/core/` are not part of the GEO file list and are kept here.

## Provenance and checksums

`input/core/core_files_manifest.csv` lists every copied file, its source path relative to the core
delivery folder `Lance_10X/` (the core's Cell Ranger multi output, `Peterson_vdj_multi_SR011038_10X` and
`Peterson_vdj_multi_SR011178_10X`), and its md5. All copies were checked against the core. Both
experiments include the filtered `.h5` matrices, contig annotations, configs, feature references, and QC
metrics. For SR011178 the Cell Ranger multi tag calls are also included; they are used only for a
concordance check (`results_deposited/clonality/qc/polyclonal_hashtag_concordance.csv`).

Lab key: `LWP_10X_scRNATCRseq_log.tsv`. Sort groups are `total` (bulk) and `tempo` (reporter-positive).
Other runs in the key are not used here:

- SR011178 hashtags 6-9 in Bulk_control and in Mix_controls: RNA analysis only; not in the clonality analysis.
- SR011178 Mix_controls hashtags 10-13 and SR011038 hashtags 6-9: not analysed.
- SR009080 tempo_seq1: a pilot with hashtags 1-5 and tempo sorting only. It has no bulk control, so
  it cannot show enrichment and is used only for phenotype analysis.

## Inputs and definitions

- **Cells.** Only cells with a productive contig for each required chain were kept. Polyclonal
  required TRA and TRB. Tclib required TRA. Contigs for both experiments come from the library-level
  `all_contig_annotations.csv`, restricted to cells (`is_cell`); this is the same contig set as Cell
  Ranger's `filtered_contig_annotations.csv` (verified for Tclib; all productive in-cell SR011178 contigs
  are high-confidence and full length).
- **WT only.** Polyclonal hashtags 1-4. Tclib hashtags 10-13. Other hashtags were dropped.
- **Hashtag assignment.** Both experiments: the hashtag with the highest UMI count per barcode in the
  filtered feature matrix, if the count is above zero (SR011038 has no Cell Ranger tag calls).
- **Clonotype key.** Per chain: CDR3 amino acid + TRAV + TRAJ. Multiple productive contigs of a chain
  in one cell are keyed together, so each cell belongs to one clonotype.
- **Denominator.** Cells with the required chains in each mouse sample.

## Analysis

- **Cells per clonotype.** Clonotypes with >= 2 cells, as a percentage of each sample's clonotypes.
- **Public sharing.** For each clonotype, the number of bulk mice and the number of tempo+ mice that
  carry it. Each mouse counts once per clonotype.
- **Enrichment.** Per mouse, the percentage of sample cells for each clonotype in each condition.
  The mean log2 fold change (tempo+ over bulk) uses a Haldane-Anscombe correction (+0.5 cells in the
  numerator, +1 in the denominator), averaged over mice. A one-tailed paired t-test across the four
  mice tests tempo+ > bulk, with Benjamini-Hochberg correction across testable clonotypes within each
  analysis. A clonotype is testable if it has at least 5 tempo+ cells across mice.
- **Replication.** The four hashtag-defined samples per condition are the replicates (individual mice in Tclib,
  pooled littermate groups in polyclonal). Cells are summed within each sample and never pooled across
  samples for inference.

## Results summary

Counts from `results_deposited/clonality/*/tables/table3_enrichment_all_clonotypes.csv` (one-tailed paired t-test):

| Analysis | Clonotypes | Testable | Raw p < 0.05 | FDR < 0.05 |
|---|---|---|---|---|
| Polyclonal, CDR3 aa, TRA+TRB | 4,775 | 1 | 0 | 0 |
| Tclib, CDR3 aa, TRA only | 1,343 | 18 | 9 | 4 |

- The four Tclib aa hits are C001 to C004 in `results_deposited/clonality/tclib_aa/tables/table4_top20_enriched.csv`.
  Two of them are TRAV4N-4/TRAJ11 clonotypes whose CDR3s differ by one residue. C001 has no bulk
  cells in any mouse, so its test rests on the tempo values alone. Treat these four as one or two
  signals, not four independent clonotypes.
- The polyclonal analyses have one testable clonotype each, so the enrichment test has essentially no
  power there. Its sharing results are not informative either.

## Methods

**Cell sorting and co-culture.** For single-cell RNA and TCR sequencing, CD4+ T cells from Nur77-Tempo mice
(polyclonal: 4 groups pooled from 4-6 littermates each) or 4 Tcli-beta+/- Foxp3GFP Nur77-Tempo mice (Tclib) were stained with CellTrace Far Red (Invitrogen) and independently co-cultured with control or efferocytic BM-APCs for 8 h.
Harvested cultures were incubated with anti-CD11b-biotin and anti-B220-biotin and depleted by
magnetic bead negative selection (BioLegend). Enriched cells were stained with TotalSeq-C hashing
antibodies and fluorescent antibodies. Total and Nur77-Tempo^blue (tempo) CD4+ T cells were sorted on a
FACSAria II as live (eFluor 780), CD11b- (biotin), B220- (biotin; streptavidin-PerCP-Cy5.5), CellTrace
Far Red+, CD90.2+ (PE-Cy7), CD8a- (FITC), and CD4+ (BV785) lymphocytes. Hashtags were applied to each population
before pooling, so the hashtag-to-mouse map comes from the investigator's labelling. The efferoA20
co-culture applies to all analysed libraries; BMDC-only controls were included in the RNA analysis only.

**Sequencing and processing.** Single-cell RNA and paired TCR sequencing were performed on the 10x
Genomics Chromium platform with Single Cell 5' PE v3 chemistry (gene expression, V(D)J-T, and TotalSeq-C
hashtag antibody capture). Sequencing was on an Illumina instrument (run-ID prefixes LH00180 and LH00195) with 151 bp
R1 and R2 reads. Libraries were processed with
Cell Ranger multi, version 10.0.0, against the
mm10 GEX reference (refdata-gex-mm10-2020-A) and the GRCm38 alts Ensembl 7.0.0 VDJ reference.

Read depth and cell recovery (Cell Ranger library metrics):

| Experiment | Library (sort) | GEX cells | GEX reads/cell | VDJ-T cells | VDJ-T reads/cell | Productive TRA (fraction of VDJ cells) | Productive TRB (fraction of VDJ cells) |
|---|---|---|---|---|---|---|---|
| Polyclonal (SR011178) | Bulk_control (total) | 12,770 | 70,128 | 5,756 | 13,566 | 58% | 80% |
| Polyclonal (SR011178) | efferoWt (tempo) | 7,344 | 108,904 | 5,326 | 18,852 | 88% | 82% |
| Tclib (SR011038) | Tclib_Seq_Bulk (total) | 5,484 | 220,568 | 3,378 | 30,242 | 100% | 0.3% |
| Tclib (SR011038) | Tclib_Seq_Tempo (tempo) | 2,882 | 371,173 | 1,351 | 79,557 | 100% | 0.1% |

Per-library median GEX UMIs and genes per cell (sample metrics): Tclib bulk 8,381 and 2,592; Tclib
tempo 10,741 and 2,746. Polyclonal per-hashtag values are in `input/core/polyclonal_SR011178/*/qc_sample_metrics.csv`.
Tclib VDJ valid-barcode fractions were 0.78 (bulk) and 0.81 (tempo), lower than in the polyclonal libraries.

Hashtag oligos assigned cells to mice. In both experiments each barcode was assigned to the hashtag with
the highest UMI count in the filtered feature matrix, provided the count was greater than zero.

**Quality control and filtering.** Cells were those called by Cell Ranger. Only cells with a productive
contig for each required chain were analysed (TRA and TRB for the polyclonal paired key, TRA for Tclib),
and only productive contigs were used. Only WT mice (polyclonal hashtags 1-4, Tclib hashtags 10-13) were
analysed. Clonotypes with fewer than 5 tempo+ cells across mice were not tested for enrichment. Each cell
contributes to one clonotype, because all productive contigs of a chain are keyed together.

**Clonotypes.** Clonotypes were defined per cell from productive contigs as CDR3 amino acid
sequence with TRAV and TRAJ for each chain. Polyclonal clonotypes used paired TRA and TRB. Tclib clonotypes
used TRA only, because TRB was not sequenced in that experiment. Counts are cells, not reads.

**Enrichment.** For each clonotype, the percentage of sample cells was computed per mouse for bulk and
tempo+. The per-mouse log2 fold change (tempo+ over bulk) used a Haldane-Anscombe correction (+0.5 cells
in the numerator, +1 cell in the denominator), and the mean across the four mice was reported. A
one-tailed paired t-test across the four mice tested tempo+ > bulk, with Benjamini-Hochberg correction
across testable clonotypes within each analysis. The four hashtag-defined samples are the replicates, and cells were not pooled
across samples for inference.
