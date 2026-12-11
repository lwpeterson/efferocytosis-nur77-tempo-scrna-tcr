# Run by run_all_scRNA.R (RUN_PROCESSING <- TRUE), which stages the GEO matrices into a flat folder (scripts/stage_geo_matrices.R) and sets MATRIX_DIR.
# Alone: set MATRIX_DIR (flat folder of <library>.filtered_feature_bc_matrix.h5 files) and SCRNA_OUT, or run from that folder.
# CRAN: Seurat, hdf5r, SoupX, dplyr, tidyr, ggplot2, ggrepel, future.
# Bioconductor: scDblFinder (with SingleCellExperiment and BiocParallel).
library(Seurat)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggrepel)

data_dir <- Sys.getenv("MATRIX_DIR", unset = ".")      # Flat directory containing the GEO matrices.
out_dir <- Sys.getenv("SCRNA_OUT", unset = "results")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
set.seed(42)
options(future.globals.maxSize = 16 * 1024^3)
future::plan("sequential")

# 1. Experimental design: one row per mouse-condition, not per sequencing file.
design <- tibble::tribble(
  ~experiment_accession, ~library, ~apc_treatment, ~apc_genotype, ~sort_group, ~first_tag, ~n_mice,
  "SR009080", "SR009080_tempo_seq1",           "efferoA20", "wt",      "tempo",  1, 5,
  "SR011038", "SR011038_Tclib_Seq_Tempo",     "efferoA20", "mhciiko", "tempo",  6, 4,
  "SR011038", "SR011038_Tclib_Seq_Tempo",     "efferoA20", "wt",      "tempo", 10, 4,
  "SR011038", "SR011038_Tclib_Seq_Bulk",      "efferoA20", "mhciiko", "total",  6, 4,
  "SR011038", "SR011038_Tclib_Seq_Bulk",      "efferoA20", "wt",      "total", 10, 4,
  "SR011178", "SR011178_0413-01_Bulk_control", "efferoA20", "wt",      "total",  1, 4,
  "SR011178", "SR011178_0413-01_Bulk_control", "bmdc",      "wt",      "total",  6, 4,
  "SR011178", "SR011178_0413-02_efferoWt",     "efferoA20", "wt",      "tempo",  1, 4,
  "SR011178", "SR011178_0413-03_Mix_controls", "bmdc",      "wt",      "tempo",  6, 4,
  "SR011178", "SR011178_0413-03_Mix_controls", "efferoA20", "mhciiko", "tempo", 10, 4
) %>%
  uncount(n_mice, .id = "mouse") %>%
  mutate(hashtag = sprintf("Hashtag%02d_TotalSeqC", first_tag + mouse - 1),
         sample_id = paste(library, hashtag, sep = "__"),
         sample_id = if_else(experiment_accession == "SR009080",
                             paste0(library, "__Mouse_", mouse), sample_id),
         condition_key = paste(if_else(apc_treatment == "bmdc", "bmdc", "effero"),
                               apc_genotype, sort_group, sep = "_"),
         condition_key = if_else(experiment_accession == "SR011038",
                                 paste0("tclib_", condition_key), condition_key)) %>%
  select(-first_tag)
write.csv(design, file.path(out_dir, "Sample.Design.csv"), row.names = FALSE)

read_counts <- function(prefix, raw = FALSE) {
  suffix <- if (raw) ".raw_feature_bc_matrix.h5" else ".filtered_feature_bc_matrix.h5"
  Read10X_h5(file.path(data_dir, paste0(prefix, suffix)))
}
gex <- function(x) if (is.list(x)) x[["Gene Expression"]] else x
make_object <- function(counts, info) {
  obj <- CreateSeuratObject(counts, project = info$experiment_accession[1])
  obj$barcode <- colnames(obj)
  obj <- RenameCells(obj, new.names = paste(info$sample_id[1], colnames(obj), sep = "_"))
  for (column in names(info)) obj[[column]] <- rep(info[[column]][1], ncol(obj))
  obj$percent.mt <- PercentageFeatureSet(obj, pattern = "^mt-")
  obj
}

# 2. Cell Ranger per-mouse matrices for SR009080 and per-hashtag matrices for SR011178.
samples <- filter(design, experiment_accession != "SR011038")
objects <- lapply(seq_len(nrow(samples)), function(i) {
  make_object(gex(read_counts(samples$sample_id[i])), samples[i, ])
})

# SR011038 was pooled. Recreate the core's cell filtering before our HTO/CD4 analysis.
# SoupX-adjusted counts are used for doublet calling; downstream RNA uses the original counts.
hto_calls <- list()
for (lib in c("SR011038_Tclib_Seq_Bulk", "SR011038_Tclib_Seq_Tempo")) {
  x <- read_counts(lib)
  pool <- CreateSeuratObject(x[["Gene Expression"]], project = lib)
  pool[["HTO"]] <- CreateAssayObject(x[["Antibody Capture"]])
  pool <- NormalizeData(pool, assay = "HTO", normalization.method = "CLR", verbose = FALSE)
  pool <- HTODemux(pool, assay = "HTO", positive.quantile = 0.99, verbose = FALSE)
  calls <- pool[[]] %>% tibble::rownames_to_column("barcode") %>%
    transmute(library = lib, barcode, hashtag = gsub("-", "_", HTO_maxID),
              HTO_classification.global) %>%
    left_join(filter(design, library == lib), by = c("library", "hashtag"))
  hto_calls[[lib]] <- calls
  pool$percent.mt <- PercentageFeatureSet(pool, pattern = "^mt-")
  lower <- if (min(pool$nFeature_RNA) >= 200) -Inf else quantile(pool$nFeature_RNA, 0.25)
  upper <- quantile(pool$nFeature_RNA, 0.75) + 1.5 * IQR(pool$nFeature_RNA)
  qc <- subset(pool, subset = nFeature_RNA >= lower & nFeature_RNA <= upper &
                 nCount_RNA >= 100 & percent.mt <= 10)
  soup_clusters <- SCTransform(qc, verbose = FALSE) %>%
    RunPCA(verbose = FALSE) %>% FindNeighbors(dims = 1:30, verbose = FALSE) %>%
    FindClusters(resolution = 0.3, verbose = FALSE)
  soup <- SoupX::SoupChannel(gex(read_counts(lib, raw = TRUE)), qc[["RNA"]]$counts)
  soup <- SoupX::setClusters(soup, Idents(soup_clusters))
  corrected <- tryCatch({
    soup <- SoupX::autoEstCont(soup, doPlot = FALSE)
    SoupX::adjustCounts(soup, roundToInt = TRUE)
  }, error = function(e) qc[["RNA"]]$counts)  # The core also retained counts when SoupX could not estimate contamination.
  doublets <- scDblFinder::scDblFinder(corrected, BPPARAM = BiocParallel::SerialParam())
  singlets <- colnames(doublets)[doublets$scDblFinder.class == "singlet"]
  calls <- filter(calls, barcode %in% singlets, HTO_classification.global == "Singlet")
  for (id in unique(calls$sample_id)) {
    info <- filter(design, sample_id == id)
    barcodes <- calls$barcode[calls$sample_id == id]
    objects[[length(objects) + 1]] <- make_object(x[["Gene Expression"]][, barcodes], info)
  }
}
write.csv(bind_rows(hto_calls), file.path(out_dir, "HTO.Calls.csv"), row.names = FALSE)

# The two locally rebuilt experiments used experiment-wide IQR/mitochondrial filtering.
obj <- merge(objects[[1]], y = objects[-1])
qc <- obj[[]] %>% tibble::rownames_to_column("cell") %>%
  group_by(experiment_accession) %>%
  mutate(keep = experiment_accession == "SR011038" |
           (nFeature_RNA >= max(1000, floor(quantile(nFeature_RNA, 0.25) - 1.5 * IQR(nFeature_RNA))) &
            nFeature_RNA <= ceiling(quantile(nFeature_RNA, 0.75) + 1.5 * IQR(nFeature_RNA)) &
            nCount_RNA >= max(1500, floor(quantile(nCount_RNA, 0.25) - 1.5 * IQR(nCount_RNA))) &
            nCount_RNA <= ceiling(quantile(nCount_RNA, 0.75) + 1.5 * IQR(nCount_RNA)) & percent.mt <= 10)) %>%
  ungroup()
obj <- subset(obj, cells = qc$cell[qc$keep])
obj <- JoinLayers(obj)
counts <- obj[["RNA"]]$counts
positive <- function(genes) Matrix::colSums(counts[intersect(genes, rownames(counts)), , drop = FALSE] > 0) > 0
t_cell <- positive(c("Cd3d", "Cd3e", "Trac"))
obj$lineage <- case_when(
  t_cell & positive("Cd4") ~ "CD4_T",
  t_cell & !positive(c("Cd8a", "Cd8b1")) ~ "CD4_T",
  t_cell ~ "Other_T",
  positive(c("Ms4a1", "Cd79a", "Cd79b")) ~ "B",
  positive(c("Lyz2", "S100a8", "S100a9", "Itgax", "H2-Aa", "H2-Ab1")) ~ "Myeloid",
  TRUE ~ "Other"
)
write.csv(obj[[]], file.path(out_dir, "QC.Lineage.csv"))
obj <- subset(obj, subset = lineage == "CD4_T")
rm(objects, counts, x, pool, soup, soup_clusters, corrected, doublets)

# 3. Joint CD4 integration, clustering, and cluster DEGs for marker review.
obj$experiment_accession <- factor(obj$experiment_accession,
                                   levels = c("SR009080", "SR011038", "SR011178"))
obj[["RNA"]] <- split(obj[["RNA"]], f = obj$experiment_accession)
obj <- NormalizeData(obj, verbose = FALSE) %>%
  FindVariableFeatures(nfeatures = 2500, verbose = FALSE) %>%
  ScaleData(verbose = FALSE) %>% RunPCA(npcs = 30, verbose = FALSE)
obj <- IntegrateLayers(obj, method = CCAIntegration, orig.reduction = "pca",
                       new.reduction = "integrated.cca", dims = 1:25, k.weight = 150,
                       verbose = FALSE)
obj <- RunUMAP(obj, reduction = "integrated.cca", dims = 1:25,
               n.neighbors = 25, min.dist = 0.18, verbose = FALSE) %>%
  FindNeighbors(reduction = "integrated.cca", dims = 1:25, verbose = FALSE) %>%
  FindClusters(resolution = 1.1, algorithm = 1, verbose = FALSE)
obj <- JoinLayers(obj)
obj$annotation_cluster <- as.character(Idents(obj))
markers <- FindAllMarkers(obj, only.pos = TRUE, min.pct = 0.1,
                          logfc.threshold = 0.1, test.use = "wilcox", verbose = FALSE)
write.csv(markers, file.path(out_dir, "Cluster.Markers.csv"), row.names = FALSE)
saveRDS(obj, file.path(out_dir, "CD4.Clusters.rds"))

# 4. Cluster labels, reviewed against the DEGs and curated marker dot plot.
# Review these IDs if the input cohort or package versions change.
cluster_labels <- c(
  "0" = "Naive", "1" = "IFNResponse", "2" = "Naive",
  "3" = "EarlyActivation", "4" = "EarlyActivation", "5" = "EarlyActivation",
  "6" = "Treg", "7" = "IFNResponse", "8" = "IFNResponse", "9" = "Inhibitory",
  "10" = "EarlyActivation", "11" = "Naive", "12" = "Treg", "13" = "Th17",
  "14" = "EarlyActivation", "15" = "Th1", "16" = "MemoryLike",
  "17" = "Cycling", "18" = "Other"  # Myeloid-marker-dominant residual cells.
)
obj$Cell.Types <- unname(cluster_labels[obj$annotation_cluster])
write.csv(data.frame(cluster = names(cluster_labels), Cell.Types = unname(cluster_labels)),
          file.path(out_dir, "Cluster.Labels.csv"), row.names = FALSE)

# Retain the reviewed labels; exclude MHCII-KO cells and regenerate the manuscript embedding.
obj <- subset(obj, subset = apc_genotype == "wt" & Cell.Types != "Other")
set.seed(42)
obj <- NormalizeData(obj, verbose = FALSE) %>%
  FindVariableFeatures(nfeatures = 2500, verbose = FALSE) %>%
  ScaleData(verbose = FALSE) %>% RunPCA(npcs = 30, verbose = FALSE)
obj[["RNA"]] <- split(obj[["RNA"]], f = obj$experiment_accession)
obj <- IntegrateLayers(obj, method = CCAIntegration, orig.reduction = "pca",
                       new.reduction = "integrated.cca", dims = 1:25, k.weight = 150,
                       verbose = FALSE)
obj <- RunUMAP(obj, reduction = "integrated.cca", dims = 1:25,
               n.neighbors = 25, min.dist = 0.18, verbose = FALSE) %>%
  FindNeighbors(reduction = "integrated.cca", dims = 1:25, verbose = FALSE) %>%
  FindClusters(resolution = 1.1, algorithm = 1, verbose = FALSE)
obj <- JoinLayers(obj)

# 5. Manuscript scRNA figures. TCR enrichment and flow-cytometry panels were analyzed separately.
cell_types <- c("Naive", "IFNResponse", "EarlyActivation", "Treg", "Inhibitory",
                "Th1", "Th17", "MemoryLike", "Cycling")
palette <- c(Naive = "#4575B4", IFNResponse = "#C51B7D", EarlyActivation = "#E68613",
             Treg = "#A6611A", Inhibitory = "#D73027", Th1 = "#1B9E77",
             Th17 = "#7B3294", MemoryLike = "#66A61E", Cycling = "#4D4D4D")
obj$Cell.Types <- factor(obj$Cell.Types, levels = cell_types)
Idents(obj) <- "Cell.Types"
saveRDS(obj, file.path(out_dir, "CD4.Annotated.rds"))
write.csv(obj[[]], file.path(out_dir, "Cell.Metadata.csv"))
# Marker genes for the final cell types (Supplementary DEG table); same settings as the cluster markers above.
markers_ct <- FindAllMarkers(obj, only.pos = TRUE, min.pct = 0.1,
                             logfc.threshold = 0.1, test.use = "wilcox", verbose = FALSE)
write.csv(markers_ct, file.path(out_dir, "Cell.Type.Markers.csv"), row.names = FALSE)
meta <- obj[[]] %>% tibble::rownames_to_column("cell") %>%
  mutate(mouse = as.character(mouse), UMAP_1 = Embeddings(obj, "umap")[, 1],
         UMAP_2 = Embeddings(obj, "umap")[, 2])
save_plot <- function(p, name, width, height) {
  ggsave(file.path(out_dir, name), p, width = width, height = height,
         limitsize = FALSE, useDingbats = FALSE)
}
umap_style <- theme_void(base_size = 11) +
  theme(legend.position = "none", strip.text = element_text(face = "bold", size = 11))
centers <- meta %>% group_by(Cell.Types) %>%
  summarise(UMAP_1 = median(UMAP_1), UMAP_2 = median(UMAP_2), .groups = "drop")
p <- ggplot(meta, aes(UMAP_1, UMAP_2, color = Cell.Types)) +
  geom_point(size = 0.18, alpha = 0.8) +
  geom_label_repel(data = centers, aes(label = Cell.Types), fill = "white",
                   color = "black", size = 3, label.size = 0,
                   max.overlaps = Inf, show.legend = FALSE) +
  scale_color_manual(values = palette) + coord_equal() + umap_style
save_plot(p, "Fig4b.UMAP.pdf", 7.5, 5.5)

marker_sets <- list(
  Cycling = c("Mki67", "Top2a", "Stmn1", "Pclaf", "Hmgb2", "Tubb5"),
  Inhibitory = c("Pdcd1", "Lag3", "Tigit", "Havcr2", "Ctla4", "Entpd1"),
  EarlyActivation = c("Cd69", "Nr4a1", "Nr4a2", "Egr1", "Fos", "Jun", "Junb", "Dusp1", "Il2", "Myc"),
  Naive = c("Ccr7", "Sell", "Lef1", "Tcf7", "Il7r", "Klf2", "S1pr1"),
  Th1 = c("Ifng", "Cxcr3", "Tbx21", "Ccl5", "Nkg7", "Gzmb", "Prf1"),
  Th17 = c("Rorc", "Il17a", "Il17f", "Ccr6", "Il23r", "Ahr", "Maf", "Batf"),
  Treg = c("Foxp3", "Il2ra", "Ctla4", "Ikzf2", "Tnfrsf18", "Tnfrsf4", "Lrrc32", "Gpr83"),
  IFNResponse = c("Bcl2", "Stat1", "Ifngr1", "Tgtp1", "Igtp", "Bach2", "Foxp1", "Satb1", "Cblb", "Ikzf1", "Ifit1", "Ifit3", "Isg15", "Gbp2"),
  MemoryLike = c("Msi2", "Etv6", "Cmip", "Prkch", "Tcf7", "Lef1", "Bach2", "Foxp1", "Il7r", "Bcl2")
)
features <- intersect(unique(unlist(marker_sets)), rownames(obj))
obj$Cell.Types <- factor(obj$Cell.Types, levels = rev(cell_types))
p <- DotPlot(obj, features = features, group.by = "Cell.Types",
             cols = c("#F1F1F1", "#8C1D40")) + theme_bw(base_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
        axis.text.y = element_text(size = 10), axis.title = element_blank()) +
  labs(color = "Average expression", size = "% expressed")
save_plot(p, "Fig4c.CuratedMarkers.pdf", max(10, 0.27 * length(features)), 4.05)

projection <- function(experiment, total_key, tempo_key, filename) {
  selected <- meta %>% filter(experiment_accession == experiment,
                              condition_key %in% c(total_key, tempo_key)) %>%
    mutate(sort = factor(if_else(condition_key == total_key, "Total CD4 T cells", "Nur77-Tempo blue"),
                         levels = c("Total CD4 T cells", "Nur77-Tempo blue")))
  p <- ggplot(selected, aes(UMAP_1, UMAP_2, color = Cell.Types)) +
    geom_point(size = 0.28, alpha = 0.85) + facet_wrap(~sort, nrow = 1) +
    scale_color_manual(values = palette) + umap_style +
    coord_equal(xlim = range(meta$UMAP_1), ylim = range(meta$UMAP_2))
  save_plot(p, filename, 9, 4)
}
projection("SR011178", "effero_wt_total", "effero_wt_tempo", "Fig4d.Effero.UMAP.pdf")
projection("SR011178", "bmdc_wt_total", "bmdc_wt_tempo", "ExtData4b.BMDC.UMAP.pdf")
projection("SR011038", "tclib_effero_wt_total", "tclib_effero_wt_tempo", "ExtData5b.Tclib.UMAP.pdf")
highlight <- meta %>% mutate(facet_type = factor(Cell.Types, levels = names(marker_sets)))
p <- ggplot() +
  geom_point(data = select(meta, UMAP_1, UMAP_2), aes(UMAP_1, UMAP_2), color = "grey87", size = 0.1) +
  geom_point(data = highlight, aes(UMAP_1, UMAP_2, color = Cell.Types), size = 0.2, alpha = 0.8) +
  facet_wrap(~facet_type, ncol = 4) + scale_color_manual(values = palette) + coord_equal() + umap_style
save_plot(p, "ExtData4a.UMAP.ByCellType.pdf", 12, 8)

# Frequencies use each sorted mouse sample as the denominator; mice are paired within experiment.
fractions <- crossing(sample_id = unique(meta$sample_id), Cell.Types = cell_types) %>%
  left_join(distinct(meta, sample_id, experiment_accession, condition_key, mouse), by = "sample_id") %>%
  left_join(count(meta, sample_id, Cell.Types, name = "n_cells"), by = c("sample_id", "Cell.Types")) %>%
  left_join(count(meta, sample_id, name = "n_sample"), by = "sample_id") %>%
  mutate(n_cells = coalesce(n_cells, 0L), percent = 100 * n_cells / n_sample,
         Cell.Types = factor(Cell.Types, levels = cell_types))
write.csv(fractions, file.path(out_dir, "CellType.Fractions.ByMouse.csv"), row.names = FALSE)
holm_sidak <- function(p) {
  adjusted <- rep(NA_real_, length(p))
  order <- order(p, na.last = NA)
  adjusted[order] <- pmin(1, cummax(-expm1(rev(seq_along(order)) * log1p(-p[order]))))
  adjusted
}
bar_panel <- function(experiment, total_key, tempo_key, panel, filename) {
  dat <- fractions %>% filter(experiment_accession == experiment,
                              condition_key %in% c(total_key, tempo_key)) %>%
    mutate(sort = factor(if_else(condition_key == total_key, "Total", "Tempo"), levels = c("Total", "Tempo")))
  stats <- bind_rows(lapply(cell_types, function(type) {
    paired <- dat %>% filter(Cell.Types == type) %>% select(mouse, condition_key, percent) %>%
      pivot_wider(names_from = condition_key, values_from = percent) %>% drop_na()
    p <- if (sd(paired[[tempo_key]] - paired[[total_key]]) > 0)
      t.test(paired[[tempo_key]], paired[[total_key]], paired = TRUE)$p.value else NA_real_
    data.frame(cell_type = type, n_pairs = nrow(paired), p_value = p)
  })) %>% mutate(p_holm_sidak = holm_sidak(p_value))
  write.csv(stats, file.path(out_dir, paste0(panel, ".PairedStats.csv")), row.names = FALSE)
  summary <- dat %>% group_by(Cell.Types, sort) %>%
    summarise(mean = mean(percent), sd = sd(percent), .groups = "drop")
  p <- ggplot(summary, aes(Cell.Types, mean, fill = sort)) +
    geom_col(position = position_dodge(0.75), width = 0.68, color = "grey30", linewidth = 0.2) +
    geom_errorbar(aes(ymin = pmax(0, mean - sd), ymax = mean + sd),
                   position = position_dodge(0.75), width = 0.18) +
    geom_point(data = dat, aes(Cell.Types, percent, fill = sort),
                position = position_jitterdodge(jitter.width = 0.08, dodge.width = 0.75),
                shape = 21, color = "black", size = 1.5, inherit.aes = FALSE) +
    scale_fill_manual(values = c(Total = "#353535", Tempo = "#4361A8")) +
    scale_y_continuous(limits = c(0, 100), expand = expansion(mult = c(0, 0.03))) +
    labs(x = NULL, y = "% of sorted population", fill = NULL) + theme_classic(base_size = 11) +
    theme(axis.text.x = element_text(angle = 50, hjust = 1), legend.position = "top")
  save_plot(p, filename, 7.5, 4.5)
}
bar_panel("SR011178", "effero_wt_total", "effero_wt_tempo", "Fig4e", "Fig4e.Effero.CellTypePercent.pdf")
bar_panel("SR011178", "bmdc_wt_total", "bmdc_wt_tempo", "ExtData4d", "ExtData4d.BMDC.CellTypePercent.pdf")
bar_panel("SR011038", "tclib_effero_wt_total", "tclib_effero_wt_tempo", "ExtData5c", "ExtData5c.Tclib.CellTypePercent.pdf")
stacked <- fractions %>% filter(experiment_accession == "SR011178") %>%
  mutate(condition = factor(condition_key,
    levels = c("bmdc_wt_total", "bmdc_wt_tempo", "effero_wt_total", "effero_wt_tempo"),
    labels = c("BM-APC: Total", "BM-APC: Tempo", "Effero: Total", "Effero: Tempo")))
p <- ggplot(stacked, aes(mouse, percent, fill = Cell.Types)) + geom_col(width = 0.88) +
  facet_grid(~condition, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = palette, breaks = rev(cell_types)) +
  scale_y_continuous(limits = c(0, 100), expand = c(0, 0)) +
  labs(x = "Mouse", y = "% of sorted population", fill = "Cell type") + theme_classic(base_size = 10) +
  theme(panel.spacing.x = grid::unit(0.4, "lines"), strip.text = element_text(face = "bold"))
save_plot(p, "ExtData4c.CellTypePercent.ByMouse.pdf", 9, 4)

# Package versions and R session information.
session <- sessionInfo()
print(session)
writeLines(capture.output(session), file.path(out_dir, "SessionInfo.txt"))

# R version 4.5.2 (2025-10-31)
# Platform: aarch64-apple-darwin20
# Running under: macOS Tahoe 26.2
# 
# Matrix products: default
# BLAS:   /System/Library/Frameworks/Accelerate.framework/Versions/A/Frameworks/vecLib.framework/Versions/A/libBLAS.dylib 
# LAPACK: /Library/Frameworks/R.framework/Versions/4.5-arm64/Resources/lib/libRlapack.dylib;  LAPACK version 3.12.1
# 
# locale:
#   [1] en_US.UTF-8/en_US.UTF-8/en_US.UTF-8/C/en_US.UTF-8/en_US.UTF-8
# 
# time zone: America/Chicago
# tzcode source: internal
# 
# attached base packages:
#   [1] stats     graphics  grDevices utils     datasets  methods   base     
# 
# other attached packages:
#   [1] ggrepel_0.9.6      ggplot2_4.0.2      tidyr_1.3.2        dplyr_1.2.0        Seurat_5.4.0       SeuratObject_5.3.0 sp_2.2-1          
# 
# loaded via a namespace (and not attached):
#   [1] deldir_2.0-4           pbapply_1.7-4          gridExtra_2.3          rlang_1.1.7            magrittr_2.0.4         RcppAnnoy_0.0.23      
# [7] otel_0.2.0             matrixStats_1.5.0      ggridges_0.5.7         compiler_4.5.2         spatstat.geom_3.7-0    png_0.1-8             
# [13] vctrs_0.7.1            reshape2_1.4.5         stringr_1.6.0          pkgconfig_2.0.3        fastmap_1.2.0          promises_1.5.0        
# [19] purrr_1.2.1            jsonlite_2.0.0         goftest_1.2-3          later_1.4.6            spatstat.utils_3.2-1   BiocParallel_1.44.0   
# [25] irlba_2.3.7            parallel_4.5.2         cluster_2.1.8.2        R6_2.6.1               ica_1.0-3              stringi_1.8.7         
# [31] RColorBrewer_1.1-3     spatstat.data_3.1-9    reticulate_1.45.0      parallelly_1.46.1      spatstat.univar_3.1-6  lmtest_0.9-40         
# [37] scattermore_1.2        Rcpp_1.1.1             tensor_1.5.1           future.apply_1.20.2    zoo_1.8-15             sctransform_0.4.3     
# [43] httpuv_1.6.16          Matrix_1.7-4           splines_4.5.2          igraph_2.2.2           tidyselect_1.2.1       rstudioapi_0.18.0     
# [49] abind_1.4-8            spatstat.random_3.4-4  codetools_0.2-20       miniUI_0.1.2           spatstat.explore_3.7-0 listenv_0.10.0        
# [55] lattice_0.22-9         tibble_3.3.1           plyr_1.8.9             withr_3.0.2            shiny_1.13.0           S7_0.2.1              
# [61] ROCR_1.0-12            Rtsne_0.17             future_1.70.0          fastDummies_1.7.5      survival_3.8-6         polyclip_1.10-7       
# [67] fitdistrplus_1.2-6     pillar_1.11.1          KernSmooth_2.23-26     plotly_4.12.0          generics_0.1.4         RcppHNSW_0.6.0        
# [73] scales_1.4.0           globals_0.19.1         xtable_1.8-4           glue_1.8.0             lazyeval_0.2.2         tools_4.5.2           
# [79] data.table_1.18.2.1    RSpectra_0.16-2        RANN_2.6.2             dotCall64_1.2          cowplot_1.2.0          grid_4.5.2            
# [85] nlme_3.1-168           patchwork_1.3.2        cli_3.6.5              spatstat.sparse_3.1-0  spam_2.11-3            viridisLite_0.4.3     
# [91] uwot_0.2.4             gtable_0.3.6           digest_0.6.39          progressr_0.18.0       htmlwidgets_1.6.4      farver_2.1.2          
# [97] htmltools_0.5.9        lifecycle_1.0.5        httr_1.4.8             mime_0.13              MASS_7.3-65   
