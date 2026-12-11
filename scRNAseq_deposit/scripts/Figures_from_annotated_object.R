# Figures, statistics and cell-type marker genes from the annotated object deposited in GEO (GSE357870).
# Usage: Rscript run_all_scRNA.R   (repository root; calls this script), or Rscript scripts/Figures_from_annotated_object.R [annotated_object.rds] [output_dir]
#   default object: geo_data/GSE357870_Lance_SelectedExperiments_CD4_Annotated.rds at the repository root (or the folder named by the
#   environment variable GEO_DIR); 28,539 CD4 T cells, Cell.Types holds the final labels. Default output: results/scRNA/ (SCRNA_OUT).
# Cells from the MHC-II-deficient condition are removed before the analysis. The plotting and statistics code is the figure
# section of Manuscript.scRNA.R (step 5), unchanged; the marker-gene call (FindAllMarkers) is the one used for the cluster markers.
# Packages: Seurat, dplyr, tidyr, ggplot2, ggrepel; the 'presto' package is optional and makes FindAllMarkers much faster.

library(Seurat)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggrepel)

args <- commandArgs(trailingOnly = TRUE)
root <- if (exists("ROOT")) ROOT else {   # repository root: set by run_all_scRNA.R, else two levels above this script
  f <- gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)), fixed = TRUE)
  normalizePath(if (length(f)) file.path(dirname(normalizePath(f[1])), "..", "..") else file.path(getwd(), ".."))
}
object_path <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("GEO_DIR", unset = file.path(root, "geo_data")), "GSE357870_Lance_SelectedExperiments_CD4_Annotated.rds")
out_dir <- if (length(args) >= 2) args[2] else Sys.getenv("SCRNA_OUT", unset = file.path(root, "results", "scRNA"))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
set.seed(42)

obj <- readRDS(object_path)
obj <- subset(obj, subset = apc_genotype == "wt")

# 5. Manuscript scRNA figures. TCR enrichment and flow-cytometry panels were analyzed separately.
cell_types <- c("Naive", "IFNResponse", "EarlyActivation", "Treg", "Inhibitory",
                "Th1", "Th17", "MemoryLike", "Cycling")
palette <- c(Naive = "#4575B4", IFNResponse = "#C51B7D", EarlyActivation = "#E68613",
             Treg = "#A6611A", Inhibitory = "#D73027", Th1 = "#1B9E77",
             Th17 = "#7B3294", MemoryLike = "#66A61E", Cycling = "#4D4D4D")
obj$Cell.Types <- factor(obj$Cell.Types, levels = cell_types)
Idents(obj) <- "Cell.Types"

# Marker genes for the nine cell types (supplementary table of cell-type DEGs)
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
