## functions.R
## Shared functions for the clonality analysis. Sourced by the analysis_*.R scripts.
## Fixed definitions (no options):
##   Clonotype: CDR3 amino acid + TRAV + TRAJ per chain.
##   Unit: one mouse sample = one mouse in one condition (bulk or tempo+). WT mice only.
##   Enrichment: one-tailed paired t-test across mice (H1: tempo+ % > bulk %) on % of sample cells.
##     Mice are the replicates. Testable = >= 5 tempo+ cells across mice.
##     BH-FDR across testable clonotypes within the analysis.

suppressPackageStartupMessages(library(tidyverse))

min_tempo_cells <- 5
n_top <- 20

## One row per clonotype per mouse sample, for cells that have the required chains.
## require_trb: TRUE keeps cells with a productive TRA and TRB (clonotype = TRA + TRB);
##              FALSE keeps cells with a productive TRA (clonotype = TRA).
read_clone_counts <- function(input_dir, cohort, require_trb) {
  barcodes <- read_csv(file.path(input_dir, "barcode_hashtags.csv"), show_col_types = FALSE)
  contigs <- map_dfr(c(bulk = "contigs_bulk.csv", tempo = "contigs_tempo.csv"),
                     \(f) read_csv(file.path(input_dir, f), show_col_types = FALSE), .id = "run_type")
  chains <- contigs |>
    dplyr::filter(productive %in% c(TRUE, "true", "True"), chain %in% c("TRA", "TRB")) |>
    transmute(run_type, barcode, chain, v_gene, j_gene, cdr3) |>
    distinct()
  keys <- chains |>
    group_by(run_type, barcode, chain) |>
    summarise(k = paste(sort(unique(paste(v_gene, j_gene, cdr3, sep = "|")), method = "radix"), collapse = ";"),
              .groups = "drop") |>
    pivot_wider(names_from = chain, values_from = k)
  for (ch in c("TRA", "TRB")) if (!ch %in% names(keys)) keys[[ch]] <- NA_character_
  cells <- inner_join(keys, barcodes, by = c("run_type", "barcode"))
  cells <- if (require_trb) {
    cells |> dplyr::filter(!is.na(TRA), !is.na(TRB)) |> mutate(clonotype = paste(TRA, TRB, sep = " + "))
  } else {
    cells |> dplyr::filter(!is.na(TRA)) |> mutate(clonotype = TRA)
  }
  cells |>
    dplyr::count(condition = run_type, mouse = hashtag_num, clonotype, name = "cells") |>
    mutate(cohort = cohort, sample = paste(cohort, condition, mouse, sep = "_"))
}

sample_totals <- function(clones) {
  clones |>
    group_by(cohort, condition, mouse, sample) |>
    summarise(sample_cells = sum(cells), sample_clonotypes = n(), .groups = "drop")
}

## Cells per clonotype (>= 2 cells), as % of each sample's clonotypes.
hist_table <- function(clones, totals) {
  max_k <- max(clones$cells)
  totals |>
    dplyr::select(condition, mouse, sample, sample_clonotypes) |>
    cross_join(tibble(cells_per_clonotype = 2:max_k)) |>
    left_join(clones |> dplyr::count(sample, cells_per_clonotype = cells, name = "n_clonotypes"),
              by = c("sample", "cells_per_clonotype")) |>
    mutate(n_clonotypes = replace_na(n_clonotypes, 0L),
           pct_of_clonotypes = 100 * n_clonotypes / sample_clonotypes)
}

## Number of mice carrying each clonotype, bulk (rows) x tempo+ (columns), counted per clonotype.
sharing_counts <- function(clones) {
  clones |>
    distinct(condition, mouse, clonotype) |>
    dplyr::count(condition, clonotype, name = "n_mice") |>
    pivot_wider(names_from = condition, values_from = n_mice, values_fill = 0) |>
    dplyr::count(bulk_mice = bulk, tempo_mice = tempo, name = "n_clonotypes")
}

sharing_matrix <- function(counts) {
  expand_grid(bulk_mice = 0:4, tempo_mice = 0:4) |>
    left_join(counts, by = c("bulk_mice", "tempo_mice")) |>
    mutate(n_clonotypes = if_else(bulk_mice == 0 & tempo_mice == 0, NA_integer_,
                                  replace_na(as.integer(n_clonotypes), 0L))) |>
    pivot_wider(names_from = tempo_mice, values_from = n_clonotypes, names_prefix = "tempo_mice_")
}

## Per clonotype: per-mouse % of sample cells, cell counts, mean log2 fold change, one-tailed
## paired t-test p-value, testability, and BH-FDR across testable clonotypes.
enrich_table <- function(clones, totals) {
  mice <- sort(unique(clones$mouse))
  full <- expand_grid(clonotype = unique(clones$clonotype), condition = c("bulk", "tempo"), mouse = mice) |>
    left_join(dplyr::select(clones, clonotype, condition, mouse, cells), by = c("clonotype", "condition", "mouse")) |>
    mutate(cells = replace_na(cells, 0L)) |>
    left_join(dplyr::select(totals, condition, mouse, sample_cells), by = c("condition", "mouse")) |>
    mutate(pct = 100 * cells / sample_cells)
  wide <- full |>
    dplyr::select(clonotype, condition, mouse, pct) |>
    pivot_wider(names_from = c(condition, mouse), values_from = pct, names_prefix = "pct_") |>
    left_join(full |> dplyr::select(clonotype, condition, mouse, cells) |>
                pivot_wider(names_from = c(condition, mouse), values_from = cells, names_prefix = "cells_"),
              by = "clonotype")

  ## Haldane-Anscombe corrected log2 fold change per mouse, averaged across mice
  sc <- setNames(totals$sample_cells, paste(totals$condition, totals$mouse, sep = "_"))
  lfc <- vapply(mice, function(m) {
    log2(((wide[[paste0("cells_tempo_", m)]] + 0.5) / (sc[[paste0("tempo_", m)]] + 1)) /
         ((wide[[paste0("cells_bulk_", m)]] + 0.5) / (sc[[paste0("bulk_", m)]] + 1)))
  }, numeric(nrow(wide)))
  wide$mean_log2fc <- rowMeans(matrix(lfc, nrow = nrow(wide)))

  wide$p_one_tailed <- vapply(seq_len(nrow(wide)), function(i) {
    tp <- as.numeric(unlist(wide[i, paste0("pct_tempo_", mice)]))
    bp <- as.numeric(unlist(wide[i, paste0("pct_bulk_", mice)]))
    if (all(tp == bp)) return(NA_real_)
    tryCatch(t.test(tp, bp, paired = TRUE, alternative = "greater")$p.value,
             error = function(e) NA_real_)
  }, numeric(1))

  wide$tempo_cells <- rowSums(wide[paste0("cells_tempo_", mice)])
  wide$bulk_cells <- rowSums(wide[paste0("cells_bulk_", mice)])
  wide$n_tempo_mice <- rowSums(wide[paste0("cells_tempo_", mice)] > 0)
  wide$n_bulk_mice <- rowSums(wide[paste0("cells_bulk_", mice)] > 0)
  wide$testable <- wide$tempo_cells >= min_tempo_cells & !is.na(wide$p_one_tailed)
  wide$FDR_one_tailed <- NA_real_
  wide$FDR_one_tailed[wide$testable] <- p.adjust(wide$p_one_tailed[wide$testable], method = "BH")
  wide$neglog10_FDR_one_tailed <- -log10(wide$FDR_one_tailed)

  wide |>
    # clonotype is the final tie-break (byte order, .locale = "C") so that the row order and clone_id do not depend on the machine's locale
    # mean_log2fc is rounded for sorting: values that are equal in exact arithmetic differ in the last bits between platforms
    arrange(is.na(FDR_one_tailed), signif(FDR_one_tailed, 10), dplyr::desc(signif(mean_log2fc, 8)), clonotype, .locale = "C") |>
    mutate(clone_id = sprintf("C%03d", row_number())) |>
    dplyr::select(clone_id, clonotype, testable, tempo_cells, bulk_cells, n_tempo_mice, n_bulk_mice,
           mean_log2fc, p_one_tailed, FDR_one_tailed, neglog10_FDR_one_tailed, starts_with("pct_"))
}

## Cell-weighted sharing grid. Each tile (bulk mice b, tempo+ mice t) holds the cells of clonotypes
## with that pattern, expressed as a fraction of:
##   pooled: all cells in the analysis (bulk + tempo+)
##   bulk:   all bulk cells
##   tempo:  all tempo+ cells
## Each of the three columns sums to 1 over the tiles.
weighted_sharing <- function(clones) {
  per_clone <- clones |>
    group_by(clonotype) |>
    summarise(bulk_mice = n_distinct(mouse[condition == "bulk"]),
              tempo_mice = n_distinct(mouse[condition == "tempo"]),
              bulk_cells = sum(cells[condition == "bulk"]),
              tempo_cells = sum(cells[condition == "tempo"]), .groups = "drop")
  total_bulk <- sum(clones$cells[clones$condition == "bulk"])
  total_tempo <- sum(clones$cells[clones$condition == "tempo"])
  per_clone |>
    group_by(bulk_mice, tempo_mice) |>
    summarise(bulk_cells = sum(bulk_cells), tempo_cells = sum(tempo_cells), .groups = "drop") |>
    right_join(expand_grid(bulk_mice = 0:4, tempo_mice = 0:4) |> dplyr::filter(!(bulk_mice == 0 & tempo_mice == 0)),
               by = c("bulk_mice", "tempo_mice")) |>
    mutate(across(c(bulk_cells, tempo_cells), \(x) replace_na(x, 0))) |>
    transmute(bulk_mice, tempo_mice, bulk_cells, tempo_cells,
              pooled = (bulk_cells + tempo_cells) / (total_bulk + total_tempo),
              bulk = bulk_cells / total_bulk,
              tempo = tempo_cells / total_tempo)
}

write_weighted_figure <- function(label, out_dir, weighted) {
  long <- weighted |>
    pivot_longer(c(pooled, bulk, tempo), names_to = "weighting", values_to = "share") |>
    mutate(weighting = factor(weighting, levels = c("pooled", "bulk", "tempo"),
                              labels = c("Pooled (bulk + tempo+)", "Bulk only", "Tempo+ only")),
           label_txt = if_else(share > 0, sprintf("%.1f%%", 100 * share), ""))
  ggsave(file.path(out_dir, "figures", "heatmap_sharing_weighted.pdf"), device = cairo_pdf, width = 11, height = 5,
         plot = ggplot(long, aes(factor(bulk_mice), factor(tempo_mice), fill = share)) +
           geom_tile(color = "white") +
           geom_text(aes(label = label_txt), size = 3) +
           facet_wrap(~ weighting) +
           scale_fill_gradient(low = "white", high = "firebrick", labels = scales::percent, name = "Share") +
           coord_equal() +
           labs(title = paste0("Public sharing, cell-weighted: ", label),
                subtitle = "Each tile = share of cells in clonotypes carried by that many bulk (x) and tempo+ (y) mice; each panel sums to 100%",
                x = "Bulk mice carrying clonotype (of 4)", y = "Tempo+ mice carrying clonotype (of 4)"))
  weighted |>
    mutate(across(c(pooled, bulk, tempo), \(x) round(100 * x, 2))) |>
    write_csv(file.path(out_dir, "tables", "table2b_sharing_weighted_percent.csv"))
}

write_figures <- function(label, out_dir, hist_long, sharing, enr, top) {
  fig_dir <- file.path(out_dir, "figures")

  ggsave(file.path(fig_dir, "hist_cells_per_clonotype_ge2.pdf"), device = cairo_pdf, width = 8, height = 5,
         plot = ggplot(hist_long, aes(factor(cells_per_clonotype), pct_of_clonotypes)) +
           stat_summary(fun = mean, geom = "col") +
           geom_point(size = 1, alpha = 0.7) +
           facet_wrap(~ condition) +
           labs(title = paste0("Cells per clonotype (>= 2 cells): ", label),
                subtitle = "Bars = mean across mice; points = individual mice; % of sample clonotypes",
                x = "Cells per clonotype", y = "% of sample clonotypes"))

  heat <- sharing_matrix(sharing) |>
    pivot_longer(-bulk_mice, names_to = "tempo", values_to = "n") |>
    dplyr::filter(!is.na(n)) |>
    mutate(tempo_mice = as.integer(str_remove(tempo, "tempo_mice_")),
           one_condition_only = (bulk_mice == 0 & tempo_mice == 1) | (bulk_mice == 1 & tempo_mice == 0),
           fill_value = if_else(one_condition_only, NA_real_, as.numeric(n)),
           label_txt = if_else(n > 0, as.character(n), ""))
  ggsave(file.path(fig_dir, "heatmap_sharing.pdf"), device = cairo_pdf, width = 6.5, height = 5.5,
         plot = ggplot(heat, aes(factor(bulk_mice), factor(tempo_mice), fill = fill_value)) +
           geom_tile(color = "white") +
           geom_text(aes(label = label_txt), size = 3.5) +
           scale_fill_gradient(low = "white", high = "firebrick", trans = "sqrt", na.value = "grey85",
                               name = "Clonotypes") +
           coord_equal() +
           labs(title = paste0("Public sharing: ", label),
                subtitle = "Grey = one condition only (0/1 or 1/0), outside colour scale",
                x = "Bulk mice carrying clonotype (of 4)", y = "Tempo+ mice carrying clonotype (of 4)"))

  testable <- dplyr::filter(enr, testable)
  ggsave(file.path(fig_dir, "scatter_enrichment.pdf"), device = cairo_pdf, width = 6.5, height = 5,
         plot = ggplot(testable, aes(mean_log2fc, neglog10_FDR_one_tailed)) +
           geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey40") +
           geom_point(aes(color = FDR_one_tailed < 0.05), size = 2) +
           scale_color_manual(values = c(`FALSE` = "grey50", `TRUE` = "firebrick"), name = "FDR < 0.05") +
           labs(title = paste0("Clonotype enrichment: ", label),
                subtitle = paste0(nrow(testable), " testable clonotypes; one-tailed paired t-test across mice"),
                x = "Mean log2 fold change (tempo+ / bulk)", y = "-log10(FDR), one-tailed"))

  if (nrow(top) > 0) {
    top_long <- top |>
      mutate(clone_id = factor(clone_id, levels = clone_id)) |>
      pivot_longer(starts_with("pct_"), names_to = "name", values_to = "pct") |>
      separate(name, c("x", "condition", "mouse"), sep = "_") |>
      mutate(condition = factor(condition, levels = c("bulk", "tempo")))
    ggsave(file.path(fig_dir, "bar_top20_enriched.pdf"), device = cairo_pdf, width = 9, height = 5,
           plot = ggplot(top_long, aes(clone_id, pct, fill = condition)) +
             stat_summary(fun = mean, geom = "col", position = position_dodge(width = 0.9)) +
             geom_point(aes(group = condition), position = position_dodge(width = 0.9), size = 1.2) +
             labs(title = paste0("Top ", nrow(top), " enriched clonotypes: ", label),
                  subtitle = "Bars = mean across mice; points = individual mice; ranked by FDR, then mean log2FC",
                  x = "Clonotype (sequences in table4)", y = "% of sample cells", fill = NULL))
  }
}

## Runs one analysis and writes tables/ and figures/ under out_dir.
run_analysis <- function(input_dir, cohort, require_trb, out_dir) {
  label <- paste0(cohort, ", CDR3 aa",
                  if (require_trb) ", TRA+TRB" else ", TRA only")
  tdir <- file.path(out_dir, "tables")
  dir.create(tdir, recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(out_dir, "figures"), recursive = TRUE, showWarnings = FALSE)

  clones <- read_clone_counts(input_dir, cohort, require_trb)
  totals <- sample_totals(clones)
  hist_long <- hist_table(clones, totals)
  sharing <- sharing_counts(clones)
  enr <- enrich_table(clones, totals)
  top <- enr |>
    dplyr::filter(testable) |>
    slice_head(n = n_top) |>
    dplyr::select(clone_id, clonotype, mean_log2fc, FDR_one_tailed, tempo_cells, bulk_cells, starts_with("pct_"))

  write_csv(totals, file.path(tdir, "table0_sample_totals.csv"))
  hist_long |> dplyr::select(cells_per_clonotype, sample, pct_of_clonotypes) |>
    pivot_wider(names_from = sample, values_from = pct_of_clonotypes) |>
    write_csv(file.path(tdir, "table1_hist_cells_per_clonotype_ge2_percent.csv"))
  hist_long |> dplyr::select(cells_per_clonotype, sample, n_clonotypes) |>
    pivot_wider(names_from = sample, values_from = n_clonotypes) |>
    write_csv(file.path(tdir, "table1_hist_cells_per_clonotype_ge2_counts.csv"))
  write_csv(sharing_matrix(sharing), file.path(tdir, "table2_sharing_matrix.csv"))
  write_csv(enr, file.path(tdir, "table3_enrichment_all_clonotypes.csv"))
  write_csv(top, file.path(tdir, paste0("table4_top", n_top, "_enriched.csv")))

  write_figures(label, out_dir, hist_long, sharing, enr, top)
  write_weighted_figure(label, out_dir, weighted_sharing(clones))

  tibble(analysis = label, clonotypes = nrow(enr), testable = sum(enr$testable),
         raw_p_lt_0.05 = sum(enr$p_one_tailed < 0.05, na.rm = TRUE),
         fdr_lt_0.05 = sum(enr$FDR_one_tailed < 0.05, na.rm = TRUE))
}
