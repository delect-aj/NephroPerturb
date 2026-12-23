#!/public/home/dongb/miniforge3/envs/nephro_cadd/bin/python
"""Build and execute drug_activity_main_figure.ipynb using R 4.6.1 (ir461)."""
from __future__ import annotations

import base64
import json
import subprocess
from pathlib import Path

OUT_DIR = Path("/public/home/dongb/agent/renalkb/results/drug_activity")
R_BIN = "/public/home/dongb/miniforge3/envs/r_4.6.1/bin/Rscript"

CELLS: list[tuple[str, str, str | None]] = []

# Cell 0: Markdown header
CELLS.append((
    "markdown",
    """# Drug Activity & Closed-Loop Medicinal Chemistry Evaluation (`RTPS` Downstream)
- **Kernel**: `ir461` (R 4.6.1)
- **Position in Manuscript**: Follows `CG-MetaFormer` as the culminating small-molecule drug activity, 3D target-pocket engagement, systemic ADMET, and scaffold-hopping validation of `RTPS`-prioritized renal candidates.
- **Structure (Non-nested single plot per lettered panel)**:
  - `Fig_DrugActivity_Main1` (`Panels A–F`, `Figure 5`): Stereoisomer cellular bioactivity divergence vs kidney therapeutic score difference (`|Delta RTPS|`), bidirectional LoF/GoF alignment scatter, Route A co-crystal redocking gate, pooled active-vs-decoy ROC enrichment, `RTPS`–`LE` orthogonality, and `gnomAD LOEUF` genetic constraint safety ceiling.
  - `Fig_DrugActivity_Main2` (`Panels A–F`, `Figure 6`): Stepwise retention funnel across 4 renal targets, 2D `LE` × safety risk space, multi-parameter property heatmap, conserved pocket residue contacts, head-to-head improvement bars vs clinical references, and unified 2D chemical structure comparison card.
  - `Fig_DrugActivity_Supp_S1` (`Panels A–F`, `Supplementary Figure 7`): Stereochemical mechanism-edge curation taxonomy, stereoisomer divergence ECDFs, LoF−GoF alignment distributions, AlphaFold pocket quality gate, per-target active-vs-decoy docking boxplots, and coarse-vs-refined Vina convergence.
  - `Fig_DrugActivity_Supp_S2` (`Panels A–F`, `Supplementary Figure 8`): 41-endpoint ADMET-AI atlas, safety audit of 18 upstream `RTPS`/`CG-MetaFormer` hits, chemical property density overlap, minimum heavy-atom contact distance clash check, cross-cohort `RTPS`–`LE` correlations, and screening tier summary.""",
    None,
))

# Cell 1: Libraries & SCI Theme
CELLS.append((
    "code",
    r'''suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(forcats)
  library(stringr)
  library(ggrepel)
  library(ggridges)
  library(patchwork)
  library(scales)
  library(png)
  library(grid)
})

options(repr.plot.width = 10, repr.plot.height = 6.2, repr.plot.res = 180)

theme_activity_sci <- function(base_size = 12.2) {
  theme_classic(base_size = base_size) +
    theme(
      axis.title = element_text(face = "bold", size = base_size, color = "#1e293b"),
      axis.text = element_text(size = base_size - 1.2, color = "#1e293b"),
      axis.line = element_line(linewidth = 0.5, color = "#1e293b"),
      axis.ticks = element_line(linewidth = 0.45, color = "#1e293b"),
      strip.background = element_rect(fill = "#f1f5f9", color = NA),
      strip.text = element_text(face = "bold", size = base_size - 0.8, color = "#0f172a"),
      legend.title = element_text(face = "bold", size = base_size - 0.9, color = "#1e293b"),
      legend.text = element_text(size = base_size - 1.3, color = "#334155"),
      legend.key.size = unit(0.38, "cm"),
      legend.background = element_blank(),
      plot.margin = margin(8, 12, 8, 8)
    )
}''',
    None,
))

# ======================== MAIN 1 PANELS A–F ========================
CELLS.append((
    "markdown",
    "## Main1 Panel A — Stereoisomer Bioactivity Divergence vs Kidney Therapeutic Score Difference (|Delta RTPS|)",
    None,
))
CELLS.append((
    "code",
    r'''plot_m1_panel_a <- function(stereo_csv) {
  st_df <- read_csv(stereo_csv, show_col_types = FALSE)

  call_pairs <- c(
    "L-erythro-MAPP vs MAPP-D-erythro",
    "testosterone vs epitestosterone",
    "tyrphostin-AG-527 vs tyrphostin-B44",
    "levamisole vs tetramisole",
    "quinidine vs quinine"
  )
  call_df <- st_df |>
    filter(pair_label %in% call_pairs) |>
    arrange(desc(tx_cosine_dist)) |>
    distinct(pair_label, .keep_all = TRUE) |>
    mutate(short_lbl = recode(
      pair_label,
      "L-erythro-MAPP vs MAPP-D-erythro"    = "L- vs D-erythro-MAPP",
      "testosterone vs epitestosterone"     = "Testosterone / Epitestosterone",
      "tyrphostin-AG-527 vs tyrphostin-B44" = "Tyrphostin AG-527 / B44",
      "levamisole vs tetramisole"           = "Levamisole / Tetramisole",
      "quinidine vs quinine"                = "Quinidine / Quinine"
    ))

  med_cos  <- median(st_df$tx_cosine_dist)
  med_rtps <- median(st_df$abs_delta_rtps)

  ggplot(st_df, aes(x = abs_delta_rtps, y = tx_cosine_dist)) +
    annotate("rect", xmin = med_rtps, xmax = 185, ymin = med_cos, ymax = 1.85, fill = "#ecfdf5", alpha = 0.45) +
    geom_point(color = "#94a3b8", size = 1.05, alpha = 0.36) +
    geom_density_2d(color = "#0d9488", linewidth = 0.48, alpha = 0.78) +
    geom_hline(yintercept = med_cos, linetype = "dashed", color = "#1d4ed8", linewidth = 0.5) +
    geom_vline(xintercept = med_rtps, linetype = "dashed", color = "#0f766e", linewidth = 0.5) +
    geom_point(
      data = call_df,
      aes(x = abs_delta_rtps, y = tx_cosine_dist),
      shape = 21, size = 3.2, fill = "#e11d48", color = "white", stroke = 0.55
    ) +
    geom_label_repel(
      data = call_df,
      aes(x = abs_delta_rtps, y = tx_cosine_dist, label = short_lbl),
      size = 2.75, fontface = "bold", color = "#9f1239",
      fill = alpha("white", 0.92),
      nudge_y = ifelse(grepl("Testosterone|MAPP", call_df$short_lbl), 0.14, 0.08),
      force = 4, box.padding = 0.28, point.padding = 0.2, min.segment.length = 0, seed = 11, max.overlaps = Inf
    ) +
    scale_x_continuous(limits = c(0, 182), breaks = seq(0, 160, 40), expand = c(0.01, 0)) +
    scale_y_continuous(limits = c(0, 1.82), breaks = seq(0, 1.6, 0.4), expand = c(0.01, 0)) +
    annotate(
      "label", x = 178, y = 0.04, hjust = 1, vjust = 0,
      label = sprintf("N = %s stereoisomer pairs\nMed 1-cos = %.2f\nMed |Delta RTPS| = %.1f",
                      format(nrow(st_df), big.mark = ","), med_cos, med_rtps),
      size = 2.9, fontface = "bold", color = "#0f172a",
      fill = alpha("white", 0.92), lineheight = 1.05
    ) +
    labs(
      x = "Kidney therapeutic score difference (|Delta RTPS|)",
      y = "Cellular bioactivity divergence (1 - cos)"
    ) +
    theme_activity_sci(12.0)
}

options(repr.plot.width = 6.2, repr.plot.height = 5.6, repr.plot.res = 180)
plot_m1_panel_a("data/main1_panel_a_stereo_divergence.csv")''',
    "m1_panel_a",
))

CELLS.append((
    "markdown",
    "## Main1 Panel B — Bidirectional LoF vs GoF Cosine Alignment Across 346 Human Targets",
    None,
))
CELLS.append((
    "code",
    r'''plot_m1_panel_b <- function(pairs_csv, stats_csv) {
  df <- read_csv(pairs_csv, show_col_types = FALSE)
  st <- read_csv(stats_csv, show_col_types = FALSE)

  call_specs <- tribble(
    ~hgnc_symbol, ~compound_name, ~lbl,
    "TGFBR1", "LY-2157299",  "Galunisertib (TGFBR1)",
    "MTOR",   "AZD-8055",    "AZD-8055 (MTOR)",
    "HMGCR",  "rosuvastatin","Rosuvastatin (HMGCR)",
    "HDAC1",  "romidepsin",  "Romidepsin (HDAC1)",
    "JAK2",   "LY-2784544",  "Gandotinib (JAK2)",
    "PPARA",  "gemfibrozil", "Gemfibrozil (PPARA)",
    "PPARA",  "fenofibrate", "Fenofibrate (PPARA)"
  )
  calls <- df |>
    inner_join(call_specs, by = c("hgnc_symbol", "compound_name")) |>
    distinct(lbl, .keep_all = TRUE)

  ggplot(df, aes(x = cos_gof, y = cos_lof)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "#64748b", linewidth = 0.48) +
    geom_hline(yintercept = 0, color = "#e2e8f0", linewidth = 0.35) +
    geom_vline(xintercept = 0, color = "#e2e8f0", linewidth = 0.35) +
    geom_point(aes(color = direction_class), alpha = 0.30, size = 1.2) +
    geom_point(
      data = calls,
      aes(x = cos_gof, y = cos_lof, fill = direction_class),
      shape = 21, size = 3.1, color = "#0f172a", stroke = 0.55, show.legend = FALSE
    ) +
    geom_label_repel(
      data = calls,
      aes(x = cos_gof, y = cos_lof, label = lbl, color = direction_class),
      size = 2.75, fontface = "bold", fill = alpha("white", 0.92),
      box.padding = 0.25, point.padding = 0.2, min.segment.length = 0, seed = 21, max.overlaps = Inf, show.legend = FALSE
    ) +
    annotate(
      "label", x = 0.70, y = 0.70, hjust = 1, vjust = 1,
      label = sprintf("Inhibition - Activation (LoF - GoF)\np = %.2e | AUROC = %.3f\n%d targets (1,172 inh. / 195 act.)",
                      st$mw_p_value[1], st$auroc_direction[1], st$n_targets_bidirectional[1]),
      size = 2.75, fontface = "bold", color = "#0f172a",
      fill = alpha("white", 0.92), lineheight = 1.05
    ) +
    scale_color_manual(
      values = c("inhibitor" = "#1d4ed8", "activator" = "#0d9488"),
      labels = c("inhibitor" = "Inhibitor", "activator" = "Activator"),
      name = "Curated pharmacology"
    ) +
    scale_fill_manual(values = c("inhibitor" = "#1d4ed8", "activator" = "#0d9488"), guide = "none") +
    scale_x_continuous(breaks = seq(-0.4, 0.6, 0.2)) +
    scale_y_continuous(breaks = seq(-0.4, 0.6, 0.2)) +
    coord_cartesian(xlim = c(-0.55, 0.72), ylim = c(-0.55, 0.72)) +
    labs(x = "Similarity to target activation (GoF cosine)", y = "Similarity to target inhibition (LoF cosine)") +
    theme_activity_sci(12.0) +
    theme(
      legend.position = "inside",
      legend.position.inside = c(0.98, 0.03),
      legend.justification = c(1, 0),
      legend.background = element_rect(fill = alpha("white", 0.92), color = "#e2e8f0", linewidth = 0.25),
      legend.margin = margin(2, 4, 2, 4)
    )
}

options(repr.plot.width = 6.2, repr.plot.height = 5.6, repr.plot.res = 180)
plot_m1_panel_b("data/main1_panel_b_lof_gof_pairs.csv", "data/main1_panel_b_stats.csv")''',
    "m1_panel_b",
))

CELLS.append((
    "markdown",
    "## Main1 Panel C — Route A Co-Crystal Redocking Structure Quality Gate",
    None,
))
CELLS.append((
    "code",
    r'''plot_m1_panel_c <- function(redock_csv) {
  rd <- read_csv(redock_csv, show_col_types = FALSE) |>
    mutate(
      rmsd_plot = ifelse(is.na(rmsd_angstrom), 10.2, rmsd_angstrom),
      gate_lbl = recode(
        gate_status,
        "passed"                 = "Passed (RMSD <= 2.5 A)",
        "blocked_rmsd"           = "Blocked (RMSD > 2.5 A)",
        "blocked_metal_cofactor" = "Blocked (Metal / Zn2+)"
      ),
      gate_lbl = factor(gate_lbl, levels = c("Passed (RMSD <= 2.5 A)", "Blocked (RMSD > 2.5 A)", "Blocked (Metal / Zn2+)")),
      label = fct_reorder(label, rmsd_plot)
    )

  gate_pal <- c(
    "Passed (RMSD <= 2.5 A)" = "#0d9488",
    "Blocked (RMSD > 2.5 A)" = "#e11d48",
    "Blocked (Metal / Zn2+)" = "#d97706"
  )

  ggplot(rd, aes(x = rmsd_plot, y = label, color = gate_lbl)) +
    geom_vline(xintercept = 2.5, linetype = "dashed", color = "#be123c", linewidth = 0.55) +
    geom_segment(aes(x = 0, xend = rmsd_plot, y = label, yend = label), linewidth = 0.85, alpha = 0.82) +
    geom_point(size = 3.0) +
    geom_text(
      aes(label = ifelse(is.na(rmsd_angstrom), "Zn2+ gate", sprintf("%.2f A", rmsd_angstrom))),
      hjust = -0.18, size = 3.1, fontface = "bold", show.legend = FALSE
    ) +
    scale_color_manual(values = gate_pal, name = "Route A Co-Crystal Gate") +
    scale_x_continuous(limits = c(0, 17.5), breaks = c(0, 2.5, 5, 7.5, 10), expand = c(0.01, 0)) +
    labs(x = "Heavy-atom redocking RMSD (A)", y = NULL) +
    theme_activity_sci(11.8) +
    theme(
      axis.text.y = element_text(size = 9.8, face = "bold"),
      legend.position = "inside",
      legend.position.inside = c(0.98, 0.04),
      legend.justification = c(1, 0),
      legend.background = element_rect(fill = alpha("white", 0.92), color = "#e2e8f0", linewidth = 0.25),
      legend.margin = margin(3, 5, 3, 5),
      legend.text = element_text(size = 9.0)
    )
}

options(repr.plot.width = 6.4, repr.plot.height = 5.6, repr.plot.res = 180)
plot_m1_panel_c("data/main1_panel_c_redock_benchmark.csv")''',
    "m1_panel_c",
))

CELLS.append((
    "markdown",
    "## Main1 Panel D — Pooled Active vs Matched-Decoy Enrichment ROC Across 7 Renal Targets",
    None,
))
CELLS.append((
    "code",
    r'''plot_m1_panel_d <- function(dock_csv, roc_csv) {
  df <- read_csv(dock_csv, show_col_types = FALSE)
  roc_df <- read_csv(roc_csv, show_col_types = FALSE)

  auc_tbl <- roc_df |>
    distinct(metric, auroc, ef10, mw_p) |>
    mutate(lbl = sprintf("%s (AUC %.3f, EF10 %.2fx)", metric, auroc, ef10))
  roc_df <- roc_df |>
    left_join(auc_tbl |> select(metric, lbl), by = "metric")

  pal_roc <- setNames(c("#1d4ed8", "#0d9488"), auc_tbl$lbl)

  ggplot(roc_df, aes(x = fpr, y = tpr, color = lbl)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dotted", color = "#94a3b8", linewidth = 0.55) +
    geom_path(linewidth = 1.15, alpha = 0.92) +
    scale_color_manual(values = pal_roc, name = sprintf("Pooled N = %d (7 targets)", nrow(df))) +
    scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25), expand = c(0.01, 0.01)) +
    scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25), expand = c(0.01, 0.01)) +
    annotate(
      "label", x = 0.97, y = 0.28, hjust = 1, vjust = 0,
      label = sprintf("-Vina p = %.1e\nLE p = %.4f", auc_tbl$mw_p[auc_tbl$metric == "Raw -Vina Affinity"], auc_tbl$mw_p[auc_tbl$metric == "Ligand Efficiency (LE)"]),
      size = 3.0, fontface = "bold", color = "#0f172a",
      fill = alpha("white", 0.92)
    ) +
    labs(x = "False positive rate", y = "True positive rate") +
    theme_activity_sci(12.0) +
    theme(
      legend.position = "inside",
      legend.position.inside = c(0.98, 0.03),
      legend.justification = c(1, 0),
      legend.background = element_rect(fill = alpha("white", 0.92), color = "#e2e8f0", linewidth = 0.25),
      legend.margin = margin(3, 5, 3, 5),
      legend.text = element_text(size = 8.8)
    )
}

options(repr.plot.width = 6.0, repr.plot.height = 5.4, repr.plot.res = 180)
plot_m1_panel_d("data/main1_panel_d_active_decoy_docking.csv", "data/main1_panel_d_enrichment_roc.csv")''',
    "m1_panel_d",
))

CELLS.append((
    "markdown",
    "## Main1 Panel E — Independence Between Upstream Cohort RTPS and 3D Ligand Efficiency",
    None,
))
CELLS.append((
    "code",
    r'''plot_m1_panel_e <- function(rtps_le_csv) {
  rl <- read_csv(rtps_le_csv, show_col_types = FALSE)
  ct <- cor.test(rl$rtps, rl$ligand_efficiency, method = "spearman", exact = FALSE)

  t_pal <- c("TGFBR1" = "#1d4ed8", "NR3C2" = "#0d9488", "PPARA" = "#d97706", "JAK2" = "#7c3aed")

  ggplot(rl, aes(x = rtps, y = ligand_efficiency, color = target)) +
    geom_hline(yintercept = 0.30, linetype = "dashed", color = "#475569", linewidth = 0.45) +
    geom_vline(xintercept = 20, linetype = "dashed", color = "#475569", linewidth = 0.45) +
    geom_point(alpha = 0.68, size = 1.8) +
    geom_smooth(aes(group = 1), method = "lm", se = TRUE, color = "#0f172a", fill = "#cbd5e1", linewidth = 0.75, alpha = 0.25) +
    annotate(
      "label", x = min(rl$rtps) + 3, y = 0.67, hjust = 0, vjust = 1,
      label = sprintf("N = %d bridged pairs\nSpearman rho = %.3f (p = %.2f)\nOrthogonal 3D binding filter",
                      nrow(rl), ct$estimate, ct$p.value),
      size = 2.9, fontface = "bold", color = "#0f172a",
      fill = alpha("white", 0.92), lineheight = 1.05
    ) +
    scale_color_manual(values = t_pal, name = "Target") +
    scale_y_continuous(breaks = seq(0.1, 0.6, 0.1)) + coord_cartesian(ylim = c(0.10, 0.68)) +
    labs(x = "Upstream cohort RTPS", y = "3D Ligand Efficiency (LE)") +
    theme_activity_sci(12.0) +
    theme(legend.position = "top", legend.margin = margin(0, 0, -4, 0))
}

options(repr.plot.width = 6.0, repr.plot.height = 5.4, repr.plot.res = 180)
plot_m1_panel_e("data/main1_panel_e_rtps_vs_le.csv")''',
    "m1_panel_e",
))

CELLS.append((
    "markdown",
    "## Main1 Panel F — Human Genetic Loss-of-Function Constraint (gnomAD LOEUF) Across 17,837 Genes",
    None,
))
CELLS.append((
    "code",
    r'''plot_m1_panel_f <- function(loeuf_csv) {
  lf <- read_csv(loeuf_csv, show_col_types = FALSE) |>
    mutate(
      tier_short = factor(
        tier_short,
        levels = c("Unranked / Baseline", "Tier 3 (Moderate)", "Tier 2 (High Conf.)", "Tier 1 (Causal)")
      )
    )

  calls <- lf |>
    filter(is_callout) |>
    mutate(tier_short = factor(tier_short, levels = levels(lf$tier_short)))

  tier_pal <- c(
    "Unranked / Baseline" = "#cbd5e1",
    "Tier 3 (Moderate)"   = "#93c5fd",
    "Tier 2 (High Conf.)" = "#0d9488",
    "Tier 1 (Causal)"     = "#1d4ed8"
  )

  ggplot(lf, aes(x = tier_short, y = gnomad_loeuf, fill = tier_short)) +
    annotate("rect", xmin = 0.4, xmax = 4.6, ymin = 0, ymax = 0.35, fill = "#fff1f2", alpha = 0.55) +
    geom_hline(yintercept = 0.35, linetype = "dashed", color = "#be123c", linewidth = 0.55) +
    geom_violin(alpha = 0.42, linewidth = 0.35, trim = TRUE, scale = "width", width = 0.72) +
    geom_boxplot(width = 0.22, fill = "white", outlier.shape = NA, linewidth = 0.45) +
    geom_point(
      data = calls,
      aes(x = tier_short, y = gnomad_loeuf),
      shape = 21, size = 2.7, fill = ifelse(calls$gnomad_loeuf < 0.35, "#e11d48", "#0d9488"),
      color = "#0f172a", stroke = 0.5
    ) +
    geom_label_repel(
      data = calls,
      aes(x = tier_short, y = gnomad_loeuf, label = hgnc_symbol),
      color = ifelse(calls$gnomad_loeuf < 0.35, "#be123c", "#0f766e"),
      size = 2.75, fontface = "bold", fill = alpha("white", 0.90), label.size = 0.18,
      box.padding = 0.24, point.padding = 0.18,
      nudge_x = ifelse(calls$tier_short == "Tier 3 (Moderate)" & calls$gnomad_loeuf < 0.35, 0.28, 0),
      min.segment.length = 0, seed = 47, max.overlaps = Inf
    ) +
    annotate(
      "label", x = 0.48, y = 0.14, hjust = 0,
      label = "LOEUF < 0.35:\nAvoid systemic\ncomplete blockade",
      size = 2.6, fontface = "bold", color = "#be123c", fill = alpha("white", 0.90), label.size = 0, lineheight = 0.98
    ) +
    scale_fill_manual(values = tier_pal, guide = "none") +
    scale_y_continuous(breaks = seq(0, 2.0, 0.5)) + coord_cartesian(ylim = c(0, 2.05)) +
    labs(x = "RenalKB human genetic scorecard tier (N = 17,837)", y = "gnomAD LOEUF") +
    theme_activity_sci(12.0) +
    theme(axis.text.x = element_text(angle = 16, hjust = 1, face = "bold", size = 9.4))
}

options(repr.plot.width = 6.6, repr.plot.height = 5.4, repr.plot.res = 180)
plot_m1_panel_f("data/main1_panel_e_loeuf_targets.csv")''',
    "m1_panel_f",
))

# Main1 Composite Assembly
CELLS.append((
    "markdown",
    "## Composite Assembly — `Fig_DrugActivity_Main1` (Panels A–F, Non-Nested)",
    None,
))
CELLS.append((
    "code",
    r'''assemble_main1_figure <- function(data_dir, out_prefix) {
  p_a <- wrap_elements(full = plot_m1_panel_a(file.path(data_dir, "main1_panel_a_stereo_divergence.csv")))
  p_b <- wrap_elements(full = plot_m1_panel_b(file.path(data_dir, "main1_panel_b_lof_gof_pairs.csv"), file.path(data_dir, "main1_panel_b_stats.csv")))
  p_c <- wrap_elements(full = plot_m1_panel_c(file.path(data_dir, "main1_panel_c_redock_benchmark.csv")))
  p_d <- wrap_elements(full = plot_m1_panel_d(file.path(data_dir, "main1_panel_d_active_decoy_docking.csv"), file.path(data_dir, "main1_panel_d_enrichment_roc.csv")))
  p_e <- wrap_elements(full = plot_m1_panel_e(file.path(data_dir, "main1_panel_e_rtps_vs_le.csv")))
  p_f <- wrap_elements(full = plot_m1_panel_f(file.path(data_dir, "main1_panel_e_loeuf_targets.csv")))

  fig_m1 <- ((p_a | p_b | p_c) + plot_layout(widths = c(1.00, 1.00, 1.06))) /
    ((p_d | p_e | p_f) + plot_layout(widths = c(0.95, 0.98, 1.13))) +
    plot_layout(heights = c(1.02, 0.98)) +
    plot_annotation(
      tag_levels = "A",
      theme = theme(
        plot.tag = element_text(face = "bold", size = 19, color = "#0f172a"),
        plot.margin = margin(10, 12, 10, 10)
      )
    )

  ggsave(paste0(out_prefix, ".pdf"), plot = fig_m1, device = cairo_pdf, width = 45.72, height = 36.00, units = "cm")
  ggsave(paste0(out_prefix, ".png"), plot = fig_m1, dpi = 400, width = 45.72, height = 36.00, units = "cm", bg = "white")
  fig_m1
}

options(repr.plot.width = 18.0, repr.plot.height = 14.2, repr.plot.res = 150)
assemble_main1_figure("data", "Fig_DrugActivity_Main1")''',
    "Fig_DrugActivity_Main1",
))

# ======================== MAIN 2 PANELS A–F ========================
CELLS.append((
    "markdown",
    "## Main2 Panel A — Stepwise Screening Retention Funnel Across 4 Flagship Kidney Targets",
    None,
))
CELLS.append((
    "code",
    r'''plot_m2_panel_a <- function(funnel_csv) {
  fn <- read_csv(funnel_csv, show_col_types = FALSE) |>
    mutate(
      stage_short = recode(
        stage,
        "1. RTPS + Curated Pool"       = "1. RTPS Pool",
        "2. Direction Aligned/Neutral" = "2. Dir. OK",
        "3. Vina <= -7.0 & LE >= 0.25" = "3. 3D Pocket",
        "4. T-DIKI Safe & In-Domain"   = "4. T-DIKI OK",
        "5. Systemic ADMET & PAINS=0"  = "5. Final Cand."
      ),
      stage_short = factor(stage_short, levels = c("1. RTPS Pool", "2. Dir. OK", "3. 3D Pocket", "4. T-DIKI OK", "5. Final Cand.")),
      target = factor(target, levels = c("TGFBR1", "NR3C2", "PPARA", "JAK2"))
    )

  t_pal <- c("TGFBR1" = "#1d4ed8", "NR3C2" = "#0d9488", "PPARA" = "#d97706", "JAK2" = "#7c3aed")

  ggplot(fn, aes(x = stage_short, y = retention_pct, color = target, group = target)) +
    geom_line(linewidth = 1.05) +
    geom_point(aes(fill = target), shape = 21, size = 3.3, color = "white", stroke = 0.55) +
    geom_text_repel(
      data = fn |> filter(stage_idx == 5),
      aes(label = sprintf("%s (%d / %.1f%%)", target, count, retention_pct)),
      direction = "y", nudge_x = 0.20, hjust = 0, size = 3.0, fontface = "bold",
      min.segment.length = 0, segment.linewidth = 0.35, box.padding = 0.16, show.legend = FALSE, seed = 10
    ) +
    scale_color_manual(values = t_pal, name = "Target") +
    scale_fill_manual(values = t_pal, name = "Target") +
    scale_x_discrete(expand = expansion(add = c(0.25, 3.65))) +
    scale_y_continuous(limits = c(0, 108), breaks = seq(0, 100, 25)) +
    labs(x = "Sequential screening stage", y = "Library retention (%)") +
    theme_activity_sci(12.0) +
    theme(
      axis.text.x = element_text(angle = 22, hjust = 1, face = "bold", size = 9.6),
      legend.position = "top",
      legend.margin = margin(0, 0, -4, 0)
    )
}

options(repr.plot.width = 5.6, repr.plot.height = 5.6, repr.plot.res = 180)
plot_m2_panel_a("data/main2_panel_a_funnel.csv")''',
    "m2_panel_a",
))

CELLS.append((
    "markdown",
    "## Main2 Panel B — 2D Small-Molecule Activity × Multi-Organ Safety Space Across 4 Flagship Targets",
    None,
))
CELLS.append((
    "code",
    r'''plot_m2_panel_b <- function(space_csv, callouts_csv) {
  sp <- read_csv(space_csv, show_col_types = FALSE) |>
    filter(!is.na(ligand_efficiency), !is.na(combined_safety_risk)) |>
    mutate(
      cat = case_when(
        is_reference       ~ "Clinical Ref.",
        evidence_tier == 3 ~ "Tier-4 Trap",
        evidence_tier == 0 ~ "Tier-1 Aligned",
        evidence_tier == 1 ~ "Tier-2 RTPS",
        TRUE               ~ "Tier-3 Weak"
      ),
      cat = factor(cat, levels = c("Tier-3 Weak", "Tier-4 Trap", "Tier-2 RTPS", "Tier-1 Aligned", "Clinical Ref.")),
      target_lbl = recode(
        target,
        "TGFBR1" = "TGFBR1 (3TZM, Inhibit)",
        "NR3C2"  = "NR3C2 (2AA2, Inhibit)",
        "PPARA"  = "PPARA (2P54, Enhance)",
        "JAK2"   = "JAK2 (3KRR, Inhibit)"
      ),
      target_lbl = factor(target_lbl, levels = c("TGFBR1 (3TZM, Inhibit)", "NR3C2 (2AA2, Inhibit)", "PPARA (2P54, Enhance)", "JAK2 (3KRR, Inhibit)"))
    )

  calls <- read_csv(callouts_csv, show_col_types = FALSE) |>
    filter(!is.na(ligand_efficiency), !is.na(combined_safety_risk)) |>
    mutate(
      cat = case_when(
        is_reference       ~ "Clinical Ref.",
        evidence_tier == 3 ~ "Tier-4 Trap",
        evidence_tier == 0 ~ "Tier-1 Aligned",
        evidence_tier == 1 ~ "Tier-2 RTPS",
        TRUE               ~ "Tier-3 Weak"
      ),
      target_lbl = recode(
        target,
        "TGFBR1" = "TGFBR1 (3TZM, Inhibit)",
        "NR3C2"  = "NR3C2 (2AA2, Inhibit)",
        "PPARA"  = "PPARA (2P54, Enhance)",
        "JAK2"   = "JAK2 (3KRR, Inhibit)"
      ),
      target_lbl = factor(target_lbl, levels = levels(sp$target_lbl)),
      short_name = str_trunc(str_remove(compound_name, "^[A-Z0-9]+_"), 14)
    ) |>
    group_by(target_lbl) |>
    slice_head(n = 5) |>
    ungroup()

  fludro <- sp |>
    filter(target == "NR3C2", str_detect(compound_name, "FLUDROCORTISONE")) |>
    mutate(short_name = "Fludrocortisone (Opp.)") |>
    slice_head(n = 1)
  calls <- bind_rows(calls, fludro) |> distinct(target_lbl, compound_id, .keep_all = TRUE)

  cat_pal <- c(
    "Tier-3 Weak"   = "#cbd5e1",
    "Tier-4 Trap"   = "#e11d48",
    "Tier-2 RTPS"   = "#2563eb",
    "Tier-1 Aligned"= "#0d9488",
    "Clinical Ref." = "#d97706"
  )
  cat_shp <- c(
    "Tier-3 Weak"   = 16,
    "Tier-4 Trap"   = 17,
    "Tier-2 RTPS"   = 16,
    "Tier-1 Aligned"= 16,
    "Clinical Ref." = 18
  )

  ggplot(sp, aes(x = ligand_efficiency, y = combined_safety_risk)) +
    annotate("rect", xmin = 0.30, xmax = 0.62, ymin = 0, ymax = 0.38, fill = "#ecfdf5", alpha = 0.55) +
    annotate("rect", xmin = 0.08, xmax = 0.62, ymin = 0.55, ymax = 0.90, fill = "#fff1f2", alpha = 0.45) +
    geom_hline(yintercept = 0.38, linetype = "dashed", color = "#0f766e", linewidth = 0.4) +
    geom_vline(xintercept = 0.30, linetype = "dashed", color = "#0f766e", linewidth = 0.4) +
    geom_point(aes(color = cat, shape = cat), size = 1.9, alpha = 0.78) +
    geom_point(
      data = calls,
      aes(fill = cat),
      shape = 21, size = 2.7, color = "#0f172a", stroke = 0.5, show.legend = FALSE
    ) +
    geom_label_repel(
      data = calls,
      aes(label = short_name, color = cat),
      size = 2.45, fontface = "bold", fill = alpha("white", 0.90), label.size = 0.16,
      box.padding = 0.22, point.padding = 0.16, min.segment.length = 0, seed = 52, max.overlaps = Inf, show.legend = FALSE
    ) +
    facet_wrap(~ target_lbl, ncol = 2) +
    scale_color_manual(values = cat_pal, name = NULL) +
    scale_fill_manual(values = cat_pal, guide = "none") +
    scale_shape_manual(values = cat_shp, name = NULL) +
    scale_x_continuous(limits = c(0.10, 0.58), breaks = seq(0.15, 0.55, 0.15)) +
    scale_y_continuous(limits = c(0.05, 0.88), breaks = seq(0.2, 0.8, 0.2)) +
    labs(x = "Ligand Efficiency (LE, kcal/mol/atom)", y = "Combined T-DIKI + systemic risk") +
    theme_activity_sci(11.6) +
    theme(
      legend.position = "top",
      legend.text = element_text(size = 8.8),
      legend.margin = margin(0, 0, -4, 0),
      strip.text = element_text(size = 9.6, face = "bold")
    )
}

options(repr.plot.width = 6.6, repr.plot.height = 5.8, repr.plot.res = 180)
plot_m2_panel_b("data/main2_panel_b_decision_space.csv", "data/main2_panel_b_callouts.csv")''',
    "m2_panel_b",
))

CELLS.append((
    "markdown",
    "## Main2 Panel C — Multi-Parameter Drug-Likeness, ADMET & Renal Safety Profile Matrix",
    None,
))
CELLS.append((
    "code",
    r'''plot_m2_panel_c <- function(mat_csv) {
  df <- read_csv(mat_csv, show_col_types = FALSE) |>
    mutate(
      clean_name = str_remove(compound_name, "^[A-Z0-9]+_"),
      clean_name = str_trunc(clean_name, 16),
      role_tag = case_when(
        role == "Clinical Reference" ~ "[Ref]",
        role == "Tier-4 Trap"        ~ "[Trap]",
        TRUE                         ~ "[Cand.]"
      ),
      row_lbl = sprintf("%s %s", clean_name, role_tag),
      target = factor(target, levels = c("TGFBR1", "NR3C2", "PPARA", "JAK2"))
    )

  long_df <- df |>
    select(target, row_lbl, role, neg_vina, ligand_efficiency, tdiki_struct, hERG, DILI, AMES, ClinTox, CYP3A4, Bioavailability, QED) |>
    pivot_longer(
      cols = c(neg_vina, ligand_efficiency, tdiki_struct, hERG, DILI, AMES, ClinTox, CYP3A4, Bioavailability, QED),
      names_to = "metric", values_to = "raw_val"
    ) |>
    mutate(
      desirability = case_when(
        metric == "neg_vina"          ~ rescale(raw_val, to = c(0, 1), from = c(5.5, 11.5)),
        metric == "ligand_efficiency" ~ rescale(raw_val, to = c(0, 1), from = c(0.18, 0.48)),
        metric == "Bioavailability"   ~ raw_val,
        metric == "QED"               ~ raw_val,
        TRUE                          ~ 1.0 - raw_val
      ),
      desirability = pmin(pmax(desirability, 0), 1),
      metric = factor(
        metric,
        levels = c("neg_vina", "ligand_efficiency", "QED", "Bioavailability", "tdiki_struct", "hERG", "DILI", "AMES", "ClinTox", "CYP3A4"),
        labels = c("-Vina", "LE", "QED", "Bioav", "T-DIKI", "hERG", "DILI", "AMES", "ClinTox", "CYP3A4")
      ),
      val_txt = ifelse(metric == "-Vina", sprintf("%.1f", raw_val), sprintf("%.2f", raw_val)),
      txt_col = ifelse(desirability < 0.25 | desirability > 0.82, "white", "#0f172a")
    )

  keep_rows <- df |>
    group_by(target, role) |>
    slice_head(n = 2) |>
    ungroup() |>
    group_by(target) |>
    slice_head(n = 5) |>
    pull(row_lbl)

  long_df <- long_df |>
    filter(row_lbl %in% keep_rows) |>
    group_by(target) |>
    mutate(row_lbl = factor(row_lbl, levels = rev(unique(row_lbl)))) |>
    ungroup()

  ggplot(long_df, aes(x = metric, y = row_lbl, fill = desirability)) +
    geom_tile(color = "white", linewidth = 0.55) +
    geom_text(aes(label = val_txt, color = txt_col), size = 2.6, fontface = "bold") +
    scale_color_identity() +
    facet_grid(target ~ ., scales = "free_y", space = "free_y") +
    scale_fill_gradient2(
      low = "#e11d48", mid = "#f8fafc", high = "#0d9488", midpoint = 0.5,
      breaks = c(0.1, 0.5, 0.9), labels = c("Liability", "Mid", "Favorable"),
      name = "Property desirability"
    ) +
    labs(x = NULL, y = NULL) +
    theme_activity_sci(11.4) +
    theme(
      axis.line = element_blank(),
      axis.ticks = element_blank(),
      axis.text.x = element_text(angle = 32, hjust = 1, face = "bold", size = 9.0),
      axis.text.y = element_text(size = 8.8, face = "bold"),
      strip.text.y = element_text(angle = 0, face = "bold", size = 9.8),
      legend.position = "top",
      legend.key.width = unit(1.0, "cm"),
      legend.key.height = unit(0.24, "cm"),
      panel.spacing = unit(0.18, "lines")
    )
}

options(repr.plot.width = 6.2, repr.plot.height = 5.8, repr.plot.res = 180)
plot_m2_panel_c("data/main2_panel_c_multiparam_matrix.csv")''',
    "m2_panel_c",
))

CELLS.append((
    "markdown",
    "## Main2 Panel D — Atomic Pocket Residue Contact Fingerprints Across Co-Crystal, Reference & Candidate Ligands",
    None,
))
CELLS.append((
    "code",
    r'''plot_m2_panel_d <- function(contacts_csv) {
  pc <- read_csv(contacts_csv, show_col_types = FALSE) |>
    mutate(
      comp_short = str_remove(compound_name, "^[A-Z0-9]+_"),
      comp_short = str_replace(comp_short, " \\(Ref\\)", "*"),
      comp_short = str_trunc(comp_short, 16),
      res_short = str_remove(residue, "^[A-Z]:"),
      itype_code = case_when(
        interaction_type == "hbond_or_polar" ~ "H",
        interaction_type == "hydrophobic"    ~ "P",
        TRUE                                 ~ "V"
      ),
      target = factor(target, levels = c("TGFBR1", "NR3C2", "PPARA", "JAK2"))
    )

  top_res <- pc |>
    group_by(target, res_short, resseq) |>
    summarise(n_lig = n_distinct(comp_short), mean_d = mean(min_dist), .groups = "drop") |>
    arrange(target, desc(n_lig), mean_d) |>
    group_by(target) |>
    slice_head(n = 10) |>
    ungroup()

  sub_pc <- pc |>
    inner_join(top_res |> select(target, res_short), by = c("target", "res_short")) |>
    mutate(role = factor(role, levels = c("Co-Crystal", "Reference", "Lead"))) |>
    arrange(target, role, comp_short)

  comp_ord <- sub_pc |>
    distinct(target, role, comp_short) |>
    arrange(target, desc(role), comp_short) |>
    pull(comp_short) |>
    unique()
  sub_pc <- sub_pc |> mutate(comp_short = factor(comp_short, levels = comp_ord))

  ggplot(sub_pc, aes(x = res_short, y = comp_short, fill = min_dist)) +
    geom_tile(color = "white", linewidth = 0.5) +
    geom_text(aes(label = itype_code, color = min_dist <= 3.15), size = 2.6, fontface = "bold", show.legend = FALSE) +
    facet_wrap(~ target, scales = "free", ncol = 2) +
    scale_fill_gradient(low = "#1d4ed8", high = "#dbeafe", limits = c(2.4, 4.2), oob = squish, name = "Min dist (A)\n[H: H-bond, P: Hydroph., V: vdW]") +
    scale_color_manual(values = c("TRUE" = "white", "FALSE" = "#0f172a")) +
    labs(x = "Conserved orthosteric pocket residues", y = NULL) +
    theme_activity_sci(11.4) +
    theme(
      axis.line = element_blank(),
      axis.ticks = element_blank(),
      axis.text.x = element_text(angle = 35, hjust = 1, size = 8.4, face = "bold"),
      axis.text.y = element_text(size = 8.6, face = "bold"),
      strip.text = element_text(size = 10.0, face = "bold"),
      legend.position = "top",
      legend.key.width = unit(1.0, "cm"),
      legend.key.height = unit(0.24, "cm")
    )
}

options(repr.plot.width = 6.8, repr.plot.height = 5.4, repr.plot.res = 180)
plot_m2_panel_d("data/main2_panel_d_pocket_contacts.csv")''',
    "m2_panel_d",
))

CELLS.append((
    "markdown",
    "## Main2 Panel E — Same-Protocol Head-to-Head Improvement vs Clinical Reference Drugs",
    None,
))
CELLS.append((
    "code",
    r'''plot_m2_panel_e <- function(mb_csv) {
  mb <- read_csv(mb_csv, show_col_types = FALSE) |>
    mutate(lead_clean = str_remove(lead_name, "^[A-Z0-9]+_"))

  delta_df <- mb |>
    select(target, lead_clean, delta_le, delta_tdiki_reduction, delta_dili_reduction, delta_herg_reduction, delta_cyp3a4_reduction, delta_solubility_gain) |>
    mutate(delta_le_x5 = delta_le * 5.0) |>
    pivot_longer(
      cols = c(delta_le_x5, delta_tdiki_reduction, delta_dili_reduction, delta_herg_reduction, delta_cyp3a4_reduction, delta_solubility_gain),
      names_to = "metric", values_to = "gain"
    ) |>
    mutate(
      metric = factor(
        metric,
        levels = rev(c("delta_tdiki_reduction", "delta_dili_reduction", "delta_herg_reduction", "delta_cyp3a4_reduction", "delta_solubility_gain", "delta_le_x5")),
        labels = rev(c("T-DIKI reduction", "DILI reduction", "hERG reduction", "CYP3A4 reduction", "Solubility gain", "LE gain (x5)"))
      ),
      lbl_txt = ifelse(metric == "LE gain (x5)", sprintf("%+.3f", gain / 5.0), sprintf("%+.2f", gain)),
      target_lbl = sprintf("%s (%s)", target, lead_clean),
      target_lbl = factor(target_lbl, levels = sprintf("%s (%s)", mb$target, mb$lead_clean))
    )

  ggplot(delta_df, aes(x = gain, y = metric, fill = gain > 0)) +
    geom_vline(xintercept = 0, color = "#334155", linewidth = 0.45) +
    geom_col(width = 0.62, alpha = 0.88) +
    geom_text(
      aes(label = lbl_txt, hjust = ifelse(gain >= 0, -0.12, 1.12)),
      size = 2.65, fontface = "bold", color = "#0f172a"
    ) +
    facet_wrap(~ target_lbl, ncol = 2) +
    scale_fill_manual(values = c("TRUE" = "#0d9488", "FALSE" = "#e11d48"), labels = c("TRUE" = "Advantage vs Ref", "FALSE" = "Tradeoff"), name = NULL) +
    scale_x_continuous(limits = c(-0.92, 1.68), breaks = c(-0.5, 0, 0.5, 1.0)) +
    labs(x = "Same-protocol improvement vs clinical reference", y = NULL) +
    theme_activity_sci(11.2) +
    theme(
      axis.text.y = element_text(size = 8.8, face = "bold"),
      strip.text = element_text(size = 9.4, face = "bold"),
      legend.position = "top",
      legend.margin = margin(0, 0, -4, 0)
    )
}

options(repr.plot.width = 6.0, repr.plot.height = 5.4, repr.plot.res = 180)
plot_m2_panel_e("data/main2_panel_e_mebetter_deltas.csv")''',
    "m2_panel_e",
))

CELLS.append((
    "markdown",
    "## Main2 Panel F — Unified 2D Chemical Structure Pairs (Clinical Reference vs Priority Candidate)",
    None,
))
CELLS.append((
    "code",
    r'''plot_m2_panel_f <- function(mb_csv) {
  mb <- read_csv(mb_csv, show_col_types = FALSE) |>
    mutate(lead_clean = str_remove(lead_name, "^[A-Z0-9]+_"))

  p <- ggplot() +
    xlim(0, 2) +
    ylim(0, 4.40) +
    coord_cartesian(xlim = c(0, 2), ylim = c(0, 4.40), expand = FALSE)

  for (i in seq_len(nrow(mb))) {
    r <- mb[i, ]
    img_lead <- png::readPNG(r$lead_png)
    img_ref  <- png::readPNG(r$ref_png)
    g_lead <- grid::rasterGrob(img_lead, interpolate = TRUE)
    g_ref  <- grid::rasterGrob(img_ref, interpolate = TRUE)

    y0 <- (nrow(mb) - i) * 1.10 + 0.03
    y1 <- y0 + 1.02

    p <- p +
      annotate("rect", xmin = 0.02, xmax = 1.98, ymin = y0, ymax = y1, fill = "white", color = "#cbd5e1", linewidth = 0.45) +
      annotation_custom(g_ref,  xmin = 0.05, xmax = 0.94, ymin = y0 + 0.04, ymax = y0 + 0.80) +
      annotation_custom(g_lead, xmin = 1.06, xmax = 1.95, ymin = y0 + 0.04, ymax = y0 + 0.80) +
      annotate("text", x = 0.46, y = y0 + 0.92, label = sprintf("Ref: %s (LE %.2f)", r$ref_name, r$ref_le), size = 2.52, fontface = "bold", color = "#475569") +
      annotate("text", x = 1.50, y = y0 + 0.92, label = sprintf("Candidate: %s (LE %.2f)", r$lead_clean, r$lead_le), size = 2.50, fontface = "bold", color = "#0f766e") +
      annotate("label", x = 1.00, y = y0 + 0.42, label = sprintf("%s\nTani=%.2f", r$target, r$ecfp4_tanimoto), size = 2.45, fontface = "bold", fill = alpha("#f1f5f9", 0.95), color = "#1d4ed8", label.size = 0.25)
  }

  p +
    theme_void() +
    theme(plot.margin = margin(6, 6, 6, 6))
}

options(repr.plot.width = 5.6, repr.plot.height = 5.4, repr.plot.res = 180)
plot_m2_panel_f("data/main2_panel_e_mebetter_deltas.csv")''',
    "m2_panel_f",
))

CELLS.append((
    "markdown",
    "## Composite Assembly — `Fig_DrugActivity_Main2` (Panels A–F, Non-Nested)",
    None,
))
CELLS.append((
    "code",
    r'''assemble_main2_figure <- function(data_dir, out_prefix) {
  p_a <- wrap_elements(full = plot_m2_panel_a(file.path(data_dir, "main2_panel_a_funnel.csv")))
  p_b <- wrap_elements(full = plot_m2_panel_b(file.path(data_dir, "main2_panel_b_decision_space.csv"), file.path(data_dir, "main2_panel_b_callouts.csv")))
  p_c <- wrap_elements(full = plot_m2_panel_c(file.path(data_dir, "main2_panel_c_multiparam_matrix.csv")))
  p_d <- wrap_elements(full = plot_m2_panel_d(file.path(data_dir, "main2_panel_d_pocket_contacts.csv")))
  p_e <- wrap_elements(full = plot_m2_panel_e(file.path(data_dir, "main2_panel_e_mebetter_deltas.csv")))
  p_f <- wrap_elements(full = plot_m2_panel_f(file.path(data_dir, "main2_panel_e_mebetter_deltas.csv")))

  fig_m2 <- ((p_a | p_b | p_c) + plot_layout(widths = c(0.86, 1.12, 1.04))) /
    ((p_d | p_e | p_f) + plot_layout(widths = c(1.12, 0.96, 0.94))) +
    plot_layout(heights = c(1.02, 0.98)) +
    plot_annotation(
      tag_levels = "A",
      theme = theme(
        plot.tag = element_text(face = "bold", size = 19, color = "#0f172a"),
        plot.margin = margin(10, 12, 10, 10)
      )
    )

  ggsave(paste0(out_prefix, ".pdf"), plot = fig_m2, device = cairo_pdf, width = 45.72, height = 38.00, units = "cm")
  ggsave(paste0(out_prefix, ".png"), plot = fig_m2, dpi = 400, width = 45.72, height = 38.00, units = "cm", bg = "white")
  fig_m2
}

options(repr.plot.width = 18.0, repr.plot.height = 15.0, repr.plot.res = 150)
assemble_main2_figure("data", "Fig_DrugActivity_Main2")''',
    "Fig_DrugActivity_Main2",
))

# ======================== SUPP S1 (Panels A–F, Non-Nested) ========================
CELLS.append((
    "markdown",
    "## Supplementary Figure S1 — Stereochemical Curation, Directional Alignment, AlphaFold Gate & Docking Benchmarks (Panels A–F)",
    None,
))
CELLS.append((
    "code",
    r'''assemble_supp_s1 <- function(data_dir, out_prefix) {
  # S1-A: Stereochemical mechanism-edge curation taxonomy
  tax_df <- read_csv(file.path(data_dir, "main1_panel_a_edges_taxonomy.csv"), show_col_types = FALSE) |>
    mutate(
      dir_lbl = recode(
        direction_class,
        "inhibitor" = "Inhibitor / Antagonist",
        "activator" = "Activator / Agonist",
        "modulator" = "Modulator",
        "unknown"   = "Binding / Unspecified"
      ),
      dir_lbl = factor(dir_lbl, levels = c(
        "Binding / Unspecified", "Modulator", "Activator / Agonist", "Inhibitor / Antagonist"
      )),
      match_lbl = factor(
        match_type,
        levels = c("External / non-LINCS", "InChIKey-14 mismatch (blocked)", "Exact 27-char InChIKey")
      )
    )
  match_pal <- c(
    "Exact 27-char InChIKey"         = "#1d4ed8",
    "InChIKey-14 mismatch (blocked)" = "#e11d48",
    "External / non-LINCS"           = "#cbd5e1"
  )
  tot_lbl <- tax_df |> group_by(dir_lbl) |> summarise(tot = sum(n_edges), .groups = "drop")
  p_s1a <- ggplot(tax_df, aes(x = n_edges, y = dir_lbl, fill = match_lbl)) +
    geom_col(width = 0.62, color = "white", linewidth = 0.35) +
    geom_text(
      data = tot_lbl,
      aes(x = tot, y = dir_lbl, label = trimws(format(tot, big.mark = ","))),
      inherit.aes = FALSE, hjust = -0.15, size = 3.2, fontface = "bold", color = "#0f172a"
    ) +
    scale_fill_manual(values = match_pal, name = "Stereochemical resolution") +
    scale_x_continuous(limits = c(0, 12600), breaks = seq(0, 10000, 2500), labels = comma, expand = c(0.01, 0)) +
    annotate(
      "label", x = 12300, y = 1.45, hjust = 1, vjust = 0,
      label = "14,690 curated edges\n3,862 exact 27-char matches\n464 stereo-mismatches blocked",
      size = 2.95, fontface = "bold", color = "#0f172a",
      fill = alpha("white", 0.92), lineheight = 1.05
    ) +
    labs(x = "Curated target-compound edges", y = NULL) +
    theme_activity_sci(11.6) +
    theme(
      axis.text.y = element_text(size = 9.6, face = "bold"),
      legend.position = "top",
      legend.direction = "vertical",
      legend.justification = "left",
      legend.margin = margin(0, 0, -2, 0),
      legend.text = element_text(size = 9.0)
    )

  # S1-B: Stereoisomer divergence ECDFs
  st <- read_csv(file.path(data_dir, "main1_panel_a_stereo_divergence.csv"), show_col_types = FALSE) |>
    mutate(
      rtps_norm = pmin(abs_delta_rtps / 100.0, 1.0),
      cos_norm  = pmin(tx_cosine_dist / 2.0, 1.0)
    ) |>
    select(cos_norm, rtps_norm, abs_delta_tdiki) |>
    pivot_longer(everything(), names_to = "metric", values_to = "val") |>
    mutate(
      metric = factor(
        metric,
        levels = c("abs_delta_tdiki", "cos_norm", "rtps_norm"),
        labels = c("Predicted kidney risk |Delta T-DIKI|", "Transcriptome (1 - cos) / 2", "|Delta RTPS| / 100")
      )
    )
  p_s1b <- ggplot(st, aes(x = val, color = metric)) +
    stat_ecdf(linewidth = 1.05) +
    scale_color_manual(values = c("#94a3b8", "#1d4ed8", "#0d9488"), name = "Stereoisomer divergence metric") +
    labs(x = "Normalized pairwise difference across 2,044 chiral pairs", y = "Empirical CDF") +
    theme_activity_sci(11.6) +
    theme(
      legend.position = "inside",
      legend.position.inside = c(0.97, 0.06),
      legend.justification = c(1, 0),
      legend.background = element_rect(fill = alpha("white", 0.92), color = "#e2e8f0", linewidth = 0.25),
      legend.text = element_text(size = 8.8)
    )

  # S1-C: Delta cos (LoF - GoF) violin + boxplot
  df_lg <- read_csv(file.path(data_dir, "main1_panel_b_lof_gof_pairs.csv"), show_col_types = FALSE) |>
    mutate(dir_lbl = ifelse(direction_class == "inhibitor", "Inhibitor\n(n=1,172)", "Activator\n(n=195)"))
  st_lg <- read_csv(file.path(data_dir, "main1_panel_b_stats.csv"), show_col_types = FALSE)
  dir_pal <- c("Inhibitor\n(n=1,172)" = "#1d4ed8", "Activator\n(n=195)" = "#0d9488")

  p_s1c <- ggplot(df_lg, aes(x = dir_lbl, y = delta_cos_lof_minus_gof, fill = dir_lbl, color = dir_lbl)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "#64748b", linewidth = 0.45) +
    geom_violin(alpha = 0.22, linewidth = 0.4, trim = TRUE, width = 0.72) +
    geom_boxplot(width = 0.25, fill = "white", outlier.size = 0.55, outlier.alpha = 0.35, linewidth = 0.5) +
    annotate("segment", x = 1, xend = 2, y = 0.86, yend = 0.86, color = "#0f172a", linewidth = 0.45) +
    annotate(
      "text", x = 1.5, y = 1.03,
      label = sprintf("p = %.2e | AUROC = %.3f\n(%d bidirectional targets)", st_lg$mw_p_value[1], st_lg$auroc_direction[1], st_lg$n_targets_bidirectional[1]),
      size = 2.95, fontface = "bold", color = "#0f172a", lineheight = 1.0
    ) +
    scale_fill_manual(values = dir_pal, guide = "none") +
    scale_color_manual(values = dir_pal, guide = "none") +
    scale_y_continuous(breaks = seq(-0.6, 0.9, 0.3)) + coord_cartesian(ylim = c(-0.85, 1.20)) +
    labs(x = NULL, y = "Inhibition - Activation score (LoF - GoF cos)") +
    theme_activity_sci(11.6) +
    theme(axis.text.x = element_text(size = 9.8, face = "bold"))

  # S1-D: Route B AlphaFold Pocket pLDDT vs PAE Quality Gate
  af <- read_csv(file.path(data_dir, "main1_panel_c_af_pockets.csv"), show_col_types = FALSE) |>
    mutate(
      qs_lbl = ifelse(quality_status == "trusted_local_alphafold", "Trusted local AF", "Rejected (low pLDDT / PAE)"),
      pt_lbl = paste0(symbol, " ", pocket_id)
    )
  af_calls <- af |>
    filter(
      (symbol == "KDM1A" & pocket_id == "P1") |
      (symbol == "ATP1B3" & pocket_id == "P1") |
      (symbol == "PLA2G4A" & pocket_id == "P43") |
      (symbol == "APOL1" & pocket_id %in% c("P1", "P39"))
    )
  p_s1d <- ggplot(af, aes(x = max_cross_pae, y = mean_plddt)) +
    annotate("rect", xmin = 0, xmax = 15, ymin = 70, ymax = 102, fill = "#ecfdf5", alpha = 0.55) +
    annotate("rect", xmin = 15, xmax = 31, ymin = 40, ymax = 70, fill = "#fff1f2", alpha = 0.55) +
    geom_hline(yintercept = 70, linetype = "dashed", color = "#be123c", linewidth = 0.45) +
    geom_vline(xintercept = 15, linetype = "dashed", color = "#be123c", linewidth = 0.45) +
    geom_point(aes(fill = qs_lbl, size = fpocket_druggability_score), shape = 21, color = "#0f172a", stroke = 0.45, alpha = 0.85) +
    geom_label_repel(
      data = af_calls,
      aes(label = sprintf("%s (D=%.2f)", pt_lbl, fpocket_druggability_score), color = qs_lbl),
      size = 2.75, fontface = "bold", fill = alpha("white", 0.92),
      box.padding = 0.25, point.padding = 0.2, min.segment.length = 0, seed = 31, max.overlaps = Inf, show.legend = FALSE
    ) +
    scale_fill_manual(values = c("Trusted local AF" = "#0d9488", "Rejected (low pLDDT / PAE)" = "#e11d48"), name = "Route B AF Gate") +
    scale_color_manual(values = c("Trusted local AF" = "#0f766e", "Rejected (low pLDDT / PAE)" = "#be123c"), guide = "none") +
    scale_size_continuous(range = c(1.8, 5.5), breaks = c(0.1, 0.5, 0.9), name = "fpocket score") +
    scale_x_continuous(limits = c(0, 31), breaks = seq(0, 30, 10)) +
    scale_y_continuous(limits = c(42, 102), breaks = seq(50, 100, 10)) +
    labs(x = "Max cross-domain PAE (A)", y = "Pocket mean pLDDT") +
    theme_activity_sci(11.6) +
    theme(legend.position = "right", legend.box = "vertical")

  # S1-E: Per-Target Curated Active vs Matched Decoy Boxplot
  dock_df <- read_csv(file.path(data_dir, "main1_panel_d_active_decoy_docking.csv"), show_col_types = FALSE) |>
    mutate(group = factor(group, levels = c("Matched Decoy", "Curated Active")))
  t_stats <- dock_df |>
    group_by(symbol) |>
    summarise(
      med_act = median(neg_vina[group == "Curated Active"]),
      p_va = wilcox.test(neg_vina[group == "Curated Active"], neg_vina[group == "Matched Decoy"], alternative = "greater", exact = FALSE)$p.value,
      y_top = max(neg_vina) + 0.55,
      .groups = "drop"
    ) |>
    mutate(
      sig_lbl = case_when(
        p_va < 0.001 ~ "***",
        p_va < 0.01  ~ "**",
        p_va < 0.05  ~ "*",
        p_va < 0.10  ~ ".",
        TRUE         ~ "ns"
      ),
      symbol_ord = fct_reorder(symbol, med_act)
    )
  dock_df <- dock_df |> mutate(symbol_ord = factor(symbol, levels = levels(t_stats$symbol_ord)))
  p_s1e <- ggplot(dock_df, aes(x = symbol_ord, y = neg_vina, fill = group)) +
    geom_boxplot(position = position_dodge(width = 0.72), width = 0.62, outlier.size = 0.85, alpha = 0.78, color = "#1e293b", linewidth = 0.38) +
    geom_text(
      data = t_stats,
      aes(x = symbol_ord, y = y_top, label = sig_lbl),
      inherit.aes = FALSE, size = 3.5, fontface = "bold", color = "#0f172a"
    ) +
    scale_fill_manual(values = c("Matched Decoy" = "#cbd5e1", "Curated Active" = "#1d4ed8"), name = NULL) +
    scale_y_continuous(breaks = seq(4, 13, 2)) + coord_cartesian(ylim = c(3.2, 13.8)) +
    labs(x = "Route A target (co-crystal pocket)", y = "Binding affinity (-DeltaG Vina, kcal/mol)") +
    theme_activity_sci(11.6) +
    theme(
      axis.text.x = element_text(angle = 22, hjust = 1, face = "bold", size = 9.8),
      legend.position = "top",
      legend.margin = margin(0, 0, -4, 0)
    )

  # S1-F: Stage-1 Coarse vs Stage-2 Refined Vina Convergence
  cr <- read_csv(file.path(data_dir, "supp_s1_coarse_vs_refined.csv"), show_col_types = FALSE) |>
    filter(!is.na(coarse_affinity), !is.na(refined_affinity))
  rp <- cor.test(cr$coarse_affinity, cr$refined_affinity, method = "pearson")
  p_s1f <- ggplot(cr, aes(x = coarse_affinity, y = refined_affinity, color = target)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "#64748b", linewidth = 0.48) +
    geom_point(alpha = 0.65, size = 1.7) +
    annotate(
      "label", x = min(cr$coarse_affinity), y = max(cr$refined_affinity), hjust = 0, vjust = 1,
      label = sprintf("N = %d refined poses\nPearson r = %.3f (p < 1e-16)", nrow(cr), rp$estimate),
      size = 2.95, fontface = "bold", fill = alpha("white", 0.92)
    ) +
    scale_color_manual(values = c("TGFBR1" = "#1d4ed8", "NR3C2" = "#0d9488", "PPARA" = "#d97706", "JAK2" = "#7c3aed"), name = "Target") +
    labs(x = "Stage-1 Coarse Vina (exh=4, kcal/mol)", y = "Stage-2 Refined Vina (exh=8, kcal/mol)") +
    theme_activity_sci(11.6) +
    theme(
      legend.position = "inside",
      legend.position.inside = c(0.98, 0.03),
      legend.justification = c(1, 0),
      legend.background = element_rect(fill = alpha("white", 0.92), color = "#e2e8f0", linewidth = 0.25)
    )

  fig_s1 <- ((wrap_elements(full = p_s1a) | wrap_elements(full = p_s1b) | wrap_elements(full = p_s1c)) + plot_layout(widths = c(1.04, 0.98, 0.98))) /
    ((wrap_elements(full = p_s1d) | wrap_elements(full = p_s1e) | wrap_elements(full = p_s1f)) + plot_layout(widths = c(1.06, 1.00, 0.94))) +
    plot_layout(heights = c(1.00, 1.00)) +
    plot_annotation(
      tag_levels = "A",
      theme = theme(
        plot.tag = element_text(face = "bold", size = 18, color = "#0f172a"),
        plot.margin = margin(10, 12, 10, 10)
      )
    )

  ggsave(paste0(out_prefix, ".pdf"), plot = fig_s1, device = cairo_pdf, width = 45.72, height = 35.00, units = "cm")
  ggsave(paste0(out_prefix, ".png"), plot = fig_s1, dpi = 400, width = 45.72, height = 35.00, units = "cm", bg = "white")
  fig_s1
}

options(repr.plot.width = 18.0, repr.plot.height = 13.8, repr.plot.res = 150)
assemble_supp_s1("data", "Fig_DrugActivity_Supp_S1")''',
    "Fig_DrugActivity_Supp_S1",
))

# ======================== SUPP S2 (Panels A–F, Non-Nested) ========================
CELLS.append((
    "markdown",
    "## Supplementary Figure S2 — 41-Endpoint ADMET-AI Atlas, Upstream Hit Audit, Chemical Space, Clash Check & Tier Summary (Panels A–F)",
    None,
))
CELLS.append((
    "code",
    r'''assemble_supp_s2 <- function(data_dir, out_prefix) {
  # S2-A: 41-Endpoint ADMET-AI DrugBank Approved Percentile Atlas
  ad41 <- read_csv(file.path(data_dir, "supp_s2_admet41_atlas.csv"), show_col_types = FALSE) |>
    filter(!is.na(drugbank_pct)) |>
    mutate(
      clean_name = str_trunc(str_remove(compound_name, "^[A-Z0-9]+_"), 15),
      row_lbl = sprintf("%s | %s", target, clean_name),
      cat_short = recode(
        category,
        "Absorption"   = "Abs.",
        "Distribution" = "Dist.",
        "Metabolism"   = "Metab. (CYP)",
        "Excretion"    = "Excr.",
        "Toxicity"     = "Tox."
      ),
      cat_short = factor(cat_short, levels = c("Abs.", "Dist.", "Metab. (CYP)", "Excr.", "Tox."))
    )
  keep_rows <- ad41 |>
    distinct(target, role, row_lbl) |>
    group_by(target, role) |>
    slice_head(n = 2) |>
    ungroup() |>
    group_by(target) |>
    slice_head(n = 4) |>
    pull(row_lbl)

  ad41_sub <- ad41 |> filter(row_lbl %in% keep_rows)
  p_s2a <- ggplot(ad41_sub, aes(x = endpoint_id, y = row_lbl, fill = drugbank_pct)) +
    geom_tile(color = "white", linewidth = 0.25) +
    facet_grid(. ~ cat_short, scales = "free_x", space = "free_x") +
    scale_fill_gradient2(low = "#2563eb", mid = "#f8fafc", high = "#d97706", midpoint = 50, name = "DrugBank\napproved pct.") +
    labs(x = "41 frozen ADMET-AI endpoints", y = NULL) +
    theme_activity_sci(10.8) +
    theme(
      axis.line = element_blank(),
      axis.ticks = element_blank(),
      axis.text.x = element_text(angle = 60, hjust = 1, size = 7.6),
      axis.text.y = element_text(size = 8.6, face = "bold"),
      strip.text = element_text(size = 9.4, face = "bold"),
      legend.key.height = unit(0.45, "cm"),
      legend.key.width = unit(0.22, "cm")
    )

  # S2-B: Systemic ADMET Audit of Exact RTPS & CG-MetaFormer Showcase Leads
  sh <- read_csv(file.path(data_dir, "supp_s2_rtps_cgmeta_audit.csv"), show_col_types = FALSE) |>
    mutate(compound_lbl = sprintf("%s (RTPS %.0f)", compound_name, rtps_dkd_tub),
           compound_name = fct_reorder(compound_lbl, rtps_dkd_tub)) |>
    select(compound_name, tdiki_prob, hERG, DILI, AMES, ClinTox, CYP3A4) |>
    pivot_longer(cols = -compound_name, names_to = "risk_ep", values_to = "prob") |>
    mutate(
      risk_ep = factor(risk_ep, levels = c("tdiki_prob", "hERG", "DILI", "AMES", "ClinTox", "CYP3A4"),
                       labels = c("T-DIKI v3", "hERG", "DILI", "AMES", "ClinTox", "CYP3A4")),
      txt_col = ifelse(prob >= 0.65, "white", "#0f172a")
    )
  p_s2b <- ggplot(sh, aes(x = risk_ep, y = compound_name, fill = prob)) +
    geom_tile(color = "white", linewidth = 0.5) +
    geom_text(aes(label = sprintf("%.2f", prob), color = txt_col), size = 2.7, fontface = "bold") +
    scale_color_identity() +
    scale_fill_gradient2(low = "#0d9488", mid = "#fef3c7", high = "#e11d48", midpoint = 0.45, limits = c(0, 1), name = "Risk prob.") +
    labs(x = "Renal & systemic ADMET-AI liability audit (RTPS/CG-MetaFormer leads)", y = NULL) +
    theme_activity_sci(11.0) +
    theme(
      axis.line = element_blank(),
      axis.ticks = element_blank(),
      axis.text.x = element_text(face = "bold", size = 9.6),
      axis.text.y = element_text(face = "bold", size = 9.2)
    )

  # S2-C: Chemical Space LINCS vs ChEMBL Clinical Drugs
  cs <- read_csv(file.path(data_dir, "supp_s1_chem_space.csv"), show_col_types = FALSE) |>
    pivot_longer(cols = c(mw, logp, tpsa, qed, sa_score, fraction_csp3), names_to = "prop", values_to = "val") |>
    group_by(prop) |>
    filter(between(val, quantile(val, 0.005, na.rm = TRUE), quantile(val, 0.995, na.rm = TRUE))) |>
    ungroup() |>
    mutate(
      prop = factor(
        prop,
        levels = c("mw", "logp", "tpsa", "qed", "sa_score", "fraction_csp3"),
        labels = c("MW (Da)", "cLogP", "TPSA (A^2)", "QED", "SA Score", "Fsp3")
      )
    )
  p_s2c <- ggplot(cs, aes(x = val, fill = cohort, color = cohort)) +
    geom_density(alpha = 0.30, linewidth = 0.65) +
    facet_wrap(~ prop, scales = "free", ncol = 3) +
    scale_fill_manual(values = c("LINCS Perturbation Library" = "#1d4ed8", "ChEMBL Clinical Drugs" = "#0d9488"), name = NULL) +
    scale_color_manual(values = c("LINCS Perturbation Library" = "#1d4ed8", "ChEMBL Clinical Drugs" = "#0d9488"), name = NULL) +
    labs(x = NULL, y = "Density") +
    theme_activity_sci(11.4) +
    theme(legend.position = "top", legend.margin = margin(0, 0, -4, 0))

  # S2-D: Minimum heavy-atom distance steric clash audit
  cr <- read_csv(file.path(data_dir, "supp_s1_coarse_vs_refined.csv"), show_col_types = FALSE) |>
    filter(!is.na(min_heavy_atom_dist))
  p_s2d <- ggplot(cr, aes(x = min_heavy_atom_dist, fill = has_steric_clash)) +
    geom_histogram(bins = 32, color = "white", linewidth = 0.25, alpha = 0.85) +
    geom_vline(xintercept = 2.0, linetype = "dashed", color = "#be123c", linewidth = 0.55) +
    annotate("text", x = 2.04, y = Inf, vjust = 1.4, hjust = 0, label = "Clash < 2.0 A", size = 2.95, fontface = "bold", color = "#be123c") +
    scale_fill_manual(values = c("FALSE" = "#0d9488", "TRUE" = "#e11d48"), labels = c("FALSE" = "Clash-free", "TRUE" = "Steric clash"), name = NULL) +
    labs(x = "Min heavy-atom distance (A)", y = "Docked poses") +
    theme_activity_sci(11.4) +
    theme(legend.position = "top", legend.margin = margin(0, 0, -4, 0))

  # S2-E: Cross-Cohort RTPS vs 3D Target LE Orthogonality
  orth <- read_csv(file.path(data_dir, "supp_s2_cross_cohort_orthogonality.csv"), show_col_types = FALSE) |>
    mutate(
      cohort = recode(
        cohort,
        "DKD_tub"             = "DKD_tub",
        "Human_KPMP_MYOF_FIB" = "KPMP_MYOF_FIB",
        "Human_KPMP_DKD_PT"   = "KPMP_DKD_PT",
        "ERCB_LN_glom"        = "ERCB_LN_glom"
      )
    )
  p_s2e <- ggplot(orth, aes(x = cohort, y = target, fill = spearman_rho)) +
    geom_tile(color = "white", linewidth = 0.7) +
    geom_text(aes(label = sprintf("%.2f\n(%s)", spearman_rho, ifelse(p_value < 0.01, sprintf("p=%.1e", p_value), sprintf("p=%.2f", p_value)))), size = 3.05, fontface = "bold", color = "#0f172a") +
    scale_fill_gradient2(low = "#2563eb", mid = "#f8fafc", high = "#e11d48", midpoint = 0, limits = c(-0.4, 0.4), name = "Spearman\nrho") +
    labs(x = "Upstream RTPS cohort", y = "3D Pocket LE target") +
    theme_activity_sci(11.4) +
    theme(axis.line = element_blank(), axis.ticks = element_blank(), axis.text.x = element_text(angle = 18, hjust = 1, face = "bold"), axis.text.y = element_text(face = "bold"))

  # S2-F: Multi-Target Summary Comparison (Tier counts)
  ms <- read_csv(file.path(data_dir, "supp_s2_multitarget_summary.csv"), show_col_types = FALSE) |>
    select(target, n_tier1, n_tier2, n_tier3, n_tier4_disqualified) |>
    pivot_longer(-target, names_to = "tier", values_to = "count") |>
    mutate(
      tier = factor(tier, levels = c("n_tier1", "n_tier2", "n_tier3", "n_tier4_disqualified"),
                    labels = c("Tier 1", "Tier 2", "Tier 3", "Tier 4 (Blocked)"))
    )
  p_s2f <- ggplot(ms, aes(x = target, y = count, fill = tier)) +
    geom_col(position = position_dodge(width = 0.75), width = 0.65, color = "white", linewidth = 0.3) +
    geom_text(aes(label = count), position = position_dodge(width = 0.75), vjust = -0.35, size = 3.05, fontface = "bold") +
    scale_fill_manual(values = c("Tier 1" = "#0d9488", "Tier 2" = "#2563eb", "Tier 3" = "#cbd5e1", "Tier 4 (Blocked)" = "#e11d48"), name = NULL) +
    scale_y_continuous(limits = c(0, 82)) +
    labs(x = "Flagship target (7-stage closed-loop run)", y = "Compound count") +
    theme_activity_sci(11.4) +
    theme(axis.text.x = element_text(face = "bold"), legend.position = "top", legend.margin = margin(0, 0, -4, 0))

  fig_s2 <- ((wrap_elements(full = p_s2a) | wrap_elements(full = p_s2b)) + plot_layout(widths = c(1.24, 0.86))) /
    ((wrap_elements(full = p_s2c) | wrap_elements(full = p_s2d)) + plot_layout(widths = c(1.12, 0.98))) /
    ((wrap_elements(full = p_s2e) | wrap_elements(full = p_s2f)) + plot_layout(widths = c(1.0, 1.0))) +
    plot_layout(heights = c(1.26, 0.92, 0.82)) +
    plot_annotation(
      tag_levels = "A",
      theme = theme(
        plot.tag = element_text(face = "bold", size = 18, color = "#0f172a"),
        plot.margin = margin(10, 12, 10, 10)
      )
    )

  ggsave(paste0(out_prefix, ".pdf"), plot = fig_s2, device = cairo_pdf, width = 45.72, height = 42.00, units = "cm")
  ggsave(paste0(out_prefix, ".png"), plot = fig_s2, dpi = 400, width = 45.72, height = 42.00, units = "cm", bg = "white")
  fig_s2
}

options(repr.plot.width = 18.0, repr.plot.height = 16.5, repr.plot.res = 150)
assemble_supp_s2("data", "Fig_DrugActivity_Supp_S2")''',
    "Fig_DrugActivity_Supp_S2",
))


def main() -> None:
    prev_dir = OUT_DIR / "cache" / "nb_previews"
    prev_dir.mkdir(parents=True, exist_ok=True)

    r_lines = [f'setwd("{OUT_DIR}")', 'pdf(NULL, width = 22, height = 20)']
    code_idx = 0
    cell_to_png: dict[int, Path] = {}
    for i, (ctype, src, tag) in enumerate(CELLS):
        if ctype != "code":
            continue
        code_idx += 1
        r_lines.append(f'cat("=== Running cell {i} ({tag or "setup"}) ===\\n")')
        if tag is None:
            r_lines.append(src)
        elif tag.startswith("Fig_DrugActivity_"):
            r_lines.append(src)
            p_png = OUT_DIR / f"{tag}.png"
            cell_to_png[i] = p_png
        else:
            p_png = prev_dir / f"{tag}.png"
            cell_to_png[i] = p_png
            lines = src.strip().splitlines()
            body, last_expr = "\n".join(lines[:-1]), lines[-1]
            r_lines.append(body)
            r_lines.append(f'png("{p_png}", width = 1600, height = 1050, res = 180, bg = "white")')
            r_lines.append(f"print({last_expr})")
            r_lines.append("dev.off()")

    r_script = OUT_DIR / "cache" / "run_notebook_cells.R"
    r_lines.append("dev.off()")
    r_script.write_text("\n\n".join(r_lines), encoding="utf-8")
    cp = subprocess.run([R_BIN, "--vanilla", str(r_script)], capture_output=True, text=True, check=False)
    print(cp.stdout)
    if cp.returncode != 0:
        print("R STDERR:\n", cp.stderr)
        raise SystemExit(cp.returncode)

    nb_cells = []
    exec_cnt = 0
    for i, (ctype, src, tag) in enumerate(CELLS):
        src_lines = [ln + "\n" for ln in src.splitlines()]
        if src_lines:
            src_lines[-1] = src_lines[-1].rstrip("\n")
        if ctype == "markdown":
            nb_cells.append({
                "cell_type": "markdown",
                "metadata": {},
                "source": src_lines,
            })
        else:
            exec_cnt += 1
            outputs = []
            if i in cell_to_png and cell_to_png[i].exists():
                b64 = base64.b64encode(cell_to_png[i].read_bytes()).decode("ascii")
                outputs.append({
                    "data": {
                        "image/png": b64,
                        "text/plain": ["<ggplot figure>"],
                    },
                    "metadata": {},
                    "output_type": "display_data",
                })
            nb_cells.append({
                "cell_type": "code",
                "execution_count": exec_cnt,
                "metadata": {},
                "outputs": outputs,
                "source": src_lines,
            })

    nb_doc = {
        "cells": nb_cells,
        "metadata": {
            "kernelspec": {
                "display_name": "R 4.6.1",
                "language": "R",
                "name": "ir461",
            },
            "language_info": {
                "codemirror_mode": "r",
                "file_extension": ".r",
                "mimetype": "text/x-r-source",
                "name": "R",
                "pygments_lexer": "r",
                "version": "4.6.1",
            },
        },
        "nbformat": 4,
        "nbformat_minor": 5,
    }
    nb_path = OUT_DIR / "drug_activity_main_figure.ipynb"
    nb_path.write_text(json.dumps(nb_doc, indent=1), encoding="utf-8")
    print(f"Wrote executed notebook: {nb_path} ({nb_path.stat().st_size / 1e6:.2f} MB)")


if __name__ == "__main__":
    main()
