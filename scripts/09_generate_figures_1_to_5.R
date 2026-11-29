#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(ggrepel)
})

PROJ <- "."
fig_dir <- file.path(PROJ, "results/figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

theme_pub <- function(base_size = 9) {
  theme_classic(base_size = base_size, base_family = "Arial") +
    theme(
      plot.title = element_text(size = 10, face = "bold", hjust = 0.5, family = "Arial"),
      axis.title = element_text(size = 9, family = "Arial", color = "black"),
      axis.text = element_text(size = 8, family = "Arial", color = "black"),
      legend.title = element_text(size = 8.5, face = "bold", family = "Arial"),
      legend.text = element_text(size = 8, family = "Arial"),
      strip.text = element_text(size = 8.5, face = "bold", family = "Arial"),
      plot.tag = element_text(size = 12, face = "bold", family = "Arial"),
      plot.margin = margin(6, 10, 6, 8)
    )
}

# Native macOS Quartz PDF fixes cairo_pdf TrueType Arial kerning distortion!
save_fig <- function(plot_obj, name, w, h) {
  pdf_path <- file.path(fig_dir, paste0(name, ".pdf"))
  png_path <- file.path(fig_dir, paste0(name, ".png"))
  quartz(type = "pdf", file = pdf_path, width = w, height = h, family = "Arial")
  print(plot_obj)
  dev.off()
  ggsave(png_path, plot_obj, width = w, height = h, dpi = 300, bg = "white")
  cat(sprintf("Saved %s (Quartz PDF + 300 DPI PNG, %.1f x %.1f in)\n", name, w, h))
}

# ==============================================================================
# FIGURE 1: Chronic Compression DEGs + Compartment-Specific Schwann Convergence
# ==============================================================================
res250 <- fread(file.path(PROJ, "results/g3_signal/GSE250152_DESeq2_primary.csv"))
res250[, sig := fifelse(padj <= 0.05 & log2FoldChange >= 0.5, "Up (n=1,094)",
                fifelse(padj <= 0.05 & log2FoldChange <= -0.5, "Down (n=1,183)", "NS"))]
res250[, neglog10q := pmin(-log10(pmax(padj, 1e-30)), 25)]
hl_genes <- c("TGFBI", "ETS1", "CD109", "CTSB", "CTSS", "PXDN", "AKR1C2", "FXYD6", "CLCN2", "PDK4", "NEK6", "RAPSN")

p1a <- ggplot(res250, aes(x = log2FoldChange, y = neglog10q, color = sig)) +
  geom_point(alpha = 0.55, size = 0.9) +
  scale_color_manual(values = c("Up (n=1,094)" = "#C0392B", "Down (n=1,183)" = "#2471A3", "NS" = "grey80")) +
  geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed", linewidth = 0.35, color = "grey40") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", linewidth = 0.35, color = "grey40") +
  geom_text_repel(data = res250[gene %in% hl_genes], aes(label = gene),
                  size = 2.6, family = "Arial", color = "black", box.padding = 0.35, force = 2, max.overlaps = 20) +
  labs(title = "Chronic Nerve Compression (GSE250152)", x = "log2 Fold Change (Compression vs Control)",
       y = "-log10(BH q-value)", color = NULL) +
  theme_pub() + theme(legend.position = "top")

comp_dt <- data.table(
  Compartment = factor(c("Whole Nerve", "Schwann (All)", "mySC (Myelinating)", "nmSC (Remak)",
                         "Stromal / Perineurial", "Vascular", "Immune / Macrophage"),
                       levels = rev(c("Whole Nerve", "Schwann (All)", "mySC (Myelinating)", "nmSC (Remak)",
                                      "Stromal / Perineurial", "Vascular", "Immune / Macrophage"))),
  rho_t = c(0.1651, 0.2161, 0.1754, 0.0410, 0.0315, 0.0293, -0.0992),
  NES_Up = c(1.53, 2.21, 1.98, 1.58, 0.87, 1.21, -1.60),
  NES_Dn = c(-2.13, -2.66, -2.35, 1.76, 1.15, 1.33, 1.33),
  Concordant = factor(c("Moderate", "Strong", "Strong", "Discordant", "Null", "Null", "Opposite"),
                      levels = c("Strong", "Moderate", "Null", "Discordant", "Opposite"))
)
p1b <- ggplot(comp_dt, aes(x = rho_t, y = Compartment, fill = Concordant)) +
  geom_col(width = 0.65) +
  geom_vline(xintercept = 0, linewidth = 0.4) +
  geom_text(aes(label = sprintf("%+.3f", rho_t), hjust = ifelse(rho_t >= 0, -0.15, 1.15)),
            size = 2.7, family = "Arial") +
  scale_fill_manual(values = c("Strong" = "#B03A2E", "Moderate" = "#E67E22", "Null" = "grey70",
                               "Discordant" = "#7F8C8D", "Opposite" = "#2E86C1")) +
  xlim(-0.18, 0.30) +
  guides(fill = guide_legend(nrow = 2, byrow = TRUE)) +
  labs(title = "Cross-Cohort Convergence", x = "Genome-Wide Spearman rho (vs GSE250152)",
       y = NULL, fill = NULL) +
  theme_pub() + theme(legend.position = "bottom")

nes_m <- melt(comp_dt, id.vars = "Compartment", measure.vars = c("NES_Up", "NES_Dn"),
              variable.name = "Arm", value.name = "NES")
nes_m[, Arm := ifelse(Arm == "NES_Up", "Comp-Up Top250", "Comp-Down Top250")]
p1c <- ggplot(nes_m, aes(x = NES, y = Compartment, color = Arm, shape = Arm)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
  geom_point(size = 3.2) +
  scale_color_manual(values = c("Comp-Up Top250" = "#C0392B", "Comp-Down Top250" = "#2471A3")) +
  guides(color = guide_legend(nrow = 2), shape = guide_legend(nrow = 2)) +
  labs(title = "Bidirectional GSEA Enrichment", x = "Normalized Enrichment Score (NES)",
       y = NULL, color = NULL, shape = NULL) +
  theme_pub() + theme(legend.position = "bottom", axis.text.y = element_blank())

fig1 <- (p1a | p1b | p1c) + plot_layout(widths = c(1.25, 1.05, 0.9)) + plot_annotation(tag_levels = "A")
save_fig(fig1, "Fig1_Compartment_Specific_Convergence", 13.2, 4.8)

# ==============================================================================
# FIGURE 2: BayesPrism Deconvolution, Gate 3C Composition Adjustment & Subtypes
# ==============================================================================
bp_df <- fread(file.path(PROJ, "results/phase2_pillar1/GSE250152_BayesPrism_fractions.csv"))
bp_m <- melt(bp_df, id.vars = c("title", "disease", "sex"),
             measure.vars = c("Stromal_Perineurial", "Schwann", "Immune_Macrophage", "Vascular"),
             variable.name = "Compartment", value.name = "Fraction")
bp_m[, Pct := 100 * Fraction]
ann_p <- data.table(
  Compartment = c("Stromal_Perineurial", "Schwann", "Immune_Macrophage", "Vascular"),
  label = c("*** (p=0.0002)", "** (p=0.005)", "** (p=0.006)", "ns (p=0.22)"),
  x = 1.5, y = c(46, 56, 5.6, 97)
)
p2a <- ggplot(bp_m, aes(x = disease, y = Pct, fill = disease)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.75, width = 0.55) +
  geom_jitter(width = 0.15, size = 1.1, alpha = 0.6) +
  geom_text(data = ann_p, aes(x = x, y = y, label = label), inherit.aes = FALSE, size = 2.5, family = "Arial", fontface = "bold") +
  facet_wrap(~ Compartment, scales = "free_y", nrow = 2) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.16))) +
  scale_fill_manual(values = c("Control" = "#5DADE2", "Compression" = "#E74C3C")) +
  labs(title = "BayesPrism Deconvolution (GSE250152)", x = NULL, y = "Estimated Cell Fraction (%)", fill = NULL) +
  theme_pub() + theme(legend.position = "none")

g3c <- fread(file.path(PROJ, "results/phase2_pillar1/Gate3C_45gene_composition_adjusted_audit.csv"))
p2b <- ggplot(g3c, aes(x = lfc_unadj, y = lfc_adj, color = arm)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_abline(slope = 1, intercept = 0, linetype = "dotted", color = "grey40") +
  geom_point(size = 2.1, alpha = 0.85) +
  geom_text_repel(data = g3c[gene %in% c("TGFBI", "ETS1", "CD109", "CTSB", "CTSS", "FXYD6", "CLCN2", "PDK4", "GSN")],
                  aes(label = gene), size = 2.6, family = "Arial", color = "black", box.padding = 0.35) +
  scale_color_manual(values = c("Up30" = "#C0392B", "Dn15" = "#2471A3")) +
  annotate("text", x = -2.0, y = 2.0, label = "91.1% (41/45) same sign\nVIF = 1.99\nMedian retention = 0.49",
           hjust = 0, size = 2.8, family = "Arial") +
  labs(title = "Gate 3C: Composition-Adjusted Effect", x = "Unadjusted log2FC (~ sex + disease)",
       y = "CLR Composition-Adjusted log2FC", color = "Program Arm") +
  theme_pub() + theme(legend.position = "bottom")

sub_df <- fread(file.path(PROJ, "results/phase2_pillar1/GSE285983_donor_45gene_Schwann_scores.csv"))
ord_lvl <- sub_df[, .(m = mean(score_net45)), by = level2][order(m), level2]
sub_df[, level2 := factor(level2, levels = ord_lvl)]
sub_df[, is_hl := ifelse(level2 == "CTRL", "CTRL", ifelse(level2 == "DPN", "DPN", "Other PNP"))]
p2c <- ggplot(sub_df, aes(x = level2, y = score_net45, fill = is_hl)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  geom_boxplot(outlier.shape = NA, alpha = 0.75, width = 0.55) +
  geom_jitter(width = 0.14, size = 1.5, alpha = 0.85) +
  scale_fill_manual(values = c("CTRL" = "#5DADE2", "DPN" = "#C0392B", "Other PNP" = "#F5B041")) +
  labs(title = "45-Gene Schwann Program Across Subtypes", x = "Neuropathy Subtype (GSE285983, n=37)",
       y = "Net 45-Gene Program Score (Up30 - Dn15)", fill = NULL) +
  theme_pub() + theme(legend.position = "bottom")

fig2 <- (p2a | p2b | p2c) + plot_annotation(tag_levels = "A")
save_fig(fig2, "Fig2_Deconvolution_Gate3C_and_Subtypes", 13.2, 4.8)

# ==============================================================================
# FIGURE 3: Core 45-Gene Schwann Program & MSigDB Hallmark Concordance
# ==============================================================================
up30 <- fread(file.path(PROJ, "results/g3_pillar1_GSE285983/Schwann_x_Compression_Concordant_UP.csv"))
dn15 <- fread(file.path(PROJ, "results/g3_pillar1_GSE285983/Schwann_x_Compression_Concordant_DN.csv"))
c45 <- rbindlist(list(up30[, Arm := "Concordant-Up (n=30)"], dn15[, Arm := "Concordant-Down (n=15)"]))
lbl_clean <- c("TGFBI", "CD109", "ETS1", "CTSB", "CTSS", "CNR1", "DAB2", "EMB", "CA8", "SOCS2",
               "FXYD6", "CLCN2", "PDK4", "LRRC7", "GAMT")
p3a <- ggplot(c45, aes(x = lfc250, y = lfc_sc, color = Arm)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_point(size = 2.4, alpha = 0.85) +
  geom_text_repel(data = c45[gene %in% lbl_clean], aes(label = gene),
                  size = 2.7, family = "Arial", color = "black", box.padding = 0.45, force = 3, max.overlaps = 20) +
  scale_color_manual(values = c("Concordant-Up (n=30)" = "#C0392B", "Concordant-Down (n=15)" = "#2471A3")) +
  labs(title = "45 Strict Concordant Schwann x Compression Genes",
       x = "log2FC in Chronic Compression (GSE250152)", y = "log2FC in Polyneuropathy Schwann (GSE285983)", color = NULL) +
  theme_pub() + theme(legend.position = "bottom")

hall <- fread(file.path(PROJ, "results/phase2_pillar1/Hallmark_GSEA_concordance.csv"))
hall_sig <- hall[padj_Compression_GSE250152 <= 0.05 & padj_Schwann_GSE285983 <= 0.05 &
                 sign(NES_Compression_GSE250152) == sign(NES_Schwann_GSE285983)]
hall_sig[, pw_clean := gsub("_", " ", sub("^HALLMARK_", "", pathway))]
hall_m <- melt(hall_sig, id.vars = "pw_clean",
               measure.vars = c("NES_Compression_GSE250152", "NES_Schwann_GSE285983", "NES_mySC_GSE285983"),
               variable.name = "Layer", value.name = "NES")
hall_m[, Layer := factor(Layer, levels = c("NES_Compression_GSE250152", "NES_Schwann_GSE285983", "NES_mySC_GSE285983"),
                         labels = c("Compression\n(GSE250152)", "Schwann All\n(GSE285983)", "mySC\n(GSE285983)"))]
pw_ord <- hall_sig[order(NES_Compression_GSE250152), pw_clean]
hall_m[, pw_clean := factor(pw_clean, levels = pw_ord)]
p3b <- ggplot(hall_m, aes(x = Layer, y = pw_clean, fill = NES)) +
  geom_tile(color = "white", linewidth = 0.4) +
  geom_text(aes(label = sprintf("%.2f", NES)), size = 2.5, family = "Arial") +
  scale_fill_gradient2(low = "#2471A3", mid = "white", high = "#C0392B", midpoint = 0) +
  labs(title = "Concordant MSigDB Hallmark Pathways", x = NULL, y = NULL, fill = "NES") +
  theme_pub()

fig3 <- (p3a | p3b) + plot_layout(widths = c(1.05, 1.15)) + plot_annotation(tag_levels = "A")
save_fig(fig3, "Fig3_Core45_and_Hallmark_Pathways", 11.8, 5.2)

# ==============================================================================
# FIGURE 4: Length-Matched 24-Cluster GWAS Cell-Type Risk Enrichment (Non-MHC)
# ==============================================================================
lc_dt <- fread(file.path(PROJ, "results/phase2_pillar2/Pillar2_24cluster_GWAS_enrichment_LENGTH_CORRECTED.csv"))
cts_lc <- lc_dt[trait == "CTS_noMHC_lenMatched"][order(z_score)]
cts_lc[, cluster := factor(cluster, levels = cluster)]
cts_lc[, sig := ifelse(bh_q <= 0.05, "BH q <= 0.05", "NS")]

p4a <- ggplot(cts_lc, aes(x = z_score, y = cluster, fill = sig)) +
  geom_col(width = 0.72) +
  geom_vline(xintercept = 0, linewidth = 0.4) +
  scale_fill_manual(values = c("BH q <= 0.05" = "#C0392B", "NS" = "grey75")) +
  labs(title = "Carpal Tunnel GWAS (Non-MHC, Length-Matched)", x = "EWCE Enrichment Z-score (2,000 Matched Perms)",
       y = "Human Sural Nerve Cell Cluster (GSE285983)", fill = NULL) +
  theme_pub() + theme(legend.position = "bottom")

dpn_lc <- lc_dt[trait == "DPN_noMHC_lenMatched"]
dpn_lc[, cluster := factor(cluster, levels = levels(cts_lc$cluster))]
dpn_lc[, sig := ifelse(bh_q <= 0.05, "BH q <= 0.05", "NS (All q=0.71)")]
p4b <- ggplot(dpn_lc, aes(x = z_score, y = cluster, fill = sig)) +
  geom_col(width = 0.72) +
  geom_vline(xintercept = 0, linewidth = 0.4) +
  scale_fill_manual(values = c("BH q <= 0.05" = "#C0392B", "NS (All q=0.71)" = "#7FB3D5")) +
  labs(title = "DPN GWAS (Non-MHC, Length-Matched)", x = "EWCE Enrichment Z-score (2,000 Matched Perms)",
       y = NULL, fill = NULL) +
  theme_pub() + theme(legend.position = "bottom", axis.text.y = element_blank())

fig4 <- (p4a | p4b) + plot_layout(widths = c(1.15, 0.85)) + plot_annotation(tag_levels = "A")
save_fig(fig4, "Fig4_24Cluster_GWAS_LengthCorrected", 10.8, 6.2)

# ==============================================================================
# FIGURE 5: GTEx v8 Tibial Nerve cis-eQTL Colocalization (PP.H4 >= 0.75)
# ==============================================================================
col_dt <- fread(file.path(PROJ, "results/phase2_pillar2/Pillar2_GTEx_TibialNerve_coloc.csv"))
top_cts <- col_dt[trait == "CTS_x_TibialNerve" & in_mhc == FALSE & PP_H4 >= 0.75][order(-PP_H4)][1:min(18, .N)]
top_cts[, label := ifelse(!is.na(gse250152_q) & gse250152_q <= 0.05, paste0(gene, " *"), gene)]
top_cts[, label := factor(label, levels = rev(label))]
top_cts[, is_deg := ifelse(!is.na(gse250152_q) & gse250152_q <= 0.05, "Compression DEG (q<=0.05)", "Not DEG")]

p5a <- ggplot(top_cts, aes(x = PP_H4, y = label, fill = is_deg)) +
  geom_col(width = 0.7) +
  geom_vline(xintercept = 0.75, linetype = "dashed", color = "grey40") +
  geom_text(aes(label = ifelse(is.na(peak_nerve_cluster), "", peak_nerve_cluster)), hjust = -0.15, size = 2.5, family = "Arial") +
  scale_fill_manual(values = c("Compression DEG (q<=0.05)" = "#C0392B", "Not DEG" = "#5DADE2")) +
  xlim(0, 1.22) +
  labs(title = "CTS x GTEx Tibial Nerve eQTL (Non-MHC)", x = "Colocalization Posterior Probability (PP.H4)",
       y = "Tibial Nerve eGene (* = GSE250152 DEG)", fill = NULL) +
  theme_pub() + theme(legend.position = "bottom")

top_dpn <- col_dt[trait == "DPN_x_TibialNerve" & PP_H4 >= 0.75][order(-PP_H4)][1:min(15, .N)]
top_dpn[, label := ifelse(in_mhc == FALSE, paste0(gene, " [non-MHC]"), gene)]
top_dpn[, label := factor(label, levels = rev(label))]
top_dpn[, region := ifelse(in_mhc == FALSE, "Non-MHC", "MHC (chr6)")]

p5b <- ggplot(top_dpn, aes(x = PP_H4, y = label, fill = region)) +
  geom_col(width = 0.7) +
  geom_vline(xintercept = 0.75, linetype = "dashed", color = "grey40") +
  geom_text(aes(label = ifelse(is.na(peak_nerve_cluster), "", peak_nerve_cluster)), hjust = -0.15, size = 2.5, family = "Arial") +
  scale_fill_manual(values = c("Non-MHC" = "#C0392B", "MHC (chr6)" = "#8E44AD")) +
  xlim(0, 1.22) +
  labs(title = "DPN x GTEx Tibial Nerve eQTL Coloc", x = "Colocalization Posterior Probability (PP.H4)",
       y = "Tibial Nerve eGene", fill = NULL) +
  theme_pub() + theme(legend.position = "bottom")

fig5 <- (p5a | p5b) + plot_annotation(tag_levels = "A")
save_fig(fig5, "Fig5_GTEx_TibialNerve_Coloc", 11.8, 5.4)

# ==============================================================================
# FIGURE 6: Schwann 4-State Trajectory, Barrier->Schwann LR & Virtual KD
# ==============================================================================
traj <- fread(file.path(PROJ, "results/phase2_strengthening/Schwann_4state_trajectory_45gene_scores.csv"))
traj[, state := factor(state, levels = c("mySC", "nmSC", "damageSC", "repairSC"))]
p6a <- ggplot(traj, aes(x = state, y = net45_expr, fill = pnp)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.78, position = position_dodge(0.75), width = 0.62) +
  geom_point(position = position_jitterdodge(jitter.width = 0.12, dodge.width = 0.75), size = 1.1, alpha = 0.6) +
  scale_fill_manual(values = c("CTRL" = "#5DADE2", "PNP" = "#C0392B")) +
  labs(title = "45-Gene Program Along Schwann States", x = "Schwann Cell State (GSE285983)",
       y = "Net 45-Gene Expression (Up30 - Dn15 log2CPM)", fill = NULL) +
  theme_pub() + theme(legend.position = "bottom")

lr <- fread(file.path(PROJ, "results/phase2_strengthening/Barrier_to_Schwann_LR_crosstalk.csv"))[1:10]
lr[, pair := factor(pair, levels = rev(pair))]
lr[, sig := fifelse(bh_q <= 0.05, "BH q <= 0.05", fifelse(wilcox_p <= 0.06, "Nominal p <= 0.06", "NS"))]
p6b <- ggplot(lr, aes(x = diff_PNP_minus_CTRL, y = pair, fill = sig)) +
  geom_col(width = 0.68) +
  geom_vline(xintercept = 0, linewidth = 0.4) +
  scale_fill_manual(values = c("BH q <= 0.05" = "#C0392B", "Nominal p <= 0.06" = "#E67E22", "NS" = "grey75")) +
  guides(fill = guide_legend(nrow = 2)) +
  labs(title = "Barrier/Vascular -> Schwann LR Crosstalk", x = "Interaction Score Shift (PNP - CTRL)",
       y = "Ligand (periC/endoC/VSMC) -> Receptor (mySC/damageSC)", fill = NULL) +
  theme_pub() + theme(legend.position = "bottom")

pert <- fread(file.path(PROJ, "results/phase2_strengthening/Virtual_KD_Perturbation_Prioritization.csv"))[1:12]
pert[, gene := factor(gene, levels = rev(gene))]
p6c <- ggplot(pert, aes(x = virtual_1SD_KD_delta_net45, y = gene, fill = role)) +
  geom_col(width = 0.68) +
  geom_vline(xintercept = 0, linewidth = 0.4) +
  scale_fill_manual(values = c("Core45_Regulator" = "#C0392B", "GTEx_Coloc_eGene" = "#2E86C1")) +
  guides(fill = guide_legend(nrow = 2)) +
  labs(title = "In-Silico Virtual KD Prioritization (LOO)", x = "Predicted Net45 Shift per 1-SD Virtual KD",
       y = "Prioritized Candidate Gene", fill = NULL) +
  theme_pub() + theme(legend.position = "bottom")

fig6 <- (p6a | p6b | p6c) + plot_layout(widths = c(1.0, 1.15, 0.95)) + plot_annotation(tag_levels = "A")
save_fig(fig6, "Fig6_Schwann_Trajectory_LR_and_VirtualKD", 13.5, 4.8)
cat("ALL 6 QUARTZ-PDF + PNG FIGURES GENERATED SUCCESSFULLY!\n")
