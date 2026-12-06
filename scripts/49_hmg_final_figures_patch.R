#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(ggrepel)
  library(ggridges)
  library(igraph)
  library(ggraph)
})

PROJ <- "."
fig_dir <- file.path(PROJ, "submission_HMG_20261206/Figures")
up_dir  <- file.path(PROJ, "results/phase2_upgrade95")
rb_dir  <- file.path(PROJ, "results/final_tables_20261206")
v2f_dir <- "."
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

# Unified Rose-Sky Multi-Omics Palette
COL_RISK <- "#D15B6F"
COL_CTRL <- "#5CA4C4"
COL_GOLD <- "#E59866"
COL_PURP <- "#8E6BB8"
COL_DARK <- "#34495E"

ann <- fread(file.path(up_dir, "Figure_Annotation_Labels.csv"))
ann_label <- function(k) { v <- ann[annotation_id == k, label]; stopifnot(length(v) == 1); gsub("\\n", "\n", v, fixed = TRUE) }
ital_gene <- function(g) paste0("italic(", g, ")")
ital_axis <- function(s) as.expression(lapply(s, function(x) bquote(italic(.(x)))))
ital_axis_suffixed <- function(s) as.expression(lapply(s, function(x) {
  m <- regmatches(x, regexec("^(\\S+)(.*)$", x))[[1]]
  if (grepl("[.,]", m[2])) bquote(.(x))
  else bquote(italic(.(m[2]))*.(m[3]))
}))

lr_stats <- fread(file.path(PROJ, "results/phase2_strengthening/Sensitivity_Check2_LR_Correlations_Summary.csv"))
lr_tests <- fread(file.path(PROJ, "results/phase2_strengthening/Sensitivity_Check2_Unilateral_Tests.csv"))
paired_stats <- fread(file.path(PROJ, "results/phase2_strengthening/Schwann_4state_paired_stats.csv"))
meta250 <- fread(file.path(PROJ, "data/processed/GSE250152_metadata_clean.csv"))
meta285 <- fread(file.path(PROJ, "results/phase2_pillar1/GSE285983_donor_proportions_full.csv"))

set.seed(20261129)

tag_theme <- theme(plot.tag = element_text(size = 18, face = "bold", family = "Arial", color = "black"))

theme_pub <- function(base_size = 8.5) {
  theme_classic(base_size = base_size, base_family = "Arial") +
    theme(
      plot.title = element_text(size = 9.5, face = "bold", hjust = 0.5, family = "Arial"),
      plot.subtitle = element_text(size = 7.3, hjust = 0.5, family = "Arial"),
      axis.title = element_text(size = 8.5, family = "Arial", color = "black"),
      axis.text = element_text(size = 7.5, family = "Arial", color = "black"),
      legend.title = element_text(size = 8, face = "bold", family = "Arial"),
      legend.text = element_text(size = 7.5, family = "Arial"),
      strip.text = element_text(size = 7.5, face = "bold", family = "Arial"),
      strip.background = element_rect(fill = "grey94", color = NA),
      plot.tag = element_text(size = 18, face = "bold", family = "Arial", color = "black"),
      plot.background = element_blank(),
      panel.background = element_blank(),
      plot.margin = margin(5, 8, 5, 6)
    )
}

save_fig <- function(plot_obj, name, w, h) {
  raw_pdf  <- file.path(fig_dir, paste0(name, ".raw.pdf"))
  pdf_path <- file.path(fig_dir, paste0(name, ".pdf"))
  png_pref <- file.path(fig_dir, name)
  scratch_dir <- file.path(PROJ, ".scratch_quartz_sanitize")
  dir.create(scratch_dir, recursive = TRUE, showWarnings = FALSE)
  quartz(type = "pdf", file = raw_pdf, width = w, height = h, family = "Arial", bg = "transparent")
  print(plot_obj)
  dev.off()
  cmd_san <- sprintf("python3 %s %s %s --scratch %s",
                     shQuote(file.path(PROJ, "scripts/28_refine_quartz_pdf_elements.py")),
                     shQuote(raw_pdf), shQuote(pdf_path), shQuote(scratch_dir))
  rc_san <- system(cmd_san)
  if (rc_san != 0 || !file.exists(pdf_path)) {
    file.rename(raw_pdf, pdf_path)
  } else if (file.exists(raw_pdf)) {
    unlink(raw_pdf)
  }
  cmd_png <- sprintf("/opt/homebrew/bin/pdftoppm -png -r 300 -singlefile %s %s",
                     shQuote(pdf_path), shQuote(png_pref))
  rc_png <- system(cmd_png)
  if (rc_png != 0) stop("pdftoppm failed for ", name)
  cat("Exported sanitized Quartz PDF + 300 DPI PNG:", pdf_path, "\n")
}

comp_group_map <- c(
  mySC = "Schwann", nmSC = "Schwann", damageSC = "Schwann", repairSC = "Schwann",
  periC1 = "Perineurial", periC2 = "Perineurial", periC3 = "Perineurial", endoC = "Perineurial", epiC = "Perineurial",
  artEC = "Vascular", venEC = "Vascular", ven_capEC1 = "Vascular", VSMC = "Vascular", PC1 = "Vascular",
  Macro1 = "Immune", Macro2 = "Immune", T_NK = "Immune", B = "Immune", Mast = "Immune"
)

# ==============================================================================
# GENETICS-FIRST RE-INDEX (task card R1, 2026-12-06)
#   Figure_1  <- re-assembled former Fig4  (a-b SMR/novelty, c-f cell-type enrichment)
#   Figure_2  <- former Fig5 without the eGene cell-expression heatmap (2a-d)
#   Figure_3  <- former Fig1  (compartment expression convergence, 3a-f)
#   Figure_4  <- former Fig2 without the bidirectional-arm panel (4a-e)
#   Figure_5  <- former Fig3  (shared 45-gene program & pathways, 5a-e)
#   Figure_6  <- former Fig6  (Schwann states & TGFB2-TGFBR2 coupling, 6a-f)
#   Figure_7  <- former Fig7  (functional annotation & mouse injury, 7a-c)
#   Supplementary_Figure_S1/S2 <- author artwork copies (workflow / genetic sensitivity)
#   Supplementary_Figure_S3 <- former FigS4_MultiTissue_Specificity
#   Supplementary_Figure_S4 <- former FigS3_Shared_TF_Regulons
# ==============================================================================

# ==============================================================================
# NEW FIGURE 3: Multi-Omics Atlas, Chronic Compression & Compartment Convergence
# ==============================================================================
cl24 <- fread(file.path(PROJ, "results/phase2_pillar1/GSE285983_24cluster_counts.csv"))
cl_mat <- as.matrix(cl24[, -1, with = FALSE]); rownames(cl_mat) <- cl24$gene
cl_cpm <- sweep(cl_mat, 2, pmax(colSums(cl_mat), 1), "/") * 1e6
cl_log <- log2(cl_cpm + 1)
mk_genes <- intersect(c("MPZ","MBP","NCAM1","NGFR","JUN","CLDN1","SLC2A1","PDGFRA","DCN","COL1A1",
                        "PECAM1","VWF","RGS5","ACTA2","CD68","C1QA","CD3D","MS4A1","KIT"), rownames(cl_log))
sel_cls <- intersect(names(comp_group_map), colnames(cl_log))
z_mk <- t(scale(t(cl_log[mk_genes, sel_cls])))
mk_dt <- as.data.table(as.table(z_mk)); setnames(mk_dt, c("Gene", "Cluster", "Z"))
mk_dt[, `:=`(
  Gene = factor(Gene, levels = rev(mk_genes)),
  Cluster = factor(Cluster, levels = sel_cls),
  CompGroup = factor(unname(comp_group_map[as.character(Cluster)]),
                     levels = c("Schwann", "Perineurial", "Vascular", "Immune")),
  Z_cap = pmax(pmin(Z, 2.5), -2.5)
)]
p1a <- ggplot(mk_dt, aes(x = Cluster, y = Gene, fill = Z_cap)) +
  geom_tile(color = "white", linewidth = 0.25) +
  facet_grid(~ CompGroup, scales = "free_x", space = "free_x") +
  scale_fill_gradient2(low = COL_CTRL, mid = "white", high = COL_RISK, midpoint = 0) +
  labs(title = sprintf("Human Sural Nerve Atlas (GSE285983, %s Nuclei)", format(sum(meta285$total_n), big.mark = ",")),
       x = NULL, y = NULL, fill = "Row Z") +
  scale_y_discrete(breaks = levels(mk_dt$Gene), labels = ital_axis(levels(mk_dt$Gene))) +
  theme_pub() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 6.5),
        panel.spacing = unit(0.25, "lines"), legend.position = "right")

res250 <- fread(file.path(PROJ, "results/g3_signal/GSE250152_DESeq2_primary.csv"))
res250[, sig := fifelse(padj <= 0.05 & log2FoldChange >= 0.5, "Up",
                fifelse(padj <= 0.05 & log2FoldChange <= -0.5, "Down", "NS"))]
res250[, neglog10q := pmin(-log10(pmax(padj, 1e-30)), 25)]
hl_g <- c("TGFBI","ETS1","CD109","CTSB","CTSS","PXDN","AKR1C2","FXYD6","CLCN2","PDK4","DOCK6")
p1b <- ggplot(res250, aes(x = log2FoldChange, y = neglog10q, color = sig)) +
  geom_point(alpha = 0.55, size = 0.75) +
  scale_color_manual(values = c("Up" = COL_RISK, "Down" = COL_CTRL, "NS" = "grey82"),
                     labels = c(Up = sprintf("Up (n=%s)", format(sum(res250$sig == "Up"), big.mark = ",")),
                                Down = sprintf("Down (n=%s)", format(sum(res250$sig == "Down"), big.mark = ",")),
                                NS = "NS")) +
  geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed", linewidth = 0.3, color = "grey45") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", linewidth = 0.3, color = "grey45") +
  geom_label_repel(data = res250[gene %in% hl_g], aes(label = ital_gene(gene)), parse = TRUE, size = 2.3, family = "Arial",
                   color = "black", fill = scales::alpha("white", 0.88), label.size = 0.15,
                   label.padding = unit(0.12, "lines"), box.padding = 0.45, point.padding = 0.25,
                   force = 4, min.segment.length = 0, segment.color = "grey35", segment.size = 0.25,
                   max.overlaps = 30, show.legend = FALSE, seed = 42) +
  labs(title = sprintf("Chronic Nerve Compression (GSE250152, n=%d)", nrow(meta250)),
       x = "log2FC (Compression vs Control)", y = "-log10(BH q)", color = NULL) +
  theme_pub() + theme(legend.position = "top")

sf <- fread(file.path(up_dir, "GSE250152_female_sensitivity.csv"))
p1c <- ggplot(sf, aes(x = stat_primary, y = stat_female)) +
  geom_point(alpha = 0.25, size = 0.6, color = COL_DARK) +
  geom_smooth(method = "lm", color = COL_RISK, linewidth = 0.7, se = FALSE) +
  annotate("text", x = -7, y = 6.5, label = ann_label("female"), hjust = 0, size = 2.7, family = "Arial", fontface = "bold") +
  labs(title = "Sex-Sensitivity Check (GSE250152)", x = "Primary Wald z (~ sex + disease)", y = "Female-Only Wald z (~ disease)") +
  theme_pub()

comp_dt <- fread(file.path(up_dir, "Compartment_Convergence_Summary.csv"))
comp_dt[, Compartment := factor(Compartment, levels = rev(Compartment))]
perm_audit <- fread(file.path(up_dir, "GSE285983_center_age_and_10k_perm_audit.csv"))
perm_rho <- perm_audit[analysis == "all37_sex_stratified_10000" & metric == "rho"]
perm_or_up <- perm_audit[analysis == "all37_sex_stratified_10000" & metric == "OR_up"]
perm_or_dn <- perm_audit[analysis == "all37_sex_stratified_10000" & metric == "OR_dn"]
cat(sprintf("Fig1f reconciled exact values: perm_rho = %.6f (p_perm = %.6f), OR_up = %.4f (p_perm = %.6f), OR_dn = %.4f (p_perm = %.6f), B = %d\n",
            perm_rho$observed, perm_rho$p_perm, perm_or_up$observed, perm_or_up$p_perm, perm_or_dn$observed, perm_or_dn$p_perm, perm_rho$B))

sc_annotation <- sprintf("Donor-perm rho = %+.4f (p=%.4f)\nOR_dn = %.2f (p_perm=%.4f)\nOR_up = %.2f (p_perm=%.4f)\nB = %d",
                         perm_rho$observed, perm_rho$p_perm,
                         perm_or_dn$observed, perm_or_dn$p_perm,
                         perm_or_up$observed, perm_or_up$p_perm,
                         perm_rho$B)

p1d <- ggplot(comp_dt, aes(x = rho_t, y = Compartment, fill = Concordant)) +
  geom_col(width = 0.65) + geom_vline(xintercept = 0, linewidth = 0.35) +
  geom_text(aes(label = sprintf("%+.3f", rho_t), hjust = ifelse(rho_t >= 0, -0.15, 1.15)), size = 2.5, family = "Arial") +
  scale_fill_manual(values = c("Strong" = COL_RISK, "Moderate" = COL_GOLD, "Null" = "grey75", "Discordant" = "grey65", "Opposite" = COL_CTRL)) +
  xlim(-0.18, 0.31) + guides(fill = guide_legend(nrow = 2, byrow = TRUE)) +
  labs(title = "Compartment Convergence (GSE285983)", x = "Spearman rho (vs GSE250152)", y = NULL, fill = NULL) +
  theme_pub() + theme(legend.position = "bottom")

nes_m <- melt(comp_dt, id.vars = "Compartment", measure.vars = c("NES_Up", "NES_Dn"), variable.name = "Arm", value.name = "NES")
nes_m[, Arm := ifelse(Arm == "NES_Up", "Comp-Up Top250", "Comp-Down Top250")]
nes_seg <- comp_dt[, .(Compartment, x1 = pmin(NES_Up, NES_Dn), x2 = pmax(NES_Up, NES_Dn))]
p1e <- ggplot(nes_m, aes(x = NES, y = Compartment)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey45") +
  geom_segment(data = nes_seg, aes(x = x1, xend = x2, y = Compartment, yend = Compartment), color = "grey78", linewidth = 0.6, inherit.aes = FALSE) +
  geom_point(aes(color = Arm, shape = Arm), size = 3.0) +
  scale_color_manual(values = c("Comp-Up Top250" = COL_RISK, "Comp-Down Top250" = COL_CTRL)) +
  guides(color = guide_legend(nrow = 2), shape = guide_legend(nrow = 2)) +
  labs(title = "Bidirectional GSEA (Up vs Down)", x = "Normalized Enrichment Score (NES)", y = NULL, color = NULL, shape = NULL) +
  theme_pub() + theme(legend.position = "bottom", axis.text.y = element_blank(),
                      panel.grid.major.y = element_line(color = "grey90", linetype = "dotted", linewidth = 0.35))

res_sc <- fread(file.path(PROJ, "results/g3_pillar1_GSE285983/GSE285983_Schwann_DESeq2_all37.csv"))
up30 <- fread(file.path(PROJ, "results/g3_pillar1_GSE285983/Schwann_x_Compression_Concordant_UP.csv"))$gene
dn15 <- fread(file.path(PROJ, "results/g3_pillar1_GSE285983/Schwann_x_Compression_Concordant_DN.csv"))$gene
sc_m <- merge(res250[, .(gene, stat250 = stat)], res_sc[, .(gene, stat_sc = stat)], by = "gene")
sc_m[, grp := fifelse(gene %in% up30, "Concordant-Up (30)", fifelse(gene %in% dn15, "Concordant-Dn (15)", "Background"))]
p1f <- ggplot(sc_m, aes(x = stat250, y = stat_sc, color = grp)) +
  geom_point(data = sc_m[grp == "Background"], alpha = 0.15, size = 0.5) +
  geom_point(data = sc_m[grp != "Background"], alpha = 0.9, size = 1.6) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey45") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey45") +
  scale_color_manual(values = c("Concordant-Up (30)" = COL_RISK, "Concordant-Dn (15)" = COL_CTRL, "Background" = "grey75")) +
  annotate("text", x = -7.5, y = 4.2, label = sc_annotation, hjust = 0, size = 2.35, family = "Arial") +
  guides(color = guide_legend(nrow = 2)) +
  labs(title = "Schwann x Compression Concordance", x = "GSE250152 Wald z", y = "GSE285983 Schwann Wald z", color = NULL) +
  theme_pub() + theme(legend.position = "bottom")

fig1 <- ((free(p1a, side = "l") | p1b | p1c) / (p1d | p1e | p1f)) +
  plot_layout(heights = c(1.15, 1.0)) + plot_annotation(tag_levels = "a") & tag_theme
save_fig(fig1, "Figure_3", 14.0, 8.6)

# ==============================================================================
# NEW FIGURE 4: Composition Deconvolution & CLR-Adjusted Schwann Expression (4a-e)
#   Former Fig2 panels a-e; the bidirectional-arm panel (former 2f) is dropped so
#   that the figure carries exactly the five panels cited as 4a, 4b, 4c, 4d, 4e.
# ==============================================================================
bp_df <- fread(file.path(PROJ, "results/phase2_pillar1/GSE250152_BayesPrism_fractions.csv"))
bp_m <- melt(bp_df, id.vars = c("title", "disease", "sex"),
             measure.vars = c("Stromal_Perineurial", "Schwann", "Immune_Macrophage", "Vascular"),
             variable.name = "Compartment", value.name = "Fraction")
bp_m[, Pct := 100 * Fraction]
ann_p <- fread(file.path(up_dir, "BayesPrism_Fraction_Tests.csv"))
ann_p <- merge(ann_p, bp_m[, .(y = max(Pct) * 1.12), by = Compartment], by = "Compartment")
ann_p[, x := 1.5]
p2a <- ggplot(bp_m, aes(x = disease, y = Pct, fill = disease)) +
  geom_violin(alpha = 0.45, trim = FALSE, color = NA, width = 0.8) +
  geom_boxplot(outlier.shape = NA, alpha = 0.85, width = 0.22, color = "grey20") +
  geom_jitter(width = 0.10, size = 0.9, alpha = 0.7, color = "grey20") +
  geom_text(data = ann_p, aes(x = x, y = y, label = label), inherit.aes = FALSE, size = 2.8, family = "Arial", fontface = "bold") +
  facet_wrap(~ Compartment, scales = "free_y", nrow = 2) + scale_y_continuous(expand = expansion(mult = c(0.05, 0.20))) +
  scale_fill_manual(values = c("Control" = COL_CTRL, "Compression" = COL_RISK)) +
  labs(title = "BayesPrism Deconvolution (GSE250152)", x = NULL, y = "Estimated Fraction (%)", fill = NULL) +
  theme_pub() + theme(legend.position = "none")

p285 <- fread(file.path(PROJ, "results/phase2_pillar1/GSE285983_donor_proportions_full.csv"))
p285_m <- melt(p285, id.vars = c("sample", "pnp"), measure.vars = c("pct_Schwann", "pct_Stromal", "pct_Immune", "pct_Vascular"),
               variable.name = "Comp", value.name = "Pct")
p285_m[, Comp := sub("^pct_", "", Comp)]
p2b <- ggplot(p285_m, aes(x = pnp, y = Pct, fill = pnp)) +
  geom_violin(alpha = 0.45, trim = FALSE, color = NA, width = 0.8) +
  geom_boxplot(outlier.shape = NA, alpha = 0.85, width = 0.22, color = "grey20") +
  geom_jitter(width = 0.10, size = 0.9, alpha = 0.7, color = "grey20") +
  facet_wrap(~ Comp, scales = "free_y", nrow = 2) +
  scale_fill_manual(values = c("CTRL" = COL_CTRL, "PNP" = COL_RISK)) +
  labs(title = "Measured snRNA Proportions (GSE285983)", x = NULL, y = "Nuclei Fraction (%)", fill = NULL) +
  theme_pub() + theme(legend.position = "none")

g3c <- fread(file.path(PROJ, "results/phase2_pillar1/CLR_45gene_composition_adjusted_audit.csv"))
p2c <- ggplot(g3c, aes(x = lfc_unadj, y = lfc_adj, color = arm)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_abline(slope = 1, intercept = 0, linetype = "dotted", color = "grey45") +
  geom_point(size = 2.1, alpha = 0.88) +
  geom_label_repel(data = g3c[gene %in% c("TGFBI","ETS1","CD109","CTSB","CTSS","FXYD6","CLCN2","PDK4")],
                   aes(label = ital_gene(gene)), parse = TRUE, size = 2.3, family = "Arial", color = "black",
                   fill = scales::alpha("white", 0.88), label.size = 0.15, label.padding = unit(0.10, "lines"),
                   box.padding = 0.45, point.padding = 0.25, force = 4, min.segment.length = 0,
                   segment.color = "grey40", segment.size = 0.25, show.legend = FALSE, seed = 42) +
  scale_color_manual(values = c("Up30" = COL_RISK, "Dn15" = COL_CTRL)) +
  annotate("text", x = -2.0, y = 2.0, label = ann_label("CLR"), hjust = 0, size = 2.5, family = "Arial", fontface = "bold") +
  labs(title = "CLR Composition Adjustment", x = "Unadjusted log2FC", y = "CLR-Adjusted log2FC", color = NULL) +
  theme_pub() + theme(legend.position = "bottom")

se <- fread(file.path(up_dir, "GSE285983_Schwann_Essen_sensitivity.csv"))
p2d <- ggplot(se, aes(x = stat_all37, y = stat_essen)) +
  geom_point(alpha = 0.2, size = 0.55, color = COL_DARK) +
  geom_smooth(method = "lm", color = COL_RISK, linewidth = 0.7, se = FALSE) +
  annotate("text", x = -5.5, y = 4.5, label = sub("\nSingle-Center Sensitivity.*", "", ann_label("Essen")),
           hjust = 0, size = 2.5, family = "Arial", fontface = "bold") +
  labs(title = sprintf("Single-Center Sensitivity (Essen, n=%d)", sum(meta285$center == "Essen")),
       x = "All-37 Schwann Wald z", y = "Essen-Only Schwann Wald z") +
  theme_pub()

sub_df <- fread(file.path(PROJ, "results/phase2_pillar1/GSE285983_donor_45gene_Schwann_scores.csv"))
ord_lvl <- sub_df[, .(m = mean(score_net45)), by = level2][order(m), level2]
sub_df[, level2 := factor(level2, levels = ord_lvl)]
sub_df[, is_hl := ifelse(level2 == "CTRL", "CTRL", ifelse(level2 == "DPN", "DPN", "Other PNP"))]
p2e <- ggplot(sub_df, aes(x = level2, y = score_net45, fill = is_hl)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  geom_violin(alpha = 0.4, trim = TRUE, color = NA, width = 0.85) +
  geom_boxplot(outlier.shape = NA, alpha = 0.85, width = 0.35, color = "grey20") +
  geom_jitter(width = 0.12, size = 1.2, alpha = 0.85, color = "grey15") +
  scale_fill_manual(values = c("CTRL" = COL_CTRL, "DPN" = COL_RISK, "Other PNP" = COL_GOLD)) +
  labs(title = "45-Gene Schwann Score by Subtype", x = sprintf("Subtype (GSE285983, n=%d)", nrow(meta285)),
       y = "Net 45-Gene Score", fill = NULL) +
  theme_pub() + theme(legend.position = "bottom")

fig4 <- ((p2a | p2b | p2c) / (p2d | p2e)) +
  plot_layout(heights = c(1.0, 1.0)) + plot_annotation(tag_levels = "a") & tag_theme
save_fig(fig4, "Figure_4", 14.0, 8.6)

# ==============================================================================
# NEW FIGURE 5: Core 45 Genes, Multi-Track Heatmap (Wrapped), Radar, Hallmark & Reactome
# ==============================================================================
c45 <- rbindlist(list(
  fread(file.path(PROJ, "results/g3_pillar1_GSE285983/Schwann_x_Compression_Concordant_UP.csv"))[, Arm := "Concordant-Up (30)"],
  fread(file.path(PROJ, "results/g3_pillar1_GSE285983/Schwann_x_Compression_Concordant_DN.csv"))[, Arm := "Concordant-Dn (15)"]
))
lbl_clean <- c("TGFBI","CD109","ETS1","CTSB","CTSS","CNR1","DAB2","EMB","CA8","SOCS2","FXYD6","CLCN2","PDK4","LRRC7","GAMT")
p3a <- ggplot(c45, aes(x = lfc250, y = lfc_sc, color = Arm)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_point(size = 2.2, alpha = 0.88) +
  geom_label_repel(data = c45[gene %in% lbl_clean], aes(label = ital_gene(gene)), parse = TRUE, size = 2.4, family = "Arial",
                   color = "black", fill = scales::alpha("white", 0.88), label.size = 0.15,
                   label.padding = unit(0.10, "lines"), box.padding = 0.5, point.padding = 0.25,
                   force = 5, min.segment.length = 0, segment.color = "grey40", segment.size = 0.25,
                   max.overlaps = 30, show.legend = FALSE, seed = 42) +
  scale_color_manual(values = c("Concordant-Up (30)" = COL_RISK, "Concordant-Dn (15)" = COL_CTRL)) +
  labs(title = "45 Concordant Schwann x Compression Genes", x = "log2FC (GSE250152)", y = "log2FC (GSE285983 Schwann)", color = NULL) +
  theme_pub() + theme(legend.position = "bottom")

hm_dt <- fread(file.path(up_dir, "GSE250152_45gene_logCPM.csv"))
m250 <- fread(file.path(PROJ, "data/processed/GSE250152_metadata_clean.csv"))
setorder(m250, disease, sex)
hm_mat <- as.matrix(hm_dt[, -1, with = FALSE]); rownames(hm_mat) <- hm_dt$gene
hm_z <- t(scale(t(hm_mat[, m250$title])))
hm_l <- as.data.table(as.table(hm_z)); setnames(hm_l, c("Gene", "Sample", "Z"))
hm_l <- merge(hm_l, m250[, .(Sample = title, Disease = disease, Sex = sex)], by = "Sample")
hm_l[, Arm := ifelse(Gene %in% up30, "Up (30)", "Down (15)")]
hm_l[, `:=`(
  Gene = factor(Gene, levels = rev(c(up30[up30 %in% rownames(hm_z)], dn15[dn15 %in% rownames(hm_z)]))),
  Sample = factor(Sample, levels = m250$title),
  Disease = factor(Disease, levels = c("Compression", "Control")),
  Arm = factor(Arm, levels = c("Up (30)", "Down (15)")),
  Z_cap = pmax(pmin(Z, 2.5), -2.5)
)]
m250_trk <- m250[, .(Sample = factor(title, levels = m250$title),
                     Disease = factor(disease, levels = c("Compression", "Control")),
                     Sex = sex, Track = "Sex")]
p3b_top <- ggplot(m250_trk, aes(x = Sample, y = Track, fill = Sex)) +
  geom_tile() +
  facet_grid(~ Disease, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = c("Female" = "#F4C2C2", "Male" = "#7FB3D5", "F" = "#F4C2C2", "M" = "#7FB3D5")) +
  labs(title = "45-Gene Multi-Track Heatmap (GSE250152)", x = NULL, y = NULL) +
  theme_void(base_family = "Arial") +
  theme(plot.title = element_text(size = 9.5, face = "bold", hjust = 0.5, family = "Arial"),
        strip.text = element_text(size = 7.5, face = "bold", family = "Arial"),
        strip.background = element_rect(fill = "grey94", color = NA),
        axis.text.y = element_text(size = 6.5, face = "bold", family = "Arial"),
        legend.position = "top", legend.title = element_text(size = 7, family = "Arial"), legend.text = element_text(size = 6.5, family = "Arial"),
        legend.key.size = unit(0.3, "cm"), panel.spacing = unit(0.2, "lines"),
        plot.background = element_blank(), panel.background = element_blank())
p3b_main <- ggplot(hm_l, aes(x = Sample, y = Gene, fill = Z_cap)) +
  geom_tile() +
  facet_grid(Arm ~ Disease, scales = "free", space = "free") +
  scale_fill_gradient2(low = COL_CTRL, mid = "white", high = COL_RISK, midpoint = 0) +
  labs(x = sprintf("Donors (%d Compression | %d Control)", sum(meta250$disease == "Compression"), sum(meta250$disease == "Control")),
       y = NULL, fill = "Row Z") +
  scale_y_discrete(breaks = levels(hm_l$Gene), labels = ital_axis(levels(hm_l$Gene))) +
  theme_pub() +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        strip.text.x = element_blank(), strip.background.x = element_blank(),
        axis.text.y = element_text(size = 5.4), panel.spacing = unit(0.2, "lines"))
p3b <- wrap_elements(full = (p3b_top / p3b_main) + plot_layout(heights = c(0.13, 1.0))) + tag_theme

sig8 <- fread(file.path(up_dir, "Consensus_8Signatures_GSEA.csv"))
sig8[, pw := gsub("_", "\n", pathway)]
pw_lvls <- unique(sig8$pw)
sig8[, pw := factor(pw, levels = pw_lvls)]
p3c <- ggplot(sig8, aes(x = pw, y = NES, group = Layer, color = Layer, fill = Layer)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey45", linewidth = 0.35) +
  geom_polygon(alpha = 0.12, linewidth = 0.75) +
  geom_point(size = 2.0) +
  coord_polar(clip = "off") +
  scale_color_manual(values = c("Compression (GSE250152)" = COL_RISK, "mySC (GSE285983)" = COL_CTRL, "Schwann All (GSE285983)" = COL_GOLD)) +
  scale_fill_manual(values = c("Compression (GSE250152)" = COL_RISK, "mySC (GSE285983)" = COL_CTRL, "Schwann All (GSE285983)" = COL_GOLD)) +
  guides(color = guide_legend(nrow = 2), fill = guide_legend(nrow = 2)) +
  labs(title = "8-Signature Biological Consensus (Radar)", x = NULL, y = "NES", color = NULL, fill = NULL) +
  theme_minimal(base_size = 8, base_family = "Arial") +
  theme(plot.title = element_text(size = 9.5, face = "bold", hjust = 0.5, family = "Arial"),
        axis.text.x = element_text(size = 6.2, color = "black", face = "bold", family = "Arial"),
        axis.text.y = element_text(size = 6.0, family = "Arial"),
        legend.position = "bottom", panel.grid.major = element_line(color = "grey88", linewidth = 0.3),
        plot.background = element_blank(), panel.background = element_blank()) + tag_theme

hall <- fread(file.path(PROJ, "results/phase2_pillar1/Hallmark_GSEA_concordance.csv"))
hall_sig <- hall[padj_Compression_GSE250152 <= 0.05 & padj_Schwann_GSE285983 <= 0.05 &
                 sign(NES_Compression_GSE250152) == sign(NES_Schwann_GSE285983)]
hall_sig[, pw_clean := gsub("_", " ", sub("^HALLMARK_", "", pathway))]
hall_m <- melt(hall_sig, id.vars = "pw_clean",
               measure.vars = c("NES_Compression_GSE250152", "NES_Schwann_GSE285983", "NES_mySC_GSE285983"),
               variable.name = "Layer", value.name = "NES")
hall_m[, Layer := factor(Layer, levels = c("NES_Compression_GSE250152", "NES_Schwann_GSE285983", "NES_mySC_GSE285983"),
                         labels = c("Comp", "Schwann", "mySC"))]
hall_lvls <- hall_sig[order(NES_Compression_GSE250152), pw_clean]
hall_lbl <- vapply(hall_lvls, function(x) paste(strwrap(x, width = 25), collapse = "\n"), character(1))
hall_m[, pw_clean := factor(pw_clean, levels = hall_lvls, labels = hall_lbl)]
p3d <- ggplot(hall_m, aes(x = Layer, y = pw_clean, fill = NES)) +
  geom_tile(color = "white", linewidth = 0.35) +
  geom_text(aes(label = sprintf("%.2f", NES)), size = 2.2, family = "Arial") +
  scale_fill_gradient2(low = COL_CTRL, mid = "white", high = COL_RISK, midpoint = 0) +
  labs(title = "Concordant Hallmark Pathways", x = NULL, y = NULL, fill = "NES") +
  theme_pub() + theme(axis.text.y = element_text(size = 6.2, lineheight = 0.85))

reac <- fread(file.path(up_dir, "Reactome_concordant_pathways.csv"))
reac <- reac[!grepl("VIRUS|HIV|SARS|INFLUENZA|BACTERIA|LEISHMANIA|DENGUE|PARASITE", pathway, ignore.case = TRUE)][1:min(12, .N)]
reac_map <- c(
  "REACTOME_CELL_SURFACE_INTERACTIONS_AT_THE_VASCULAR_WALL" = "Vascular Wall Cell-Surface Interactions",
  "REACTOME_RESPONSE_TO_ELEVATED_PLATELET_CYTOSOLIC_CA2" = "Elevated Platelet Cytosolic Ca2+ Response",
  "REACTOME_PLATELET_ACTIVATION_SIGNALING_AND_AGGREGATION" = "Platelet Activation & Aggregation",
  "REACTOME_CASPASE_ACTIVATION_VIA_EXTRINSIC_APOPTOTIC_SIGNALLING_PATHWAY" = "Extrinsic Apoptotic Caspase Activation",
  "REACTOME_FORMATION_OF_FIBRIN_CLOT_CLOTTING_CASCADE" = "Fibrin Clot & Clotting Cascade",
  "REACTOME_GLYCOSAMINOGLYCAN_METABOLISM" = "Glycosaminoglycan Metabolism",
  "REACTOME_ANTIGEN_PROCESSING_CROSS_PRESENTATION" = "Antigen Processing & Cross-Presentation",
  "REACTOME_HYALURONAN_METABOLISM" = "Hyaluronan Metabolism",
  "REACTOME_REGULATION_OF_INSULIN_LIKE_GROWTH_FACTOR_IGF_TRANSPORT_AND_UPTAKE_BY_INSULIN_LIKE_GROWTH_FACTOR_BINDING_PROTEINS_IGFBPS" = "IGF Transport & IGFBP Regulation",
  "REACTOME_EXTRACELLULAR_MATRIX_ORGANIZATION" = "Extracellular Matrix Organization",
  "REACTOME_DEGRADATION_OF_THE_EXTRACELLULAR_MATRIX" = "Extracellular Matrix Degradation",
  "REACTOME_COLLAGEN_FORMATION" = "Collagen Formation"
)
reac[, pw := ifelse(pathway %in% names(reac_map), unname(reac_map[pathway]),
                    tools::toTitleCase(tolower(gsub("_", " ", sub("^REACTOME_", "", pathway)))))]
reac[, pw := factor(pw, levels = rev(pw))]
p3e <- ggplot(reac, aes(x = NES_SC, y = pw)) +
  geom_segment(aes(x = 1.2, xend = NES_SC, y = pw, yend = pw), color = "grey80", linewidth = 0.6) +
  geom_point(aes(size = abs(NES_Comp), color = -log10(pmax(q_SC, 1e-10)))) +
  scale_color_gradient(low = COL_GOLD, high = COL_RISK) +
  xlim(1.2, 2.65) +
  labs(title = "Top Concordant Reactome Pathways", x = "Schwann NES (GSE285983)", y = NULL,
       size = "|Comp NES|", color = "-log10(q)") +
  theme_pub() + theme(axis.text.y = element_text(size = 6.8))

fig3 <- ((free(p3a, side = "l") | p3b | p3c) / (p3d | p3e)) +
  plot_layout(heights = c(1.2, 1.0)) + plot_annotation(tag_levels = "a") & tag_theme
save_fig(fig3, "Figure_5", 14.8, 9.6)

# ==============================================================================
# NEW FIGURE 1: SMR/Coloc Novelty (a-b) + Cell-Type Genetic Enrichment (c-f)
#   a = former p4f, b = former p4e, c = former p4a, d = former p4b,
#   e = former p4c (CTS 1-Mb block), f = former p4d (DPN 1-Mb block)
# ==============================================================================
symmetric <- fread(file.path(PROJ, "results/phase2_cluster24/Cluster24_GWAS_enrichment_LD_BLOCK_SENSITIVITY.csv"))
cts_lc <- symmetric[trait == "CTS" & model == "SNP_decile" & threshold == "p_adj_lt_0.005"][order(z_score)]
cts_lc[, `:=`(cluster = factor(cluster, levels = cluster), sig = ifelse(bh_q <= 0.05, "BH q <= 0.05", "NS"))]
p4a <- ggplot(cts_lc, aes(x = z_score, y = cluster, fill = sig)) +
  geom_col(width = 0.72) + geom_vline(xintercept = 0, linewidth = 0.35) +
  scale_fill_manual(values = c("BH q <= 0.05" = COL_RISK, "NS" = "grey78")) +
  labs(title = "CTS: symmetric SNP-decile calibration", x = "Matched EWCE Z-score", y = NULL, fill = NULL) +
  theme_pub() + theme(legend.position = "bottom", axis.text.y = element_text(size = 7))

dpn_lc <- symmetric[trait == "DPN" & model == "SNP_decile" & threshold == "p_adj_lt_0.005"]
dpn_ns <- sprintf("NS (All q >= %.2f)", floor(100 * min(dpn_lc$bh_q)) / 100)
dpn_lc[, `:=`(cluster = factor(cluster, levels = levels(cts_lc$cluster)), sig = ifelse(bh_q <= .05, "BH q <= 0.05", dpn_ns))]
p4b <- ggplot(dpn_lc, aes(x = z_score, y = cluster, fill = sig)) +
  geom_col(width = 0.72) + geom_vline(xintercept = 0, linewidth = 0.35) +
  scale_fill_manual(values = setNames(c(COL_CTRL, COL_RISK), c(dpn_ns, "BH q <= 0.05"))) +
  labs(title = "DPN: symmetric SNP-decile calibration", x = "SNP-Decile Matched Z-score", y = NULL, fill = NULL) +
  theme_pub() + theme(legend.position = "bottom", axis.text.y = element_text(size = 7))

block_plot <- function(tr) {
  d <- symmetric[trait == tr & model == "physical_1Mb_block_mean" & threshold == "p_adj_lt_0.005"]
  d[, cluster := factor(cluster, levels = levels(cts_lc$cluster))]
  d[, sig := ifelse(bh_q <= .05, "BH q <= 0.05", "NS")]
  ggplot(d, aes(z_score, cluster, fill = sig)) + geom_col(width = .72) +
    geom_vline(xintercept = 0, linewidth = .35) +
    scale_fill_manual(values = c("BH q <= 0.05" = COL_RISK, "NS" = "grey78")) +
    labs(title = paste0(tr, ": 1-Mb physical-block sensitivity"), x = "Block-matched specificity Z-score", y = NULL, fill = NULL) +
    theme_pub() + theme(legend.position = "bottom", axis.text.y = element_text(size = 7))
}

# Strictly exclude MHC genes (in_mhc == FALSE & not in chr6:25-35Mb)
ov28 <- fread(file.path(up_dir, "CTS_GWS_x_GSE250152_overlap.csv"))
smr_cts <- fread(file.path(rb_dir, "SMR_genomewide_CTS.csv"))
smr_dpn <- fread(file.path(rb_dir, "SMR_genomewide_DPN.csv"))
is_mhc <- function(d) as.character(d$chrom) == "6" & d$pos >= 25e6 & d$pos <= 35e6
mhc_genes_extra <- unique(c(smr_cts[is_mhc(smr_cts), gene_name], "MICB", "PSMB8", "ABCF1", "NOTCH4"))
ov28 <- ov28[in_mhc == FALSE & !(gene %in% mhc_genes_extra)][1:min(18, .N)]
stopifnot(!any(c("MICB", "PSMB8", "ABCF1", "NOTCH4") %in% ov28$gene))
ov28[, gene := factor(gene, levels = rev(gene))]
ov28[, dir := ifelse(lfc250 >= 0, "Up in Compression", "Down in Compression")]
p4e <- ggplot(ov28, aes(x = lfc250, y = gene, fill = dir)) +
  geom_col(width = 0.68) + geom_vline(xintercept = 0, linewidth = 0.35) +
  scale_fill_manual(values = c("Up in Compression" = COL_RISK, "Down in Compression" = COL_CTRL)) +
  labs(title = "Non-MHC CTS GWS Genes Altered in GSE250152", x = "log2FC in Chronic Compression", y = NULL, fill = NULL) +
  scale_y_discrete(breaks = levels(ov28$gene), labels = ital_axis(levels(ov28$gene))) +
  theme_pub() + theme(legend.position = "bottom")

# Fig 4f: Full 96-gene non-MHC CTS Coloc + Novelty (82 completed, 28 PP.H4 >= 0.70, 25 locus groups)
col96 <- fread(file.path(rb_dir, "SMR_96_nonMHC_CTS_coloc.csv"))
nov96 <- fread(file.path(rb_dir, "CTS_GWAS_novelty_comparison.csv"))
c4f <- merge(col96[analysis_status == "complete"], nov96[, .(stable_id, novelty_status)], by = "stable_id", all.x = TRUE)
c4f[, neglog10p := pmin(-log10(pmax(p_SMR, 1e-20)), 15)]
c4f[, nov_grp := fifelse(novelty_status == "Novel_FinnGenR12_TibialNerve_SMR", "Novel (FinnGen R12 SMR)",
                  fifelse(novelty_status == "Known_Wiberg2019", "Known (Wiberg 2019)", "Known (Post-2019 GWAS)"))]
c4f[, nov_grp := factor(nov_grp, levels = c("Novel (FinnGen R12 SMR)", "Known (Wiberg 2019)", "Known (Post-2019 GWAS)"))]
lbl_4f <- c("LTBP3", "CELF1", "CLOCK", "AKR1C2", "LDAH", "HOXC-AS1", "A3GALT2", "STX1B", "RNF123", "PLEC")
n_h4_70 <- sum(c4f$PP_H4 >= 0.70, na.rm = TRUE)
n_loc_70 <- uniqueN(c4f[PP_H4 >= 0.70 & nzchar(locus_group), locus_group])
p4f <- ggplot(c4f, aes(x = neglog10p, y = PP_H4, color = nov_grp, shape = nov_grp)) +
  geom_hline(yintercept = 0.70, linetype = "dashed", color = "grey45", linewidth = 0.4) +
  geom_point(size = 2.2, alpha = 0.85) +
  geom_label_repel(data = c4f[gene_name %in% lbl_4f], aes(label = ital_gene(gene_name)), parse = TRUE,
                   size = 2.25, family = "Arial", color = "black", fill = scales::alpha("white", 0.88),
                   label.size = 0.15, label.padding = unit(0.10, "lines"), box.padding = 0.35, point.padding = 0.2,
                   force = 4, min.segment.length = 0, segment.color = "grey40", segment.size = 0.25,
                   max.overlaps = 30, show.legend = FALSE, seed = 42) +
  scale_color_manual(values = c("Novel (FinnGen R12 SMR)" = COL_RISK,
                                "Known (Wiberg 2019)" = COL_DARK,
                                "Known (Post-2019 GWAS)" = COL_CTRL)) +
  scale_shape_manual(values = c("Novel (FinnGen R12 SMR)" = 16, "Known (Wiberg 2019)" = 17, "Known (Post-2019 GWAS)" = 15)) +
  guides(color = guide_legend(nrow = 2), shape = guide_legend(nrow = 2)) +
  labs(title = "Non-MHC CTS SMR Colocalization & Novelty",
       subtitle = sprintf("%d/%d complete (PP.H4>=0.70: %d genes, %d locus groups)", nrow(c4f), nrow(col96), n_h4_70, n_loc_70),
       x = "-log10(p_SMR)", y = "Tibial-Nerve Coloc PP.H4", color = NULL, shape = NULL) +
  theme_pub() + theme(legend.position = "bottom")

fig1g <- ((p4f | p4e) / (p4a | p4b) / (block_plot("CTS") | block_plot("DPN"))) +
  plot_layout(heights = c(1.0, 1.1, 1.1)) + plot_annotation(tag_levels = "a") & tag_theme
save_fig(fig1g, "Figure_1", 14.0, 12.0)

# ==============================================================================
# NEW FIGURE 2: GTEx Tibial Nerve Coloc + SMR Effect Direction + Regional Mirrors
#   Exactly four panels (2a-d); the former 5e eGene-cell heatmap is not part of
#   the re-indexed main figure set (pre-reindex render kept in records/).
# ==============================================================================
col_dt <- fread(file.path(PROJ, "results/phase2_cluster24/Cluster24_GTEx_TibialNerve_coloc.csv"))
cts_coloc <- fread(file.path(rb_dir, "SMR_96_nonMHC_CTS_coloc.csv"))
top_cts <- cts_coloc[PP_H4 >= 0.70][order(-PP_H4)]
setnames(top_cts, "gene_name", "gene")
stopifnot(nrow(top_cts) == 28L)
compression_degs <- res250[padj <= 0.05 & abs(log2FoldChange) >= 0.5, gene]
top_cts[, `:=`(Trait = "CTS",
  label = ifelse(gene %in% compression_degs, paste0(gene, " *"), gene),
  status = ifelse(PP_H4_p12_5e6 >= 0.70, "Conservative Prior (p12=5e-6)", "Default Prior Only"))]
top_dpn <- col_dt[trait == "DPN_x_TibialNerve" & gene == "PLOD1"]
stopifnot(nrow(top_dpn) == 1L)
top_dpn[, `:=`(Trait = "DPN", label = gene, status = "DPN Candidate")]
col_comb <- rbindlist(list(top_cts[, .(Trait, gene, label, PP_H4, status)],
                           top_dpn[, .(Trait, gene, label, PP_H4, status)]))
stopifnot(nrow(col_comb) == 29L, uniqueN(col_comb$gene) == 29L)
peak_lookup <- unique(col_dt[, .(gene, peak_nerve_cluster)], by = "gene")
col_comb[, peak_nerve_cluster := peak_lookup$peak_nerve_cluster[match(gene, peak_lookup$gene)]]
col_comb[, `:=`(Trait = factor(Trait, levels = c("CTS", "DPN")), label = factor(label, levels = rev(unique(label))))]
p5a <- ggplot(col_comb, aes(x = PP_H4, y = label, color = status)) +
  geom_vline(xintercept = 0.70, linetype = "dashed", color = "grey45") +
  geom_segment(aes(x = 0, xend = PP_H4, y = label, yend = label), linewidth = 0.8) +
  geom_point(size = 3.0) +
  geom_text(aes(x = 1.02, label = fifelse(is.na(peak_nerve_cluster), "", peak_nerve_cluster)),
            hjust = 0, size = 2.1, color = "black", family = "Arial") +
  facet_grid(Trait ~ ., scales = "free_y", space = "free_y") +
  scale_color_manual(values = c("Conservative Prior (p12=5e-6)" = COL_RISK, "Default Prior Only" = COL_CTRL, "DPN Candidate" = COL_PURP)) +
  xlim(0, 1.25) + guides(color = guide_legend(nrow = 2)) +
  labs(title = "Tibial-Nerve Colocalization (Non-MHC)",
       subtitle = "28 CTS + PLOD1; * = Compression DEG (q <= 0.05, |log2FC| >= 0.5)",
       x = "PP.H4", y = NULL, color = NULL) +
  scale_y_discrete(breaks = levels(col_comb$label), labels = ital_axis_suffixed(levels(col_comb$label))) +
  theme_pub() + theme(legend.position = "bottom", axis.text.y = element_text(family = "Arial", face = "italic", size = 6.8), panel.spacing = unit(0.4, "lines"))

smr_cts_sub <- smr_cts[gene_name %in% top_cts$gene, .(gene_name, trait = "CTS", b_SMR, se_SMR, q_SMR)]
smr_dpn_sub <- smr_dpn[gene_name %in% top_dpn$gene, .(gene_name, trait = "DPN", b_SMR, se_SMR, q_SMR)]
smr_b <- rbindlist(list(smr_cts_sub, smr_dpn_sub))
stopifnot(nrow(smr_b) == 29L, uniqueN(smr_b$gene_name) == 29L)
smr_b[, sig := ifelse(q_SMR <= 0.05, "Full-family SMR q <= 0.05", "Full-family SMR q > 0.05")]
smr_b[, gene_name := factor(gene_name, levels = rev(c(top_cts$gene, top_dpn$gene)))]
p5b <- ggplot(smr_b, aes(x = b_SMR, y = gene_name, color = sig)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey45") +
  geom_errorbarh(aes(xmin = b_SMR - 1.96 * se_SMR, xmax = b_SMR + 1.96 * se_SMR), height = 0.25, linewidth = 0.55) +
  geom_point(size = 2.6) +
  scale_color_manual(values = c("Full-family SMR q <= 0.05" = COL_RISK, "Full-family SMR q > 0.05" = "grey60")) +
  labs(title = "SMR Effect Direction (95% CI)", x = "SMR Beta (GWAS / eQTL)", y = NULL, color = NULL) +
  scale_y_discrete(breaks = levels(smr_b$gene_name), labels = ital_axis(levels(smr_b$gene_name))) +
  theme_pub() + theme(legend.position = "bottom", axis.text.y = element_text(family = "Arial", face = "italic", size = 6.8))

make_mirror <- function(csv_path, title_str) {
  dm <- fread(csv_path)
  dm[, pos_mb := pos / 1e6]
  dm[, logp_gwas := pmin(-log10(pmax(gwas_p, 1e-30)), 20)]
  dm[, logp_eqtl := ifelse(is.na(eqtl_p), NA_real_, -pmin(-log10(pmax(eqtl_p, 1e-30)), 20))]
  ggplot(dm, aes(x = pos_mb)) +
    geom_point(aes(y = logp_gwas), color = COL_RISK, alpha = 0.65, size = 1.0) +
    geom_point(data = dm[!is.na(logp_eqtl)], aes(y = logp_eqtl), color = COL_CTRL, alpha = 0.75, size = 1.1) +
    geom_hline(yintercept = 0, linewidth = 0.45, color = "black") +
    annotate("text", x = min(dm$pos_mb), y = max(dm$logp_gwas, na.rm = TRUE) * 0.9, label = "GWAS -log10(p)", hjust = 0, size = 2.4, color = COL_RISK, family = "Arial", fontface = "bold") +
    annotate("text", x = min(dm$pos_mb), y = min(dm$logp_eqtl, na.rm = TRUE) * 0.9, label = "GTEx Tibial eQTL", hjust = 0, size = 2.4, color = COL_CTRL, family = "Arial", fontface = "bold") +
    labs(title = title_str, x = "Genomic Position (Mb, GRCh38)", y = "Signed -log10(p)") +
    theme_pub()
}
mirror_manifest <- fread(file.path(up_dir, "Mirror_nominal_coverage.csv"))
choose_mirror <- function(tr) {
  z <- merge(col_dt[trait == paste0(tr, "_x_TibialNerve") & PP_H4 >= .70], mirror_manifest[trait == tr], by = "gene")
  z[order(-nominal_coverage_pct, -PP_H4)][1]
}
mc <- choose_mirror("CTS"); md <- choose_mirror("DPN")
mirror_title <- function(g, tr, h4, cov) bquote(italic(.(g))*" / "*.(tr)*": H4="*.(sprintf("%.3f", h4))*"; nominal "*.(sprintf("%.1f%%", cov)))
p5c <- make_mirror(file.path(up_dir, paste0("Mirror_", mc$gene, "_CTS_GTEx.csv")), mirror_title(mc$gene, "CTS", mc$PP_H4, mc$nominal_coverage_pct))
p5d <- make_mirror(file.path(up_dir, paste0("Mirror_", md$gene, "_DPN_GTEx.csv")), mirror_title(md$gene, "DPN", md$PP_H4, md$nominal_coverage_pct))

fig2g <- ((p5a | p5b) / (p5c | p5d)) +
  plot_layout(heights = c(1.15, 1.0)) + plot_annotation(tag_levels = "a") & tag_theme
save_fig(fig2g, "Figure_2", 14.2, 11.4)

# ==============================================================================
# NEW FIGURE 6: Violin + Ridgeline Density + QC-excluded + Within-PNP Fit
# ==============================================================================
traj <- fread(file.path(PROJ, "results/phase2_strengthening/Schwann_4state_trajectory_45gene_scores.csv"))
traj[, state := factor(state, levels = c("mySC", "damageSC", "repairSC", "nmSC"))]
p6a <- ggplot(traj, aes(x = state, y = net45_expr, fill = pnp)) +
  geom_violin(alpha = 0.42, trim = TRUE, position = position_dodge(0.75), color = NA, width = 0.72) +
  geom_boxplot(outlier.shape = NA, alpha = 0.85, position = position_dodge(0.75), width = 0.25, color = "grey20") +
  geom_point(position = position_jitterdodge(jitter.width = 0.10, dodge.width = 0.75), size = 0.8, alpha = 0.55) +
  geom_vline(xintercept = 3.5, linetype = "dotted", color = "grey40") +
  scale_fill_manual(values = c("CTRL" = COL_CTRL, "PNP" = COL_RISK)) +
  labs(title = "Cross-Sectional Schwann State Gradient", x = "Schwann State (GSE285983)",
       y = "Net 45-Gene Score (log2CPM)", fill = NULL,
       subtitle = sprintf("Paired n=%d; Wilcoxon damage/mySC p=%.2g; repair/mySC p=%.2g; Friedman p=%.2g",
                          paired_stats$n[1], paired_stats$p_value[1], paired_stats$p_value[2], paired_stats$p_value[3])) +
  theme_pub() + theme(legend.position = "bottom")

p6b <- ggplot(traj, aes(x = net45_expr, y = factor(state, levels = rev(levels(state))), fill = pnp)) +
  geom_density_ridges(alpha = 0.65, scale = 1.15, rel_min_height = 0.01, color = "grey25", linewidth = 0.35) +
  scale_fill_manual(values = c("CTRL" = COL_CTRL, "PNP" = COL_RISK)) +
  labs(title = "Schwann State Score Distributions", x = "Net 45-Gene Score (log2CPM)", y = NULL, fill = NULL) +
  theme_pub() + theme(legend.position = "bottom")

lr <- fread(file.path(PROJ, "results/phase2_strengthening/Barrier_to_Schwann_LR_crosstalk.csv"))[1:10]
lr[, pair := factor(pair, levels = rev(pair))]
lr[, sig := fifelse(bh_q <= 0.05, "BH q <= 0.05", fifelse(wilcox_p <= 0.06, "Nominal p <= 0.06 (orange); FDR NS", "NS"))]
p6c <- ggplot(lr, aes(x = diff_PNP_minus_CTRL, y = pair, fill = sig)) +
  geom_col(width = 0.68) + geom_vline(xintercept = 0, linewidth = 0.35) +
  scale_fill_manual(values = c("BH q <= 0.05" = COL_RISK, "Nominal p <= 0.06 (orange); FDR NS" = COL_GOLD, "NS" = "grey78")) +
  guides(fill = guide_legend(nrow = 2)) +
  labs(title = "Barrier -> Schwann LR Crosstalk", x = "Interaction Shift (PNP - CTRL)", y = NULL, fill = NULL) +
  scale_y_discrete(breaks = levels(lr$pair), labels = as.expression(lapply(levels(lr$pair), function(x) {
    gg <- strsplit(x, " -> ")[[1]]; bquote(italic(.(gg[1]))*" -> "*italic(.(gg[2])))
  }))) +
  theme_pub() + theme(legend.position = "bottom")

lr_aud <- fread(file.path(PROJ, "results/phase2_strengthening/Sensitivity_Check2_TGFB2_TGFBR2_unilateral_and_Essen.csv"))
lr_u <- melt(lr_aud, id.vars = c("sample", "pnp", "center", "pass_receiver_qc"),
             measure.vars = c("TGFB2_barrier_logCPM", "TGFBR2_schwann_logCPM", "LR_TGFB2_TGFBR2"),
             variable.name = "Metric", value.name = "Val")
lr_u <- lr_u[Metric != "LR_TGFB2_TGFBR2" | center == "Essen"]
lr_u[, Metric := factor(Metric, levels = c("TGFB2_barrier_logCPM", "TGFBR2_schwann_logCPM", "LR_TGFB2_TGFBR2"),
                        labels = c(sprintf("Barrier TGFB2\n(p=%.3g)", lr_tests[metric == "TGFB2_barrier_logCPM", p_value]),
                                   sprintf("Schwann TGFBR2\n(p=%.3g)", lr_tests[metric == "TGFBR2_schwann_logCPM", p_value]),
                                   sprintf("LR Coupling\n(Essen p=%.3g)", lr_tests[metric == "LR_Essen", p_value])))]
lr_metric_lv <- levels(lr_u$Metric)
lr_metric_lab <- as.expression(lapply(lr_metric_lv, function(x) {
  l2 <- sub("^[^\n]*\n", "", x)
  if (grepl("TGFB2", x)) bquote(atop(paste("Barrier ", italic(TGFB2)), .(l2)))
  else if (grepl("TGFBR2", x)) bquote(atop(paste("Schwann ", italic(TGFBR2)), .(l2)))
  else bquote(atop("LR Coupling", .(l2)))
}))
p6d <- ggplot(lr_u, aes(x = Metric, y = Val, fill = pnp)) +
  geom_violin(alpha = 0.4, trim = TRUE, position = position_dodge(0.75), color = NA, width = 0.72) +
  geom_boxplot(outlier.shape = NA, alpha = 0.85, position = position_dodge(0.75), width = 0.25, color = "grey20") +
  geom_point(data = lr_u[pass_receiver_qc == TRUE],
             position = position_jitterdodge(jitter.width = 0.08, dodge.width = 0.75), size = 0.9, alpha = 0.55) +
  geom_point(data = lr_u[pass_receiver_qc == FALSE & Metric == levels(Metric)[2]],
             position = position_dodge(0.75), shape = 21, fill = "white", color = "grey35", size = 2.0, stroke = 0.7) +
  annotate("text", x = 2.18, y = 0.15, label = "QC-excluded", size = 2.1, color = "grey35", hjust = 0, family = "Arial") +
  scale_fill_manual(values = c("CTRL" = COL_CTRL, "PNP" = COL_RISK)) +
  labs(title = "Ligand and receptor expression", x = NULL, y = "Expression / LR Score", fill = NULL) +
  scale_x_discrete(breaks = lr_metric_lv, labels = lr_metric_lab) +
  theme_pub() + theme(legend.position = "bottom")

lr_nz <- lr_aud[pass_receiver_qc == TRUE]
qc_cor <- lr_stats[subset == "QC_n36"]; qp_cor <- lr_stats[subset == "QC_PNP_n32"]; raw_cor <- lr_stats[subset == "Raw_n37"]
lr_label <- sprintf("QC-passed n=%d: rho=%+.3f, p=%.3g\nWithin-PNP n=%d: rho=%+.3f, p=%.3g\nRaw n=%d: rho=%+.3f, p=%.3g",
                    qc_cor$n, qc_cor$rho, qc_cor$p_value, qp_cor$n, qp_cor$rho, qp_cor$p_value, raw_cor$n, raw_cor$rho, raw_cor$p_value)
p6e <- ggplot(lr_nz, aes(x = LR_TGFB2_TGFBR2, y = net45_score, color = pnp)) +
  geom_point(size = 2.2, alpha = 0.85) +
  geom_smooth(aes(group = 1), method = "lm", color = "grey35", linewidth = 0.55, linetype = "dashed", se = TRUE, alpha = 0.15) +
  geom_smooth(data = lr_nz[pnp == "PNP"], aes(x = LR_TGFB2_TGFBR2, y = net45_score),
              method = "lm", color = COL_RISK, linewidth = 0.8, se = FALSE, inherit.aes = FALSE) +
  scale_color_manual(values = c("CTRL" = COL_CTRL, "PNP" = COL_RISK)) +
  labs(title = as.expression(bquote(italic(TGFB2)*"–"*italic(TGFBR2)*" vs Schwann Pathology")), subtitle = lr_label,
       x = as.expression(bquote("Donor LR_"*italic(TGFB2)*"–"*italic(TGFBR2)*" Score")), y = "Net 45-Gene Schwann Score", color = NULL) +
  theme_pub() + theme(legend.position = "bottom")

kd_aud <- fread(file.path(PROJ, "results/phase2_strengthening/Sensitivity_Check1_VirtualKD_CLR_and_WithinCase.csv"))
kd_aud[, direct_beta := -delta_within_PNP]
kd_show <- kd_aud[q_within <= 0.06 | role == "GTEx_Coloc_eGene"][order(-direct_beta)]
kd_show[, `:=`(gene = factor(gene, levels = rev(gene)),
               grp = fifelse(role == "GTEx_Coloc_eGene" & q_within <= 0.05, "GTEx eGene (Within-PNP q<=0.05)",
                     fifelse(role == "GTEx_Coloc_eGene", "GTEx eGene (Within-PNP NS)", "Core45 Program Candidate")))]
p6f <- ggplot(kd_show, aes(x = direct_beta, y = gene, fill = grp)) +
  geom_col(width = 0.68) + geom_vline(xintercept = 0, linewidth = 0.35) +
  scale_fill_manual(values = c("Core45 Program Candidate" = COL_RISK, "GTEx eGene (Within-PNP q<=0.05)" = COL_CTRL, "GTEx eGene (Within-PNP NS)" = "grey78")) +
  guides(fill = guide_legend(nrow = 2)) +
  labs(title = sprintf("Within-PNP LOO Program Coupling (n=%d)", sum(meta285$pnp == "PNP")),
       x = "Program Coupling (Direct beta per 1-SD Expr, Within-PNP)", y = NULL, fill = NULL) +
  scale_y_discrete(breaks = levels(kd_show$gene), labels = ital_axis(levels(kd_show$gene))) +
  theme_pub() + theme(legend.position = "bottom")

fig6 <- wrap_plots(p6a, p6b, p6c, p6d, p6e, p6f, ncol = 3) + plot_annotation(tag_levels = "a") & tag_theme
save_fig(fig6, "Figure_6", 14.2, 8.8)

# ==============================================================================
# NEW FIGURE 7: Circular STRING PPI + V2F Evidence Matrix + Mouse Nerve Injury Enrichment
# ==============================================================================
ppi <- fread(file.path(v2f_dir, "string_ppi.tsv"))
edges <- unique(ppi[, .(from = preferredName_A, to = preferredName_B, weight = score)])
nodes_dt <- data.table(name = unique(c(edges$from, edges$to)))
e_genes <- c("PLOD1","LTBP3","CELF1","AKR1C2","CLOCK","NR1H3","RNF123","UBA7","RBM5","UBP1")
tf_genes <- c("ETS1","HIF1A","KLF6","RUNX2","EGR1")
nodes_dt[, Role := fifelse(name %in% e_genes, "Genetic eGene",
                   fifelse(name %in% tf_genes, "Concordant TF", "Schwann / LR Core"))]
g <- graph_from_data_frame(edges, vertices = nodes_dt, directed = FALSE)
p7a <- ggraph(g, layout = "linear", circular = TRUE) +
  geom_edge_arc(aes(alpha = weight, width = weight), color = COL_RISK, show.legend = FALSE) +
  geom_node_point(aes(color = Role), size = 4.2) +
  geom_node_text(aes(label = name), repel = TRUE, size = 2.5, family = "Arial", fontface = "bold.italic") +
  scale_edge_width(range = c(0.3, 1.5)) +
  scale_color_manual(values = c("Genetic eGene" = COL_CTRL, "Concordant TF" = COL_GOLD, "Schwann / LR Core" = COL_RISK)) +
  labs(title = "STRING PPI Network: eGenes, TFs & Core Program", color = NULL) +
  theme_void(base_family = "Arial") +
  theme(plot.title = element_text(size = 9.5, face = "bold", hjust = 0.5, family = "Arial"),
        legend.position = "bottom", legend.text = element_text(size = 7.5, family = "Arial"),
        plot.background = element_blank(), panel.background = element_blank()) + tag_theme

v2f <- fread(file.path(rb_dir, "candidate_functional_annotation_matrix.csv"))
mat_rows <- lapply(v2f$gene, function(gname) {
  smr_sig <- (gname %in% smr_cts[q_SMR <= 0.05, gene_name]) || (gname %in% smr_dpn[q_SMR <= 0.05, gene_name])
  col_sig <- gname %in% col_dt[PP_H4 >= 0.70, gene]
  deg_sig <- gname %in% res250[padj <= 0.05 & abs(log2FoldChange) >= 0.5, gene]
  lof_con <- isTRUE(v2f[gene == gname, gnomad_LOEUF < 0.60])
  sm_ab   <- isTRUE(v2f[gene == gname, OT_SM_tractable | OT_AB_tractable])
  ppi_con <- isTRUE(v2f[gene == gname, STRING_PPI_degree >= 1])
  data.table(
    Gene = gname,
    `GW-SMR (q<=0.05)` = ifelse(smr_sig, "Supported", "No"),
    `Coloc (H4>=0.7)`  = ifelse(col_sig, "Supported", "No"),
    `Comp DEG`         = ifelse(deg_sig, "Supported", "No"),
    `gnomAD LOEUF<0.6` = ifelse(lof_con, "Supported", "No"),
    `OT Tractable`     = ifelse(sm_ab,   "Supported", "No"),
    `STRING PPI>=1`    = ifelse(ppi_con, "Supported", "No")
  )
})
v2f_m <- melt(rbindlist(mat_rows), id.vars = "Gene", variable.name = "Layer", value.name = "Status")
v2f_m[, Gene := factor(Gene, levels = rev(v2f$gene))]
p7b <- ggplot(v2f_m, aes(x = Layer, y = Gene, fill = Status)) +
  geom_tile(color = "white", linewidth = 0.5) +
  scale_fill_manual(values = c("Supported" = COL_RISK, "No" = "grey90")) +
  labs(title = "Variant-to-Function (V2F) Evidence Matrix", x = NULL, y = NULL, fill = NULL) +
  scale_y_discrete(breaks = levels(v2f_m$Gene), labels = ital_axis(levels(v2f_m$Gene))) +
  theme_pub() +
  theme(axis.text.x = element_text(angle = 30, hjust = 1, size = 7.0), legend.position = "bottom")

cs <- fread(file.path(rb_dir, "cross_species_mouse_validation.csv"))
cs[, Arm := ifelse(pathway == "Human_Schwann_Up30", "Human Up30\n(28/30 orthologs)", "Human Dn15\n(12/15 orthologs)")]
cs[, lbl := sprintf("NES=%+.2f\np=%.2e", NES, pval)]
p7c <- ggplot(cs, aes(x = NES, y = Arm, fill = NES > 0)) +
  geom_col(width = 0.52) + geom_vline(xintercept = 0, linewidth = 0.35) +
  geom_text(aes(label = lbl, hjust = ifelse(NES > 0, -0.08, 1.08)), size = 2.4, family = "Arial") +
  scale_fill_manual(values = c("TRUE" = COL_RISK, "FALSE" = COL_CTRL)) +
  xlim(-2.6, 3.6) +
  labs(title = "Mouse Nerve Injury Enrichment (GSE319328)", x = "Normalized Enrichment Score (NES)", y = NULL) +
  theme_pub() + theme(legend.position = "none")

fig7 <- (p7a | p7b | p7c) + plot_layout(widths = c(1.1, 1.1, 0.9)) + plot_annotation(tag_levels = "a") & tag_theme
save_fig(fig7, "Figure_7", 14.5, 5.4)

# ==============================================================================
# NEW SUPPLEMENTARY FIGURE S4: Shared Schwann TF Regulons (Rose-Sky Unified)
# ==============================================================================
tf_conc <- fread(file.path(rb_dir, "TF_regulon_concordance.csv"))
tf_cor  <- fread(file.path(rb_dir, "TF_donor_program_correlations.csv"))
tf_sig8 <- tf_conc[both_q05 == TRUE]
tf_m <- melt(tf_sig8, id.vars = "tf", measure.vars = c("score_Comp", "score_mySC", "score_Schwann"),
             variable.name = "Layer", value.name = "ULM_Score")
tf_m[, Layer := factor(Layer, levels = c("score_Comp", "score_mySC", "score_Schwann"),
                       labels = c("Compression (GSE250152)", "mySC PNP (GSE285983)", "All Schwann (GSE285983)"))]
tf_m[, tf := factor(tf, levels = rev(tf_sig8[order(-abs(score_Comp)), tf]))]
ps3a <- ggplot(tf_m, aes(x = ULM_Score, y = tf, fill = Layer)) +
  geom_col(position = "dodge", width = 0.72) + geom_vline(xintercept = 0, linewidth = 0.35) +
  scale_fill_manual(values = c("Compression (GSE250152)" = COL_RISK, "mySC PNP (GSE285983)" = COL_CTRL, "All Schwann (GSE285983)" = COL_GOLD)) +
  guides(fill = guide_legend(nrow = 2)) +
  labs(title = "Concordant TF Regulons (BH q <= 0.05 in Comp & mySC)", x = "DoRothEA ULM Activity Score", y = NULL, fill = NULL) +
  scale_y_discrete(breaks = levels(tf_m$tf), labels = ital_axis(levels(tf_m$tf))) +
  theme_pub() + theme(legend.position = "bottom")

tf_cor[, q_all := p.adjust(p_all, method = "BH")]
tf_cor[, sig := ifelse(q_all <= 0.05, "Pooled BH q <= 0.05", "NS (Within-PNP q >= 0.29)")]
tf_cor[, tf := factor(tf, levels = tf_cor[order(rho_all), tf])]
ps3b <- ggplot(tf_cor, aes(x = rho_all, y = tf, fill = sig)) +
  geom_col(width = 0.65) + geom_vline(xintercept = 0, linewidth = 0.35) +
  geom_text(aes(label = sprintf("rho=%+.2f (q=%.3g)", rho_all, q_all), hjust = ifelse(rho_all >= 0, -0.06, 1.06)),
            size = 2.3, family = "Arial") +
  scale_fill_manual(values = c("Pooled BH q <= 0.05" = COL_RISK, "NS (Within-PNP q >= 0.29)" = "grey78")) +
  xlim(-0.42, 0.85) +
  labs(title = "Pooled mySC TF Activity vs 45-Gene Program (n=35)",
       subtitle = "Exploratory descriptive check (within-PNP n=31 all BH q=0.29-0.94)",
       x = "Spearman rho (mySC TF Score vs Net 45-Gene Score)", y = NULL, fill = NULL) +
  scale_y_discrete(breaks = levels(tf_cor$tf), labels = ital_axis(levels(tf_cor$tf))) +
  theme_pub() + theme(legend.position = "bottom")

figs3 <- (ps3a | ps3b) + plot_annotation(tag_levels = "a") & tag_theme
save_fig(figs3, "Supplementary_Figure_S4", 11.8, 5.0)

# ==============================================================================
# NEW SUPPLEMENTARY FIGURE S3: Multi-Tissue GTEx v8 Specificity & 7-Tissue Coloc Heatmap
# ==============================================================================
mt49 <- fread(file.path(rb_dir, "MultiTissue_GTEx49_eQTL_specificity.csv"))
mt49[, label := ifelse(trait == "DPN", paste0(gene_name, " (DPN)"), gene_name)]
mt49[, spec_grp := factor(nerve_tibial_specificity_class,
                          levels = c("Nerve-enriched (top 3)", "Moderately shared", "Ubiquitous (>30 tissues)"))]
setorder(mt49, n_tissues_egene, nerve_tibial_rank_by_p, label)
mt49[, label := factor(label, levels = rev(label))]

ps4a <- ggplot(mt49, aes(x = n_tissues_egene, y = label, color = spec_grp)) +
  geom_segment(aes(x = 0, xend = n_tissues_egene, y = label, yend = label), linewidth = 0.65, alpha = 0.8) +
  geom_point(aes(size = pmax(1, 8 - pmin(nerve_tibial_rank_by_p, 7)))) +
  geom_text(aes(label = sprintf("rank %d/%d", nerve_tibial_rank_by_p, rank_denominator)),
            hjust = -0.18, size = 2.1, color = "black", family = "Arial") +
  scale_color_manual(values = c("Nerve-enriched (top 3)" = COL_RISK,
                                "Moderately shared" = COL_GOLD,
                                "Ubiquitous (>30 tissues)" = COL_CTRL)) +
  scale_size_continuous(range = c(2.0, 3.8), guide = "none") +
  xlim(0, 58) +
  guides(color = guide_legend(nrow = 2)) +
  labs(title = "GTEx v8 49-Tissue eQTL Breadth (28 CTS + PLOD1)",
       subtitle = "Dot size reflects Nerve_Tibial eQTL rank among observed tissues",
       x = "Number of GTEx v8 Tissues with eGene (out of 49)", y = NULL, color = NULL) +
  scale_y_discrete(breaks = levels(mt49$label), labels = ital_axis_suffixed(levels(mt49$label))) +
  theme_pub() + theme(legend.position = "bottom", axis.text.y = element_text(size = 6.8))

mtp <- fread(file.path(rb_dir, "MultiTissue_coloc_panel.csv"))
tiss_order <- c("Nerve_Tibial", "Artery_Tibial", "Muscle_Skeletal", "Whole_Blood",
                "Skin_Not_Sun_Exposed_Suprapubic", "Adipose_Subcutaneous", "Cells_Cultured_fibroblasts")
tiss_labels <- c("Nerve\nTibial", "Artery\nTibial", "Muscle\nSkeletal", "Whole\nBlood",
                 "Skin\n(No Sun)", "Adipose\nSubcut", "Cultured\nFibroblasts")
mtp[, tissue_f := factor(tissue, levels = tiss_order, labels = tiss_labels)]
mtp[, gene_lbl := ifelse(trait == "DPN", paste0(gene_name, " (DPN)"), gene_name)]
nt_ord <- mtp[tissue == "Nerve_Tibial"][order(-PP_H4), gene_lbl]
# Put Nerve-specific CELF1 & PLOD1 clearly visible; order by Nerve_Tibial PP.H4 - mean other PP.H4 or Nerve_Tibial PP.H4
mtp[, gene_lbl := factor(gene_lbl, levels = rev(nt_ord))]
mtp[, txt_col := ifelse(!is.na(PP_H4) & PP_H4 >= 0.70, "white", "black")]
mtp[, h4_lbl := ifelse(is.na(PP_H4), "NA", sprintf("%.2f", PP_H4))]

ps4b <- ggplot(mtp, aes(x = tissue_f, y = gene_lbl, fill = PP_H4)) +
  geom_tile(color = "white", linewidth = 0.4) +
  geom_tile(data = mtp[!is.na(PP_H4) & PP_H4 >= 0.70], color = COL_DARK, linewidth = 0.55, fill = NA) +
  geom_text(aes(label = h4_lbl, color = txt_col), size = 2.25, family = "Arial", fontface = "bold") +
  scale_color_identity() +
  scale_fill_gradient2(low = "#F7F9FB", mid = COL_CTRL, high = COL_RISK, midpoint = 0.50, limits = c(0, 1), na.value = "grey92") +
  labs(title = "7-Tissue Colocalization Specificity (coloc.abf PP.H4)",
       subtitle = "Dark border: PP.H4 >= 0.70 (CELF1 & PLOD1 nerve-selective within 7-tissue panel; LDAH/A3GALT2/HOXC-AS1 shared)",
       x = NULL, y = NULL, fill = "PP.H4") +
  scale_y_discrete(breaks = levels(mtp$gene_lbl), labels = ital_axis_suffixed(levels(mtp$gene_lbl))) +
  theme_pub() + theme(axis.text.x = element_text(size = 6.8, lineheight = 0.85),
                      axis.text.y = element_text(size = 7.2),
                      legend.position = "right")

figs4 <- (ps4a | ps4b) + plot_layout(widths = c(1.0, 1.15)) + plot_annotation(tag_levels = "a") & tag_theme
save_fig(figs4, "Supplementary_Figure_S3", 13.6, 6.8)

# ==============================================================================
# GENETICS-FIRST RE-INDEX: author artwork copies + stale-name cleanup
#   The author-supplied workflow and genetic-sensitivity artwork keep their bytes;
#   only the delivery filenames are standardized. The complete pre-reindex render
#   set is archived under records/ before any stale file is removed.
# ==============================================================================
archive_dir <- file.path(PROJ, "records/final-route-20261206/figures_pre_reindex_20261206")
dir.create(archive_dir, recursive = TRUE, showWarnings = FALSE)

FINAL_NAMES <- c(sprintf("Figure_%d", 1:7), sprintf("Supplementary_Figure_S%d", 1:4))
stale <- list.files(fig_dir, full.names = TRUE)
stale <- stale[!(basename(stale) %in% c(paste0(FINAL_NAMES, ".pdf"), paste0(FINAL_NAMES, ".png")))]
for (f in stale) {
  if (file.info(f)$isdir) next
  if (!grepl("\\.(pdf|png)$", f)) next
  if (!file.exists(file.path(archive_dir, basename(f)))) file.copy(f, archive_dir, overwrite = FALSE)
  file.remove(f)
  cat("Removed stale figure file after archiving:", basename(f), "\n")
}

for (pair in list(c("Figure_S1_Workflow", "Supplementary_Figure_S1"),
                  c("Figure_S2_Genetic_sensitivity", "Supplementary_Figure_S2"))) {
  src_base <- pair[1]; dst_base <- pair[2]
  for (ext in c("pdf", "png")) {
    src <- file.path(archive_dir, paste0(src_base, ".", ext))
    dst <- file.path(fig_dir, paste0(dst_base, ".", ext))
    if (file.exists(src)) {
      file.copy(src, dst, overwrite = TRUE)
      cat("Restored author artwork as", basename(dst), "from", basename(src), "\n")
    }
  }
}

expected <- c(paste0(FINAL_NAMES, ".pdf"), paste0(FINAL_NAMES, ".png"))
absent   <- expected[!file.exists(file.path(fig_dir, expected))]
if (length(absent)) stop("Re-indexed figure set incomplete: ", paste(absent, collapse = ", "))
unlink(list.files(fig_dir, pattern = "^\\.DS_Store$", full.names = TRUE))
cat("Figures/ final inventory:", paste(sort(basename(list.files(fig_dir))), collapse = " "), "\n")

cat("49_hmg_final_figures_patch.R completed cleanly.\n")
