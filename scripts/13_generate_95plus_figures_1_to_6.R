#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(ggrepel)
})

PROJ <- "."
fig_dir <- file.path(PROJ, "results/figures")
up_dir  <- file.path(PROJ, "results/phase2_upgrade95")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

# Numeric labels have exported CSV sources; no manuscript estimates here.
ann <- fread(file.path(up_dir,"Figure_Annotation_Labels.csv"))
ann_label <- function(k) {v<-ann[annotation_id==k,label];stopifnot(length(v)==1);gsub("\\n","\n",v,fixed=TRUE)}

# Human gene/transcript symbols are set in italic Arial; cell states, pathways,
# proteins, traits and numeric annotations stay roman.
ital_gene <- function(g) paste0("italic(", g, ")")  # plotmath strings for parse=TRUE geoms
ital_axis <- function(s) as.expression(lapply(s, function(x) bquote(italic(.(x)))))
ital_axis_suffixed <- function(s) as.expression(lapply(s, function(x) {  # "GENE *", "GENE (locus)", "GENE [non-MHC]"
  m <- regmatches(x, regexec("^(\\S+)(.*)$", x))[[1]]
  if (grepl("[.,]", m[2])) bquote(.(x))  # accession-style tokens (e.g. U91328.19,U91328.21) stay roman
  else bquote(italic(.(m[2]))*.(m[3]))
}))
lr_stats <- fread(file.path(PROJ,"results/phase2_strengthening/Argon_Check2_LR_Correlations_Summary.csv"))
lr_tests <- fread(file.path(PROJ,"results/phase2_strengthening/Argon_Check2_Unilateral_Tests.csv"))
paired_stats <- fread(file.path(PROJ,"results/phase2_strengthening/Schwann_4state_paired_stats.csv"))
meta250 <- fread(file.path(PROJ,"data/processed/GSE250152_metadata_clean.csv"))
meta285 <- fread(file.path(PROJ,"results/phase2_pillar1/GSE285983_donor_proportions_full.csv"))
set.seed(20261129)
theme_pub <- function(base_size = 8.5) {
  theme_classic(base_size = base_size, base_family = "Arial") +
    theme(
      plot.title = element_text(size = 9.5, face = "bold", hjust = 0.5, family = "Arial"),
      axis.title = element_text(size = 8.5, family = "Arial", color = "black"),
      axis.text = element_text(size = 7.5, family = "Arial", color = "black"),
      legend.title = element_text(size = 8, face = "bold", family = "Arial"),
      legend.text = element_text(size = 7.5, family = "Arial"),
      strip.text = element_text(size = 8, face = "bold", family = "Arial"),
      plot.tag = element_text(size = 12, face = "bold", family = "Arial"),
      plot.margin = margin(5, 8, 5, 6)
    )
}

save_fig <- function(plot_obj, name, w, h) {
  if ("--fig5-6" %in% commandArgs(TRUE) && !grepl("^Fig[56]_",name)) return(invisible(NULL))
  pdf_path <- file.path(fig_dir, paste0(name, ".pdf"))
  png_path <- file.path(fig_dir, paste0(name, ".png"))
  quartz(type = "pdf", file = pdf_path, width = w, height = h, family = "Arial")
  print(plot_obj)
  dev.off()
  if (grepl("^Fig[56]_",name)) {
    helper <- readLines("code_support/panel_alignment.R")
    helper <- sub("grDevices::pdf(probe_path, width = width_in, height = height_in, useDingbats = FALSE)",
      'grDevices::quartz(type="pdf", file=probe_path, width=width_in, height=height_in, family="Arial")',helper,fixed=TRUE)
    # Resolve gtable null units against the actual device extent (convertWidth
    # alone returns zero for null units outside their layout viewport).
    at <- grep('x_edges <-',helper,fixed=TRUE)[1]
    helper <- append(helper,c(
      '  nx <- grid::unitType(grob$widths)=="null"; ny <- grid::unitType(grob$heights)=="null"',
      '  wx <- as.numeric(grob$widths[nx]); hy <- as.numeric(grob$heights[ny])',
      '  widths_pt[nx] <- (grid::convertWidth(grid::unit(1,"npc"),"pt",valueOnly=TRUE)-sum(widths_pt[!nx]))*wx/sum(wx)',
      '  heights_pt[ny] <- (grid::convertHeight(grid::unit(1,"npc"),"pt",valueOnly=TRUE)-sum(heights_pt[!ny]))*hy/sum(hy)'),after=at-1)
    eval(parse(text=helper))
    write_patchwork_panel_layout(plot_obj,file.path(fig_dir,paste0(name,".alignment.json")),w,h,
      exemptions=list(list(panels=if(grepl("^Fig5",name)) letters[1:5] else letters[1:6],checks="horizontal-gutter",reason="Mixed categorical gene labels, numeric axes and heatmap color key require different text gutters; equal plot widths and shared edges remain audited.")))
  }
  ggsave(png_path, plot_obj, width = w, height = h, dpi = 600, bg = "white")
  fwrite(data.table(figure=name,pdf=pdf_path,png=png_path,width_in=w,height_in=h,dpi=600L,device="macOS Quartz PDF; Arial",rendered_at=as.character(Sys.time())),file.path(up_dir,"Figure_Exports.csv"),append=file.exists(file.path(up_dir,"Figure_Exports.csv")))
  cat(sprintf("Saved %s (Quartz PDF + 600 DPI PNG, %.1f x %.1f in)\n", name, w, h))
}

# ==============================================================================
# FIGURE 1 (6 panels A-F): Multi-Omics Atlas, Chronic Compression & Compartment Convergence
# ==============================================================================
# A: GSE285983 24-cluster canonical marker dotplot (365,708 human sural nerve nuclei)
cl24 <- fread(file.path(PROJ, "results/phase2_pillar1/GSE285983_24cluster_counts.csv"))
cl_mat <- as.matrix(cl24[, -1, with = FALSE]); rownames(cl_mat) <- cl24$gene
cl_cpm <- sweep(cl_mat, 2, pmax(colSums(cl_mat), 1), "/") * 1e6
cl_log <- log2(cl_cpm + 1)
mk_genes <- intersect(c("MPZ","MBP","NCAM1","NGFR","JUN","CLDN1","SLC2A1","PDGFRA","DCN","COL1A1",
                        "PECAM1","VWF","RGS5","ACTA2","CD68","C1QA","CD3D","MS4A1","KIT"), rownames(cl_log))
sel_cls <- intersect(c("mySC","nmSC","damageSC","repairSC","periC1","periC2","periC3","endoC","epiC",
                       "artEC","venEC","ven_capEC1","VSMC","PC1","Macro1","Macro2","T_NK","B","Mast"), colnames(cl_log))
z_mk <- t(scale(t(cl_log[mk_genes, sel_cls])))
mk_dt <- as.data.table(as.table(z_mk))
setnames(mk_dt, c("Gene", "Cluster", "Z"))
mk_dt[, `:=`(Gene = factor(Gene, levels = rev(mk_genes)), Cluster = factor(Cluster, levels = sel_cls),
             Z_cap = pmax(pmin(Z, 2.5), -2.5))]
p1a <- ggplot(mk_dt, aes(x = Cluster, y = Gene, fill = Z_cap)) +
  geom_tile(color = "white", linewidth = 0.25) +
  scale_fill_gradient2(low = "#2471A3", mid = "white", high = "#B03A2E", midpoint = 0) +
  labs(title = sprintf("Human Sural Nerve Atlas (GSE285983, %s Nuclei)",format(sum(meta285$total_n),big.mark=",")), x = NULL, y = NULL, fill = "Row Z") +
  scale_y_discrete(breaks = levels(mk_dt$Gene), labels = ital_axis(levels(mk_dt$Gene))) +
  theme_pub() + theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 6.8), legend.position = "right")

# B: GSE250152 Volcano
res250 <- fread(file.path(PROJ, "results/g3_signal/GSE250152_DESeq2_primary.csv"))
res250[, sig := fifelse(padj <= 0.05 & log2FoldChange >= 0.5, "Up",
                fifelse(padj <= 0.05 & log2FoldChange <= -0.5, "Down", "NS"))]
res250[, neglog10q := pmin(-log10(pmax(padj, 1e-30)), 25)]
hl_g <- c("TGFBI","ETS1","CD109","CTSB","CTSS","PXDN","AKR1C2","FXYD6","CLCN2","PDK4","DOCK6")
p1b <- ggplot(res250, aes(x = log2FoldChange, y = neglog10q, color = sig)) +
  geom_point(alpha = 0.5, size = 0.75) +
  scale_color_manual(values = c("Up" = "#C0392B", "Down" = "#2471A3", "NS" = "grey82"), labels=c(Up=sprintf("Up (n=%s)",format(sum(res250$sig=="Up"),big.mark=",")),Down=sprintf("Down (n=%s)",format(sum(res250$sig=="Down"),big.mark=",")),NS="NS")) +
  geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed", linewidth = 0.3, color = "grey45") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", linewidth = 0.3, color = "grey45") +
  geom_label_repel(data = res250[gene %in% hl_g], aes(label = ital_gene(gene)), parse = TRUE, size = 2.3, family = "Arial",
                   color = "black", fill = scales::alpha("white", 0.88), label.size = 0.15,
                   label.padding = unit(0.12, "lines"), box.padding = 0.45, point.padding = 0.25,
                   force = 4, min.segment.length = 0, segment.color = "grey35", segment.size = 0.25,
                   max.overlaps = 30, show.legend = FALSE, seed = 42) +
  labs(title = sprintf("Chronic Nerve Compression (GSE250152, n=%d)",nrow(meta250)), x = "log2FC (Compression vs Control)",
       y = "-log10(BH q)", color = NULL) +
  theme_pub() + theme(legend.position = "top")

sf <- fread(file.path(up_dir, "GSE250152_female_sensitivity.csv"))
p1c <- ggplot(sf, aes(x = stat_primary, y = stat_female)) +
  geom_point(alpha = 0.25, size = 0.6, color = "#34495E") +
  geom_smooth(method = "lm", color = "#C0392B", linewidth = 0.6, se = FALSE) +
  annotate("text", x = -7, y = 6.5, label = ann_label("female"),
           hjust = 0, size = 2.7, family = "Arial", fontface = "bold") +
  labs(title = "Sex-Sensitivity Check (GSE250152)", x = "Primary Wald z (~ sex + disease)",
       y = "Female-Only Wald z (~ disease)") +
  theme_pub()

# D: Compartment-specific Spearman rho
comp_dt <- fread(file.path(up_dir,"Compartment_Convergence_Summary.csv"))
comp_dt[,Compartment:=factor(Compartment,levels=rev(Compartment))]
sc_summary <- comp_dt[Compartment=="Schwann (All)"]
sc_annotation <- sprintf("rho = %+.3f\nOR_dn = %.2f (p_perm=%.3g)\nOR_up = %.2f (p_perm=%.3g)\nB = %d",sc_summary$rho_t,sc_summary$OR_dn,sc_summary$p_perm_dn,sc_summary$OR_up,sc_summary$p_perm_up,sc_summary$B)
p1d <- ggplot(comp_dt, aes(x = rho_t, y = Compartment, fill = Concordant)) +
  geom_col(width = 0.65) + geom_vline(xintercept = 0, linewidth = 0.35) +
  geom_text(aes(label = sprintf("%+.3f", rho_t), hjust = ifelse(rho_t >= 0, -0.15, 1.15)), size = 2.5, family = "Arial") +
  scale_fill_manual(values = c("Strong"="#B03A2E","Moderate"="#E67E22","Null"="grey70","Discordant"="#7F8C8D","Opposite"="#2E86C1")) +
  xlim(-0.18, 0.31) + guides(fill = guide_legend(nrow = 2, byrow = TRUE)) +
  labs(title = "Compartment Convergence (GSE285983)", x = "Spearman rho (vs GSE250152)", y = NULL, fill = NULL) +
  theme_pub() + theme(legend.position = "bottom")

# E: Bidirectional NES
nes_m <- melt(comp_dt, id.vars = "Compartment", measure.vars = c("NES_Up","NES_Dn"), variable.name = "Arm", value.name = "NES")
nes_m[, Arm := ifelse(Arm == "NES_Up", "Comp-Up Top250", "Comp-Down Top250")]
p1e <- ggplot(nes_m, aes(x = NES, y = Compartment, color = Arm, shape = Arm)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey45") +
  geom_point(size = 3.0) +
  scale_color_manual(values = c("Comp-Up Top250"="#C0392B","Comp-Down Top250"="#2471A3")) +
  guides(color = guide_legend(nrow = 2), shape = guide_legend(nrow = 2)) +
  labs(title = "Bidirectional GSEA (Up vs Down)", x = "Normalized Enrichment Score (NES)", y = NULL, color = NULL, shape = NULL) +
  theme_pub() + theme(legend.position = "bottom", axis.text.y = element_blank(),
                      panel.grid.major.y = element_line(color = "grey90", linetype = "dotted", linewidth = 0.35))

# F: Donor-level Schwann vs Compression gene-stat scatter (highlighting 45 strict concordant)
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
  scale_color_manual(values = c("Concordant-Up (30)"="#C0392B","Concordant-Dn (15)"="#2471A3","Background"="grey75")) +
  annotate("text", x = -7.5, y = 4.6, label = sc_annotation,
           hjust = 0, size = 2.5, family = "Arial") +
  guides(color = guide_legend(nrow = 2)) +
  labs(title = "Schwann x Compression Concordance", x = "GSE250152 Wald z", y = "GSE285983 Schwann Wald z", color = NULL) +
  theme_pub() + theme(legend.position = "bottom")

# free(p1a, side='l'): release A from the shared column so its long marker y-axis
# no longer inherits D's wide compartment-label gutter (kills the left blank gap and
# the A/D vertical misalignment).
fig1 <- ((free(p1a, side = "l") | p1b | p1c) / (p1d | p1e | p1f)) + plot_layout(heights = c(1.15, 1.0)) + plot_annotation(tag_levels = "A")
save_fig(fig1, "Fig1_Compartment_Specific_Convergence", 14.0, 8.6)

# ==============================================================================
# FIGURE 2 (6 panels A-F): Deconvolution, Gate 3C, Essen Sensitivity & Subtype Gradient
# ==============================================================================
bp_df <- fread(file.path(PROJ, "results/phase2_pillar1/GSE250152_BayesPrism_fractions.csv"))
bp_m <- melt(bp_df, id.vars = c("title","disease","sex"),
             measure.vars = c("Stromal_Perineurial","Schwann","Immune_Macrophage","Vascular"),
             variable.name = "Compartment", value.name = "Fraction")
bp_m[, Pct := 100 * Fraction]
ann_p <- fread(file.path(up_dir,"BayesPrism_Fraction_Tests.csv"))
ann_p <- merge(ann_p,bp_m[,.(y=max(Pct)*1.1),by=Compartment],by="Compartment")
ann_p[,x:=1.5]
p2a <- ggplot(bp_m, aes(x = disease, y = Pct, fill = disease)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.78, width = 0.55) + geom_jitter(width = 0.14, size = 0.9, alpha = 0.6) +
  geom_text(data = ann_p, aes(x = x, y = y, label = label), inherit.aes = FALSE, size = 2.8, family = "Arial", fontface = "bold") +
  facet_wrap(~ Compartment, scales = "free_y", nrow = 2) + scale_y_continuous(expand = expansion(mult = c(0.05, 0.18))) +
  scale_fill_manual(values = c("Control"="#5DADE2","Compression"="#E74C3C")) +
  labs(title = "BayesPrism Deconvolution (GSE250152)", x = NULL, y = "Estimated Fraction (%)", fill = NULL) +
  theme_pub() + theme(legend.position = "none")

# B: GSE285983 actual snRNA donor proportions
p285 <- fread(file.path(PROJ, "results/phase2_pillar1/GSE285983_donor_proportions_full.csv"))
p285_m <- melt(p285, id.vars = c("sample","pnp"), measure.vars = c("pct_Schwann","pct_Stromal","pct_Immune","pct_Vascular"),
               variable.name = "Comp", value.name = "Pct")
p285_m[, Comp := sub("^pct_", "", Comp)]
p2b <- ggplot(p285_m, aes(x = pnp, y = Pct, fill = pnp)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.78, width = 0.55) + geom_jitter(width = 0.14, size = 0.9, alpha = 0.6) +
  facet_wrap(~ Comp, scales = "free_y", nrow = 2) +
  scale_fill_manual(values = c("CTRL"="#5DADE2","PNP"="#E74C3C")) +
  labs(title = "Measured snRNA Proportions (GSE285983)", x = NULL, y = "Nuclei Fraction (%)", fill = NULL) +
  theme_pub() + theme(legend.position = "none")

# C: Gate 3C CLR composition-adjusted scatter
g3c <- fread(file.path(PROJ, "results/phase2_pillar1/Gate3C_45gene_composition_adjusted_audit.csv"))
p2c <- ggplot(g3c, aes(x = lfc_unadj, y = lfc_adj, color = arm)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_abline(slope = 1, intercept = 0, linetype = "dotted", color = "grey45") +
  geom_point(size = 2.0, alpha = 0.85) +
  geom_label_repel(data = g3c[gene %in% c("TGFBI","ETS1","CD109","CTSB","CTSS","FXYD6","CLCN2","PDK4")],
                   aes(label = ital_gene(gene)), parse = TRUE, size = 2.3, family = "Arial", color = "black",
                   fill = scales::alpha("white", 0.88), label.size = 0.15, label.padding = unit(0.10, "lines"),
                   box.padding = 0.45, point.padding = 0.25, force = 4, min.segment.length = 0,
                   segment.color = "grey40", segment.size = 0.25, show.legend = FALSE, seed = 42) +
  scale_color_manual(values = c("Up30"="#C0392B","Dn15"="#2471A3")) +
  annotate("text", x = -2.0, y = 2.0, label = ann_label("CLR"),
           hjust = 0, size = 2.5, family = "Arial", fontface = "bold") +
  labs(title = "Gate 3C: CLR Composition Adjustment", x = "Unadjusted log2FC", y = "CLR-Adjusted log2FC", color = NULL) +
  theme_pub() + theme(legend.position = "bottom")

se <- fread(file.path(up_dir, "GSE285983_Schwann_Essen_sensitivity.csv"))
p2d <- ggplot(se, aes(x = stat_all37, y = stat_essen)) +
  geom_point(alpha = 0.2, size = 0.55, color = "#34495E") +
  geom_smooth(method = "lm", color = "#C0392B", linewidth = 0.6, se = FALSE) +
  # Panel title already reads "Single-Center Sensitivity (Essen, n=...)"; drop the
  # duplicated title line carried inside the annotation label.
  annotate("text", x = -5.5, y = 4.5, label = sub("\nSingle-Center Sensitivity.*", "", ann_label("Essen")),
           hjust = 0, size = 2.5, family = "Arial", fontface = "bold") +
  labs(title = sprintf("Single-Center Sensitivity (Essen, n=%d)",sum(meta285$center=="Essen")), x = "All-37 Schwann Wald z", y = "Essen-Only Schwann Wald z") +
  theme_pub()

# E: Per-subtype 45-gene gradient
sub_df <- fread(file.path(PROJ, "results/phase2_pillar1/GSE285983_donor_45gene_Schwann_scores.csv"))
ord_lvl <- sub_df[, .(m = mean(score_net45)), by = level2][order(m), level2]
sub_df[, level2 := factor(level2, levels = ord_lvl)]
sub_df[, is_hl := ifelse(level2 == "CTRL", "CTRL", ifelse(level2 == "DPN", "DPN", "Other PNP"))]
p2e <- ggplot(sub_df, aes(x = level2, y = score_net45, fill = is_hl)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  geom_boxplot(outlier.shape = NA, alpha = 0.78, width = 0.55) + geom_jitter(width = 0.14, size = 1.3, alpha = 0.85) +
  scale_fill_manual(values = c("CTRL"="#5DADE2","DPN"="#C0392B","Other PNP"="#F5B041")) +
  labs(title = "45-Gene Schwann Score by Subtype", x = sprintf("Subtype (GSE285983, n=%d)",nrow(meta285)), y = "Net 45-Gene Score", fill = NULL) +
  theme_pub() + theme(legend.position = "bottom")

# F: Up30 vs Dn15 arm decomposition across 37 donors
arm_m <- melt(sub_df, id.vars = c("sample","level2"), measure.vars = c("score_up30","score_dn15"),
              variable.name = "Arm", value.name = "Score")
arm_m[, Arm := ifelse(Arm == "score_up30", "Up30 Arm", "Dn15 Arm")]
p2f <- ggplot(arm_m, aes(x = level2, y = Score, fill = Arm)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  geom_boxplot(outlier.shape = NA, alpha = 0.8, position = position_dodge(0.75), width = 0.6) +
  scale_fill_manual(values = c("Up30 Arm"="#C0392B","Dn15 Arm"="#2471A3")) +
  labs(title = "Bidirectional Arm Decomposition", x = "Subtype (GSE285983)", y = "Mean Z-score", fill = NULL) +
  theme_pub() + theme(legend.position = "bottom")

fig2 <- ((p2a | p2b | p2c) / (p2d | p2e | p2f)) + plot_annotation(tag_levels = "A")
save_fig(fig2, "Fig2_Deconvolution_Gate3C_and_Subtypes", 14.0, 8.6)

# ==============================================================================
# FIGURE 3 (5 panels A-E): Core 45 Genes, Heatmap, 8-Signature Consensus, Hallmark & Reactome
# ==============================================================================
c45 <- rbindlist(list(fread(file.path(PROJ, "results/g3_pillar1_GSE285983/Schwann_x_Compression_Concordant_UP.csv"))[, Arm := "Concordant-Up (30)"],
                      fread(file.path(PROJ, "results/g3_pillar1_GSE285983/Schwann_x_Compression_Concordant_DN.csv"))[, Arm := "Concordant-Dn (15)"]))
lbl_clean <- c("TGFBI","CD109","ETS1","CTSB","CTSS","CNR1","DAB2","EMB","CA8","SOCS2","FXYD6","CLCN2","PDK4","LRRC7","GAMT")
p3a <- ggplot(c45, aes(x = lfc250, y = lfc_sc, color = Arm)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_point(size = 2.2, alpha = 0.85) +
  geom_label_repel(data = c45[gene %in% lbl_clean], aes(label = ital_gene(gene)), parse = TRUE, size = 2.4, family = "Arial",
                   color = "black", fill = scales::alpha("white", 0.88), label.size = 0.15,
                   label.padding = unit(0.10, "lines"), box.padding = 0.5, point.padding = 0.25,
                   force = 5, min.segment.length = 0, segment.color = "grey40", segment.size = 0.25,
                   max.overlaps = 30, show.legend = FALSE, seed = 42) +
  scale_color_manual(values = c("Concordant-Up (30)"="#C0392B","Concordant-Dn (15)"="#2471A3")) +
  labs(title = "45 Concordant Schwann x Compression Genes", x = "log2FC (GSE250152)", y = "log2FC (GSE285983 Schwann)", color = NULL) +
  theme_pub() + theme(legend.position = "bottom")

# B: 45-gene expression heatmap across GSE250152 (33 donors)
hm_dt <- fread(file.path(up_dir, "GSE250152_45gene_logCPM.csv"))
m250 <- fread(file.path(PROJ, "data/processed/GSE250152_metadata_clean.csv"))
setorder(m250, disease, sex)
hm_mat <- as.matrix(hm_dt[, -1, with = FALSE]); rownames(hm_mat) <- hm_dt$gene
hm_z <- t(scale(t(hm_mat[, m250$title])))
hm_l <- as.data.table(as.table(hm_z)); setnames(hm_l, c("Gene","Sample","Z"))
hm_l[, `:=`(Gene = factor(Gene, levels = rev(c(up30[up30 %in% rownames(hm_z)], dn15[dn15 %in% rownames(hm_z)]))),
            Sample = factor(Sample, levels = m250$title), Z_cap = pmax(pmin(Z, 2.5), -2.5))]
p3b <- ggplot(hm_l, aes(x = Sample, y = Gene, fill = Z_cap)) +
  geom_tile() +
  geom_vline(xintercept = sum(m250$disease == "Compression") + 0.5, color = "black", linewidth = 0.6) +
  scale_fill_gradient2(low = "#2471A3", mid = "white", high = "#C0392B", midpoint = 0) +
  labs(title = "45-Gene Heatmap (GSE250152: Comp | Ctrl)", x = sprintf("Donors (%d Compression | %d Control)",sum(meta250$disease=="Compression"),sum(meta250$disease=="Control")), y = NULL, fill = "Row Z") +
  scale_y_discrete(breaks = levels(hm_l$Gene), labels = ital_axis(levels(hm_l$Gene))) +
  theme_pub() + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.text.y = element_text(size = 5.5))

# C: 8-Signature Consensus Matrix (Paper 2 inspired!)
sig8 <- fread(file.path(up_dir, "Consensus_8Signatures_GSEA.csv"))
sig8[, pw := gsub("_", " ", pathway)]
sig8[, star := fifelse(padj <= 0.001, "***", fifelse(padj <= 0.01, "**", fifelse(padj <= 0.05, "*", "")))]
p3c <- ggplot(sig8, aes(x = Layer, y = pw, fill = NES)) +
  geom_tile(color = "white", linewidth = 0.4) +
  geom_text(aes(label = paste0(sprintf("%.2f", NES), star)), size = 2.4, family = "Arial") +
  scale_fill_gradient2(low = "#2471A3", mid = "white", high = "#C0392B", midpoint = 0) +
  labs(title = "8-Signature Biological Consensus", x = NULL, y = NULL, fill = "NES") +
  theme_pub() + theme(axis.text.x = element_text(angle = 20, hjust = 1))

# D: Concordant Hallmark Pathways
hall <- fread(file.path(PROJ, "results/phase2_pillar1/Hallmark_GSEA_concordance.csv"))
hall_sig <- hall[padj_Compression_GSE250152 <= 0.05 & padj_Schwann_GSE285983 <= 0.05 &
                 sign(NES_Compression_GSE250152) == sign(NES_Schwann_GSE285983)]
hall_sig[, pw_clean := gsub("_", " ", sub("^HALLMARK_", "", pathway))]
hall_m <- melt(hall_sig, id.vars = "pw_clean",
               measure.vars = c("NES_Compression_GSE250152","NES_Schwann_GSE285983","NES_mySC_GSE285983"),
               variable.name = "Layer", value.name = "NES")
hall_m[, Layer := factor(Layer, levels = c("NES_Compression_GSE250152","NES_Schwann_GSE285983","NES_mySC_GSE285983"),
                         labels = c("Comp","Schwann","mySC"))]
# Wrap overly long Hallmark names onto <=2 clean lines so D's y labels stay narrow
# and no longer inflate the gutter shared with A's y-axis title.
hall_lvls <- hall_sig[order(NES_Compression_GSE250152), pw_clean]
hall_lbl <- vapply(hall_lvls, function(x) paste(strwrap(x, width = 25), collapse = "\n"), character(1))
hall_m[, pw_clean := factor(pw_clean, levels = hall_lvls, labels = hall_lbl)]
p3d <- ggplot(hall_m, aes(x = Layer, y = pw_clean, fill = NES)) +
  geom_tile(color = "white", linewidth = 0.35) +
  geom_text(aes(label = sprintf("%.2f", NES)), size = 2.2, family = "Arial") +
  scale_fill_gradient2(low = "#2471A3", mid = "white", high = "#C0392B", midpoint = 0) +
  labs(title = "Concordant Hallmark Pathways", x = NULL, y = NULL, fill = "NES") +
  theme_pub() + theme(axis.text.y = element_text(size = 6.2, lineheight = 0.85))

# E: Top Concordant Reactome Pathways (filtering non-relevant infectious/virus terms)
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
p3e <- ggplot(reac, aes(x = NES_SC, y = pw, size = abs(NES_Comp), color = -log10(pmax(q_SC, 1e-10)))) +
  geom_point() + geom_vline(xintercept = 0, linetype = "dashed", color = "grey45") +
  scale_color_gradient(low = "#F5B041", high = "#922B21") +
  labs(title = "Top Concordant Reactome Pathways", x = "Schwann NES (GSE285983)", y = NULL,
       size = "|Comp NES|", color = "-log10(q)") +
  theme_pub() + theme(axis.text.y = element_text(size = 6.8))

# free(p3a, side='l'): A's y-axis title 'log2FC (GSE285983 Schwann)' hugs A's own
# ticks; the wrapped D pathway names keep the shared-row gutter minimal.
fig3 <- ((free(p3a, side = "l") | p3b | p3c) / (p3d | p3e)) + plot_layout(heights = c(1.15, 1.0)) + plot_annotation(tag_levels = "A")
save_fig(fig3, "Fig3_Core45_and_Hallmark_Pathways", 14.5, 9.2)

# ==============================================================================
# FIGURE 4 (5 panels A-E): SNP-count-decile Matched 24-Cluster GWAS + Diagnostic Bias Audit + Overlap
# ==============================================================================
naive_dt <- fread(file.path(PROJ, "results/phase2_pillar2/Pillar2_24cluster_GWAS_enrichment.csv"))
lc_dt    <- fread(file.path(PROJ, "results/phase2_pillar2/Pillar2_24cluster_GWAS_enrichment_LENGTH_CORRECTED.csv"))

# A: Naive vs SNP-count-decile Matched Z-score diagnostic scatter (methodological audit!)
diag_m <- merge(naive_dt[trait == "DPN_noMHC", .(cluster, Z_naive = z_score)],
                lc_dt[trait == "DPN_noMHC_lenMatched", .(cluster, Z_matched = z_score)], by = "cluster")
diag_c <- merge(naive_dt[trait == "CTS_noMHC", .(cluster, Z_naive = z_score)],
                lc_dt[trait == "CTS_noMHC_lenMatched", .(cluster, Z_matched = z_score)], by = "cluster")
diag_all <- rbindlist(list(diag_c[, Trait := "CTS (non-MHC)"], diag_m[, Trait := "DPN (non-MHC)"]))
p4a <- ggplot(diag_all, aes(x = Z_naive, y = Z_matched, color = Trait)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_abline(slope = 1, intercept = 0, linetype = "dotted", color = "grey45") +
  geom_point(size = 2.0, alpha = 0.85) +
  geom_label_repel(data = diag_all[(Trait == "CTS (non-MHC)" & Z_matched >= 2.5) | (Trait == "DPN (non-MHC)" & Z_naive >= 4)],
                   aes(label = cluster), size = 2.3, family = "Arial",
                   fill = scales::alpha("white", 0.88), label.size = 0.15, label.padding = unit(0.10, "lines"),
                   box.padding = 0.45, point.padding = 0.25, force = 4, min.segment.length = 0,
                   segment.color = "grey45", segment.size = 0.25, max.overlaps = 20, show.legend = FALSE, seed = 42) +
  scale_color_manual(values = c("CTS (non-MHC)"="#C0392B","DPN (non-MHC)"="#2471A3")) +
  labs(title = "SNP-count-decile Bias Audit (Naive vs Matched)", x = "Unadjusted EWCE Z-score",
       y = "SNP-count-decile Matched Z-score", color = NULL) +
  theme_pub() + theme(legend.position = "bottom")

# B & C: SNP-count-decile matched 24-cluster CTS & DPN
symmetric <- fread(file.path(PROJ, "results/phase2_pillar2/Pillar2_24cluster_GWAS_enrichment_LD_BLOCK_SENSITIVITY.csv"))
cts_lc <- symmetric[trait == "CTS" & model == "SNP_decile" & threshold == "p_adj_lt_0.005"][order(z_score)]
cts_lc[, `:=`(cluster = factor(cluster, levels = cluster), sig = ifelse(bh_q <= 0.05, "BH q <= 0.05", "NS"))]
p4b <- ggplot(cts_lc, aes(x = z_score, y = cluster, fill = sig)) +
  geom_col(width = 0.72) + geom_vline(xintercept = 0, linewidth = 0.35) +
  scale_fill_manual(values = c("BH q <= 0.05"="#C0392B","NS"="grey75")) +
  labs(title = "CTS: symmetric SNP-decile calibration", x = "Matched EWCE Z-score", y = NULL, fill = NULL) +
  theme_pub() + theme(legend.position = "bottom", axis.text.y = element_text(size = 7))

dpn_lc <- symmetric[trait == "DPN" & model == "SNP_decile" & threshold == "p_adj_lt_0.005"]
dpn_ns <- sprintf("NS (All q >= %.2f)",floor(100*min(dpn_lc$bh_q))/100)
dpn_lc[, `:=`(cluster = factor(cluster, levels = levels(cts_lc$cluster)), sig = ifelse(bh_q<=.05,"BH q <= 0.05",dpn_ns))]
p4c <- ggplot(dpn_lc, aes(x = z_score, y = cluster, fill = sig)) +
  geom_col(width = 0.72) + geom_vline(xintercept = 0, linewidth = 0.35) +
  scale_fill_manual(values = setNames(c("#7FB3D5","#C0392B"),c(dpn_ns,"BH q <= 0.05"))) +
  labs(title = "DPN: symmetric SNP-decile calibration", x = "SNP-Decile Matched Z-score", y = NULL, fill = NULL) +
  theme_pub() + theme(legend.position = "bottom", axis.text.y = element_text(size = 7))

# D: 28 CTS GWS x GSE250152 Compression DEG overlap
ov28 <- fread(file.path(up_dir, "CTS_GWS_x_GSE250152_overlap.csv"))[1:min(18, .N)]
ov28[, gene := factor(gene, levels = rev(gene))]
ov28[, dir := ifelse(lfc250 >= 0, "Up in Compression", "Down in Compression")]
p4d <- ggplot(ov28, aes(x = lfc250, y = gene, fill = dir)) +
  geom_col(width = 0.68) + geom_vline(xintercept = 0, linewidth = 0.35) +
  scale_fill_manual(values = c("Up in Compression"="#C0392B","Down in Compression"="#2471A3")) +
  labs(title = "CTS GWS Genes Altered in GSE250152", x = "log2FC in Chronic Compression", y = NULL, fill = NULL) +
  scale_y_discrete(breaks = levels(ov28$gene), labels = ital_axis(levels(ov28$gene))) +
  theme_pub() + theme(legend.position = "bottom")

# E: CTS x DPN Direct Cross-Trait Coloc & Directional Concordance Summary
ct_col <- fread(file.path(PROJ, "results/phase2_pillar2/Pillar2_CTS_x_DPN_locus_coloc.csv"))
ct_m <- melt(ct_col, id.vars = c("locus","lead_gene","in_mhc"), measure.vars = c("PP_H4","PP_H3"),
             variable.name = "Hyp", value.name = "PP")
ct_m[, lbl := paste0(lead_gene, " (", locus, ")")]
lbl_sorted <- sort(unique(ct_m$lbl))
p4e <- ggplot(ct_m, aes(x = PP, y = lbl, fill = Hyp)) +
  geom_col(position = "dodge", width = 0.65) +
  scale_fill_manual(values = c("PP_H4"="#C0392B","PP_H3"="#8E44AD"), labels = c("PP.H4 (Shared)","PP.H3 (Distinct)")) +
  xlim(0, 1.05) +
  labs(title = "Direct CTS x DPN Locus Coloc", x = "Posterior Probability", y = NULL, fill = NULL) +
  scale_y_discrete(breaks = lbl_sorted, labels = ital_axis_suffixed(lbl_sorted)) +
  theme_pub() + theme(legend.position = "bottom")

block_plot <- function(tr) {
  d <- symmetric[trait == tr & model == "physical_1Mb_block_mean" & threshold == "p_adj_lt_0.005"]
  d[, cluster := factor(cluster, levels = levels(cts_lc$cluster))]
  d[, sig := ifelse(bh_q <= .05, "BH q <= 0.05", "NS")]
  ggplot(d, aes(z_score, cluster, fill = sig)) + geom_col(width = .72) +
    geom_vline(xintercept = 0, linewidth = .35) +
    scale_fill_manual(values = c("BH q <= 0.05"="#C0392B", "NS"="grey75")) +
    labs(title = paste0(tr, ": 1-Mb physical-block sensitivity"),
         x = "Block-matched specificity Z-score", y = NULL, fill = NULL) +
    theme_pub() + theme(legend.position = "bottom", axis.text.y = element_text(size = 7))
}
fig4 <- ((p4b | p4c) / (block_plot("CTS") | block_plot("DPN")) / (p4d | p4e)) +
  plot_layout(heights = c(1.1, 1.1, 1)) + plot_annotation(tag_levels = "A")
save_fig(fig4, "Fig4_24Cluster_GWAS_LengthCorrected", 14.0, 12.0)

# ==============================================================================
# FIGURE 5 (5 panels A-E): GTEx Tibial Nerve Coloc + PXDN/PLOD1 LocusZoom Mirrors + 24-Cluster Expr
# ==============================================================================
col_dt <- fread(file.path(PROJ, "results/phase2_pillar2/Pillar2_GTEx_TibialNerve_coloc.csv"))
if(all(c("analysis_status","PP_H4_p12_5e6") %in% names(col_dt)) && all(col_dt$analysis_status=="full_region") && all(col_dt$n_snps>=200)) {
top_cts <- col_dt[trait == "CTS_x_TibialNerve" & in_mhc == FALSE & PP_H4 >= 0.70][order(-PP_H4)][1:min(16, .N)]
top_cts[, label := ifelse(!is.na(gse250152_q) & gse250152_q <= 0.05, paste0(gene, " *"), gene)]
top_cts[, `:=`(label = factor(label, levels = rev(label)),
               is_deg = ifelse(!is.na(gse250152_q) & gse250152_q <= 0.05, "Compression DEG", "Not DEG"))]
p5a <- ggplot(top_cts, aes(x = PP_H4, y = label, fill = is_deg)) +
  geom_col(width = 0.7) + geom_vline(xintercept = 0.70, linetype = "dashed", color = "grey45") +
  geom_text(aes(label = ifelse(is.na(peak_nerve_cluster), "", peak_nerve_cluster)), hjust = -0.12, size = 2.3, family = "Arial") +
  scale_fill_manual(values = c("Compression DEG"="#C0392B","Not DEG"="#5DADE2")) + xlim(0, 1.25) +
  labs(title = "CTS x GTEx Tibial Nerve (Non-MHC)", x = "PP.H4", y = NULL, fill = NULL) +
  scale_y_discrete(breaks = levels(top_cts$label), labels = ital_axis_suffixed(levels(top_cts$label))) +
  theme_pub() + theme(legend.position = "bottom")

top_dpn <- col_dt[trait == "DPN_x_TibialNerve" & PP_H4 >= 0.70][order(-PP_H4)][1:min(14, .N)]
top_dpn[, label := ifelse(in_mhc == FALSE, paste0(gene, " [non-MHC]"), gene)]
top_dpn[, `:=`(label = factor(label, levels = rev(label)), region = ifelse(in_mhc == FALSE, "Non-MHC", "MHC (chr6)"))]
p5b <- ggplot(top_dpn, aes(x = PP_H4, y = label, fill = region)) +
  geom_col(width = 0.7) + geom_vline(xintercept = 0.70, linetype = "dashed", color = "grey45") +
  geom_text(aes(label = ifelse(is.na(peak_nerve_cluster), "", peak_nerve_cluster)), hjust = -0.12, size = 2.3, family = "Arial") +
  scale_fill_manual(values = c("Non-MHC"="#C0392B","MHC (chr6)"="#8E44AD")) + xlim(0, 1.25) +
  labs(title = "DPN x GTEx Tibial Nerve Coloc", x = "PP.H4", y = NULL, fill = NULL) +
  scale_y_discrete(breaks = levels(top_dpn$label), labels = ital_axis_suffixed(levels(top_dpn$label))) +
  theme_pub() + theme(legend.position = "bottom")

make_mirror <- function(csv_path, title_str) {
  dm <- fread(csv_path)
  if(mean(!is.na(dm$eqtl_p))<.80) warning("Mirror coverage below 80%: ",csv_path)
  dm[, pos_mb := pos / 1e6]
  dm[, logp_gwas := pmin(-log10(pmax(gwas_p, 1e-30)), 20)]
  dm[, logp_eqtl := ifelse(is.na(eqtl_p), NA_real_, -pmin(-log10(pmax(eqtl_p, 1e-30)), 20))]
  ggplot(dm, aes(x = pos_mb)) +
    geom_point(aes(y = logp_gwas), color = "#C0392B", alpha = 0.65, size = 1.0) +
    geom_point(data = dm[!is.na(logp_eqtl)], aes(y = logp_eqtl), color = "#2471A3", alpha = 0.75, size = 1.1) +
    geom_hline(yintercept = 0, linewidth = 0.45, color = "black") +
    annotate("text", x = min(dm$pos_mb), y = max(dm$logp_gwas, na.rm=TRUE)*0.9, label = "GWAS -log10(p)", hjust=0, size=2.4, color="#C0392B", family="Arial", fontface="bold") +
    annotate("text", x = min(dm$pos_mb), y = min(dm$logp_eqtl, na.rm=TRUE)*0.9, label = "GTEx Tibial eQTL", hjust=0, size=2.4, color="#2471A3", family="Arial", fontface="bold") +
    labs(title = title_str, x = "Genomic Position (Mb, GRCh38)", y = "Signed -log10(p)") +
    theme_pub()
}
mirror_manifest <- fread(file.path(up_dir,"Mirror_nominal_coverage.csv"))
choose_mirror <- function(tr) {
  z <- merge(col_dt[trait==paste0(tr,"_x_TibialNerve") & PP_H4>=.70],mirror_manifest[trait==tr],by="gene")
  z[order(-nominal_coverage_pct,-PP_H4)][1]
}
mc <- choose_mirror("CTS"); md <- choose_mirror("DPN")
mirror_title <- function(g, tr, h4, cov) bquote(italic(.(g))*" / "*.(tr)*": H4="*.(sprintf("%.3f",h4))*"; nominal "*.(sprintf("%.1f%%",cov)))
p5c <- make_mirror(file.path(up_dir,paste0("Mirror_",mc$gene,"_CTS_GTEx.csv")),mirror_title(mc$gene,"CTS",mc$PP_H4,mc$nominal_coverage_pct))
p5d <- make_mirror(file.path(up_dir,paste0("Mirror_",md$gene,"_DPN_GTEx.csv")),mirror_title(md$gene,"DPN",md$PP_H4,md$nominal_coverage_pct))

# E: 24-cluster expression profile of key colocalized eGenes in human sural nerve
eg_show <- intersect(unique(col_dt[PP_H4>=.70&n_snps>=200,gene]),rownames(cl_log))
z_eg <- t(scale(t(cl_log[eg_show, sel_cls])))
eg_dt <- as.data.table(as.table(z_eg)); setnames(eg_dt, c("Gene","Cluster","Z"))
eg_dt[, `:=`(Gene = factor(Gene, levels = rev(eg_show)), Cluster = factor(Cluster, levels = sel_cls),
             Z_cap = pmax(pmin(Z, 2.5), -2.5))]
p5e <- ggplot(eg_dt, aes(x = Cluster, y = Gene, fill = Z_cap)) +
  geom_tile(color = "white", linewidth = 0.25) +
  scale_fill_gradient2(low = "#2471A3", mid = "white", high = "#C0392B", midpoint = 0) +
  labs(title = "Colocalized Tibial-Nerve eGenes Across Human Nerve Cells", x = NULL, y = NULL, fill = "Row Z") +
  scale_y_discrete(breaks = levels(eg_dt$Gene), labels = ital_axis(levels(eg_dt$Gene))) +
  theme_pub() + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6.8))

fig5 <- wrap_plots(p5a,p5b,p5c,p5d,p5e,design="ABC\nDEE") + plot_layout(heights = c(1.1, 1.0)) + plot_annotation(tag_levels = "A")
save_fig(fig5, "Fig5_GTEx_TibialNerve_Coloc", 14.2, 8.8)

} else warning("FIGURE 5 BLOCKED: complete nominal full-region colocalization unavailable; legacy figure is not a validated output")

# ==============================================================================
# ==============================================================================
traj <- fread(file.path(PROJ, "results/phase2_strengthening/Schwann_4state_trajectory_45gene_scores.csv"))
# Strictly per Argon: mySC -> damageSC -> repairSC axis, nmSC as independent unmyelinated reference!
traj[, state := factor(state, levels = c("mySC","damageSC","repairSC","nmSC"))]
p6a <- ggplot(traj, aes(x = state, y = net45_expr, fill = pnp)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.78, position = position_dodge(0.75), width = 0.6) +
  geom_point(position = position_jitterdodge(jitter.width = 0.12, dodge.width = 0.75), size = 0.9, alpha = 0.55) +
  geom_vline(xintercept = 3.5, linetype = "dotted", color = "grey40") +
  scale_fill_manual(values = c("CTRL"="#5DADE2","PNP"="#C0392B")) +
  labs(title = "Cross-Sectional Schwann State Gradient", x = "Schwann State (GSE285983)",
       y = "Net 45-Gene Score (log2CPM)", fill = NULL, subtitle=sprintf("Paired n=%d; Wilcoxon damage/mySC p=%.2g; repair/mySC p=%.2g\nFriedman p=%.2g",paired_stats$n[1],paired_stats$p_value[1],paired_stats$p_value[2],paired_stats$p_value[3])) +
  theme_pub() + theme(legend.position = "bottom")

# B: Myelin vs Repair marker dynamics across Schwann states (PNP donors)
tm <- melt(traj[pnp == "PNP"], id.vars = c("sample","state"), measure.vars = c("myelin_score","repair_score"),
           variable.name = "Marker", value.name = "Expr")
tm[, Marker := ifelse(Marker == "myelin_score", "Myelin (MPZ/MBP/PMP22)", "Repair (NGFR/JUN/GAP43)")]
p6b <- ggplot(tm, aes(x = state, y = Expr, fill = Marker)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8, position = position_dodge(0.75), width = 0.6) +
  geom_vline(xintercept = 3.5, linetype = "dotted", color = "grey40") +
  scale_fill_manual(values = c("Myelin (MPZ/MBP/PMP22)"="#2471A3","Repair (NGFR/JUN/GAP43)"="#E67E22"),
                    labels = as.expression(list(
                      bquote(paste("Myelin (", italic("MPZ/MBP/PMP22"), ")")),
                      bquote(paste("Repair (", italic("NGFR/JUN/GAP43"), ")"))))) +
  labs(title = "Myelin Loss vs Repair Induction (PNP)", x = "Schwann State", y = "Mean log2CPM", fill = NULL) +
  theme_pub() + theme(legend.position = "bottom")

# C: Barrier -> Schwann LR crosstalk (strictly highlighting only BH q<=0.05 TGFB2->TGFBR2!)
lr <- fread(file.path(PROJ, "results/phase2_strengthening/Barrier_to_Schwann_LR_crosstalk.csv"))[1:10]
lr[, pair := factor(pair, levels = rev(pair))]
lr[, sig := fifelse(bh_q <= 0.05, "BH q <= 0.05", fifelse(wilcox_p <= 0.06, "Nominal p <= 0.06; FDR NS", "NS"))]
p6c <- ggplot(lr, aes(x = diff_PNP_minus_CTRL, y = pair, fill = sig)) +
  geom_col(width = 0.68) + geom_vline(xintercept = 0, linewidth = 0.35) +
  scale_fill_manual(values = c("BH q <= 0.05"="#C0392B","Nominal p <= 0.06; FDR NS"="#E67E22","NS"="grey75")) +
  guides(fill = guide_legend(nrow = 2)) +
  labs(title = "Barrier -> Schwann LR Crosstalk", x = "Interaction Shift (PNP - CTRL)", y = NULL, fill = NULL) +
  scale_y_discrete(breaks = levels(lr$pair), labels = as.expression(lapply(levels(lr$pair), function(x) {
    gg <- strsplit(x, " -> ")[[1]]; bquote(italic(.(gg[1]))*" -> "*italic(.(gg[2])))
  }))) +
  theme_pub() + theme(legend.position = "bottom")

# D: Unilateral TGFB2 (Barrier) vs TGFBR2 (Schwann) + Essen single-center (Argon Check 2!)
lr_aud <- fread(file.path(PROJ, "results/phase2_strengthening/Argon_Check2_TGFB2_TGFBR2_unilateral_and_Essen.csv"))
lr_u <- melt(lr_aud, id.vars = c("sample","pnp","center"),
             measure.vars = c("TGFB2_barrier_logCPM","TGFBR2_schwann_logCPM","LR_TGFB2_TGFBR2"),
             variable.name = "Metric", value.name = "Val")
lr_u <- lr_u[Metric != "LR_TGFB2_TGFBR2" | center == "Essen"]
lr_u[, Metric := factor(Metric, levels = c("TGFB2_barrier_logCPM","TGFBR2_schwann_logCPM","LR_TGFB2_TGFBR2"),
                        labels = c(sprintf("Barrier TGFB2\n(p=%.3g)",lr_tests[metric=="TGFB2_barrier_logCPM",p_value]),sprintf("Schwann TGFBR2\n(p=%.3g)",lr_tests[metric=="TGFBR2_schwann_logCPM",p_value]),sprintf("LR Coupling\n(Essen p=%.3g)",lr_tests[metric=="LR_Essen",p_value])))]
# Italicize only the transcript symbols in the two-line axis labels; p-values stay roman.
lr_metric_lv <- levels(lr_u$Metric)
lr_metric_lab <- as.expression(lapply(lr_metric_lv, function(x) {
  l2 <- sub("^[^\n]*\n", "", x)
  if (grepl("TGFB2", x)) bquote(atop(paste("Barrier ", italic(TGFB2)), .(l2)))
  else if (grepl("TGFBR2", x)) bquote(atop(paste("Schwann ", italic(TGFBR2)), .(l2)))
  else bquote(atop("LR Coupling", .(l2)))
}))
p6d <- ggplot(lr_u, aes(x = Metric, y = Val, fill = pnp)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.78, position = position_dodge(0.75), width = 0.58) +
  geom_point(position = position_jitterdodge(jitter.width = 0.1, dodge.width = 0.75), size = 0.9, alpha = 0.55) +
  scale_fill_manual(values = c("CTRL"="#5DADE2","PNP"="#C0392B")) +
  labs(title = "Unilateral Receptor Sensitization Audit", x = NULL, y = "Expression / LR Score", fill = NULL) +
  scale_x_discrete(breaks = lr_metric_lv, labels = lr_metric_lab) +
  theme_pub() + theme(legend.position = "bottom")

lr_nz <- lr_aud[pass_receiver_qc==TRUE]
qc_cor<-lr_stats[subset=="QC_n36"];qp_cor<-lr_stats[subset=="QC_PNP_n32"];raw_cor<-lr_stats[subset=="Raw_n37"]
lr_label<-sprintf("QC-passed n=%d: rho=%+.3f, p=%.3g\nWithin-PNP n=%d: rho=%+.3f, p=%.3g\nRaw n=%d: rho=%+.3f, p=%.3g",qc_cor$n,qc_cor$rho,qc_cor$p_value,qp_cor$n,qp_cor$rho,qp_cor$p_value,raw_cor$n,raw_cor$rho,raw_cor$p_value)
p6e <- ggplot(lr_nz, aes(x = LR_TGFB2_TGFBR2, y = net45_score, color = pnp)) +
  geom_point(size = 2.2, alpha = 0.85) +
  geom_smooth(aes(group = 1), method = "lm", color = "black", linewidth = 0.6, linetype = "dashed", se = TRUE) +
  scale_color_manual(values = c("CTRL"="#5DADE2","PNP"="#C0392B")) +
  labs(title = as.expression(bquote(italic(TGFB2)*"–"*italic(TGFBR2)*" vs Schwann Pathology")), subtitle=lr_label,
       x = as.expression(bquote("Donor LR_"*italic(TGFB2)*"–"*italic(TGFBR2)*" Score")), y = "Net 45-Gene Schwann Score", color = NULL) +
  theme_pub() + theme(legend.position = "bottom")

kd_aud <- fread(file.path(PROJ, "results/phase2_strengthening/Argon_Check1_VirtualKD_CLR_and_WithinCase.csv"))
kd_show <- kd_aud[q_within <= 0.06 | role == "GTEx_Coloc_eGene"][order(delta_within_PNP)]
kd_show[, `:=`(gene = factor(gene, levels = rev(gene)),
               grp = fifelse(role == "GTEx_Coloc_eGene" & q_within <= 0.05, "GTEx eGene (Within-PNP q<=0.05)",
                     fifelse(role == "GTEx_Coloc_eGene", "GTEx eGene (Within-PNP NS)", "Core45 Program Candidate")))]
p6f <- ggplot(kd_show, aes(x = delta_within_PNP, y = gene, fill = grp)) +
  geom_col(width = 0.68) + geom_vline(xintercept = 0, linewidth = 0.35) +
  scale_fill_manual(values = c("Core45 Program Candidate"="#C0392B","GTEx eGene (Within-PNP q<=0.05)"="#2471A3","GTEx eGene (Within-PNP NS)"="grey75")) +
  guides(fill = guide_legend(nrow = 2)) +
  labs(title = sprintf("Within-PNP LOO Program Coupling (n=%d)",sum(meta285$pnp=="PNP")), x = "Program Coupling (-beta per 1-SD Expr, Within-PNP)", y = NULL, fill = NULL) +
  scale_y_discrete(breaks = levels(kd_show$gene), labels = ital_axis(levels(kd_show$gene))) +
  theme_pub() + theme(legend.position = "bottom")

fig6 <- wrap_plots(p6a,p6b,p6c,p6d,p6e,p6f,ncol=3) + plot_annotation(tag_levels = "A")
save_fig(fig6, "Fig6_Schwann_Trajectory_LR_and_VirtualKD", 14.2, 8.8)
cat("Figure rendering finished; consult warnings and pass-gate report for blocked outputs.\n")
