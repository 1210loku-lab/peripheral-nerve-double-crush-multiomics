#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(edgeR)
  library(hdf5r)
  library(Matrix)
})

PROJ <- "."
out_dir <- file.path(PROJ, "results/phase2_strengthening")

cat("=== SENSITIVITY MICRO-VERIFICATION 1: LOO PROGRAM COUPLING WITH CLR COMPOSITION & WITHIN-CASE SENSITIVITY ===\n")
# Load GSE250152 raw counts + BayesPrism CLR fractions + metadata
raw250 <- fread(file.path(PROJ, "data/raw/GSE250152/GSE250152_ens_genes_toc_all.csv.gz"))
m250 <- fread(file.path(PROJ, "data/processed/GSE250152_metadata_clean.csv"))
bp_df <- fread(file.path(PROJ, "results/phase2_pillar1/GSE250152_BayesPrism_fractions.csv"))
res250 <- fread(file.path(PROJ, "results/g3_signal/GSE250152_DESeq2_primary.csv"))
up30 <- fread(file.path(PROJ, "results/g3_pillar1_GSE285983/Schwann_x_Compression_Concordant_UP.csv"))$gene
dn15 <- fread(file.path(PROJ, "results/g3_pillar1_GSE285983/Schwann_x_Compression_Concordant_DN.csv"))$gene

# Also test in GSE285983 Schwann pseudobulk (pure Schwann nuclei — ZERO bulk composition confounding! + within-PNP n=33!)
pb_sc_dt <- fread(file.path(PROJ, "results/g3_pillar1_GSE285983/GSE285983_Schwann_pseudobulk.csv"))
dm285 <- fread(file.path(PROJ, "results/phase2_pillar1/GSE285983_donor_proportions_full.csv"))
pb_sc <- as.matrix(pb_sc_dt[, -1, with = FALSE]); rownames(pb_sc) <- pb_sc_dt$gene
pb_sc <- pb_sc[, dm285$sample]
lcpm_sc <- cpm(calcNormFactors(DGEList(counts = pb_sc)), log = TRUE, prior.count = 2)
z_sc <- t(scale(t(lcpm_sc)))

# Compute CLR proportions in GSE285983 as well
p_mat <- as.matrix(dm285[, .(Schwann, Stromal_Perineurial, Immune_Macrophage, Vascular)])
p_mat <- sweep(p_mat, 1, pmax(rowSums(p_mat), 1), "/")
clr285 <- log(pmax(p_mat, 1e-4)); clr285 <- clr285 - rowMeans(clr285)
dm285[, `:=`(clr_SC = clr285[,1], clr_Peri = clr285[,2], clr_Imm = clr285[,3])]

# Only full-region, adequately dense colocalizations may enter the eGene set.
col_tab <- fread(file.path(PROJ, "results/phase2_cluster24/Cluster24_GTEx_TibialNerve_coloc.csv"))
coloc_ready <- all(c("analysis_status", "PP_H4_p12_5e6") %in% names(col_tab))
surviving_egenes <- if (coloc_ready) unique(col_tab[analysis_status == "full_region" & n_snps >= 200 & PP_H4 >= 0.70 & in_mhc == FALSE, gene]) else character()
if (!coloc_ready) warning("Block A unavailable: LOO includes Core45 candidates only; no eGene status inferred from sensitivity truncated coloc")
cand_hubs <- intersect(unique(c("CNR1","TGFBI","TRIO","CD109","CTSS","ETS1","CTSB","GSN","DAB2", surviving_egenes)), rownames(z_sc))
rows_kd <- list()
for (g in cand_hubs) {
  u_ng <- setdiff(intersect(up30, rownames(z_sc)), g)
  d_ng <- setdiff(intersect(dn15, rownames(z_sc)), g)
  y_loo <- colMeans(z_sc[u_ng, , drop = FALSE]) - colMeans(z_sc[d_ng, , drop = FALSE])
  xg <- z_sc[g, ]
  # Model 1: base (~ xg + sex)
  f1 <- lm(y_loo ~ xg + dm285$sex)
  # Model 2: adj sex + CLR_SC + CLR_Peri + CLR_Imm + pnp (strictly removing group & composition!)
  f2 <- lm(y_loo ~ xg + dm285$sex + dm285$pnp + dm285$clr_SC + dm285$clr_Peri)
  # Model 3: Strictly within-PNP donors only (n=33, zero CTRL leverage!)
  ix_p <- which(dm285$pnp == "PNP")
  f3 <- lm(y_loo[ix_p] ~ xg[ix_p] + dm285$sex[ix_p])
  rows_kd[[length(rows_kd) + 1]] <- data.table(
    gene = g,
    role = ifelse(g %in% surviving_egenes, "GTEx_Coloc_eGene", "Core45_Candidate"),
    delta_base = -coef(f1)["xg"], p_base = summary(f1)$coefficients["xg", 4],
    delta_adj_pnp_CLR = -coef(f2)["xg"], p_adj_pnp_CLR = summary(f2)$coefficients["xg", 4],
    delta_within_PNP = -coef(f3)["xg[ix_p]"], p_within_PNP = summary(f3)$coefficients["xg[ix_p]", 4]
  )
}
kd_tab <- rbindlist(rows_kd)
kd_tab[, `:=`(q_base = p.adjust(p_base, "BH"), q_adj = p.adjust(p_adj_pnp_CLR, "BH"), q_within = p.adjust(p_within_PNP, "BH"))]
fwrite(kd_tab, file.path(out_dir, "Sensitivity_Check1_VirtualKD_CLR_and_WithinCase.csv"))
print(kd_tab[, .(gene, role, d_base=round(delta_base,2), d_adj=round(delta_adj_pnp_CLR,2), q_adj=signif(q_adj,2),
                 d_inPNP=round(delta_within_PNP,2), q_inPNP=signif(q_within,2))])

if ("--loo-only" %in% commandArgs(TRUE)) quit(save="no", status=0)

cat("\n=== SENSITIVITY MICRO-VERIFICATION 2: UNILATERAL TGFB2 / TGFBR2, ESSEN SINGLE-CENTER & CORRELATION WITH NET45 ===\n")
# Load Barrier sender & Schwann receiver logCPM directly from GSE285983 H5s (fast targeted 2-gene check)
ext_dir <- file.path(PROJ, "data/processed/GSE285983_raw_extracted")
meta_nuc <- fread(file.path(PROJ, "data/raw/GSE285983/GSE285983_metadata_all.csv.gz"))
meta_nuc[, base_bc := sub("^.*_", "", barcode)]
sender_cls <- c("periC1","periC2","periC3","endoC","epiC","VSMC")
receiver_cls <- c("mySC","damageSC")
h5_files <- sort(list.files(ext_dir, pattern = "\\.h5$", full.names = TRUE))

tgfb2_snd <- setNames(numeric(nrow(dm285)), dm285$sample)
tgfbr2_rcv <- setNames(numeric(nrow(dm285)), dm285$sample)
n_sender <- n_receiver <- setNames(integer(nrow(dm285)), dm285$sample)
for (hf in h5_files) {
  s_id <- strsplit(basename(hf), "_")[[1]][2]
  f <- H5File$new(hf, mode = "r")
  g <- f[["matrix"]]
  genes <- g[["features"]][["name"]][]
  bcs <- g[["barcodes"]][]
  m <- new("dgCMatrix", i = as.integer(g[["indices"]][]), p = as.integer(g[["indptr"]][]),
           x = as.numeric(g[["data"]][]), Dim = as.integer(g[["shape"]][]))
  f$close_all()
  sub_m <- meta_nuc[sample == s_id]
  ix <- match(bcs, sub_m$barcode); if (sum(!is.na(ix)) < 100) ix <- match(bcs, sub_m$base_bc)
  keep <- which(!is.na(ix)); cl <- sub_m$cluster[ix[keep]]; mk <- m[, keep, drop = FALSE]
  ks <- which(cl %in% sender_cls); kr <- which(cl %in% receiver_cls)
  n_sender[s_id] <- length(ks); n_receiver[s_id] <- length(kr)
  i_lg <- which(genes == "TGFB2")[1]; i_rc <- which(genes == "TGFBR2")[1]
  tgfb2_snd[s_id]  <- log2(1e6 * sum(mk[i_lg, ks]) / max(sum(mk[, ks]), 1) + 1)
  tgfbr2_rcv[s_id] <- log2(1e6 * sum(mk[i_rc, kr]) / max(sum(mk[, kr]), 1) + 1)
}
lr_score <- sqrt(tgfb2_snd * tgfbr2_rcv)
net45_all <- fread(file.path(PROJ, "results/phase2_pillar1/GSE285983_donor_45gene_Schwann_scores.csv"))
lr_audit <- data.table(
  n_sender_nuclei = n_sender[dm285$sample], n_receiver_nuclei = n_receiver[dm285$sample],
  pass_receiver_qc = n_receiver[dm285$sample] >= 10,
  sample = dm285$sample, pnp = dm285$pnp, center = dm285$center,
  TGFB2_barrier_logCPM = tgfb2_snd[dm285$sample],
  TGFBR2_schwann_logCPM = tgfbr2_rcv[dm285$sample],
  LR_TGFB2_TGFBR2 = lr_score[dm285$sample],
  net45_score = net45_all$score_net45[match(dm285$sample, net45_all$sample)]
)
fwrite(lr_audit, file.path(out_dir, "Sensitivity_Check2_TGFB2_TGFBR2_unilateral_and_Essen.csv"))

w_lg <- wilcox.test(TGFB2_barrier_logCPM ~ pnp, data = lr_audit)
w_rc <- wilcox.test(TGFBR2_schwann_logCPM ~ pnp, data = lr_audit)
es <- lr_audit[center == "Essen"]
w_es <- wilcox.test(LR_TGFB2_TGFBR2 ~ pnp, data = es)
cor_all <- cor.test(lr_audit$LR_TGFB2_TGFBR2, lr_audit$net45_score, method = "spearman")
cor_pnp <- cor.test(lr_audit[pnp=="PNP", LR_TGFB2_TGFBR2], lr_audit[pnp=="PNP", net45_score], method = "spearman")

cat(sprintf("  Unilateral Barrier TGFB2  (PNP=%.2f vs CTRL=%.2f, diff=%+.2f): Wilcoxon p=%.4g\n",
            mean(lr_audit[pnp=="PNP", TGFB2_barrier_logCPM]), mean(lr_audit[pnp=="CTRL", TGFB2_barrier_logCPM]),
            mean(lr_audit[pnp=="PNP", TGFB2_barrier_logCPM]) - mean(lr_audit[pnp=="CTRL", TGFB2_barrier_logCPM]), w_lg$p.value))
cat(sprintf("  Unilateral Schwann TGFBR2 (PNP=%.2f vs CTRL=%.2f, diff=%+.2f): Wilcoxon p=%.4g\n",
            mean(lr_audit[pnp=="PNP", TGFBR2_schwann_logCPM]), mean(lr_audit[pnp=="CTRL", TGFBR2_schwann_logCPM]),
            mean(lr_audit[pnp=="PNP", TGFBR2_schwann_logCPM]) - mean(lr_audit[pnp=="CTRL", TGFBR2_schwann_logCPM]), w_rc$p.value))
cat(sprintf("  Within-Essen (11 PNP vs 4 CTRL) LR_TGFB2_TGFBR2 (PNP=%.2f vs CTRL=%.2f, diff=%+.2f): Wilcoxon p=%.4g\n",
            mean(es[pnp=="PNP", LR_TGFB2_TGFBR2]), mean(es[pnp=="CTRL", LR_TGFB2_TGFBR2]),
            mean(es[pnp=="PNP", LR_TGFB2_TGFBR2]) - mean(es[pnp=="CTRL", LR_TGFB2_TGFBR2]), w_es$p.value))
cat(sprintf("  Cross-donor correlation LR_TGFB2_TGFBR2 vs Net45 Schwann Score: All-37 rho=%+.3f (p=%.4g) | Within-PNP(n=33) rho=%+.3f (p=%.4g)\n",
            cor_all$estimate, cor_all$p.value, cor_pnp$estimate, cor_pnp$p.value))

# Correlations use precisely the donors plotted, without score-based filtering.
lr_sets <- list(QC_n36 = lr_audit[pass_receiver_qc == TRUE], QC_PNP_n32 = lr_audit[pass_receiver_qc & pnp == "PNP"],
                Raw_n37 = lr_audit, Raw_PNP_n33 = lr_audit[pnp == "PNP"])
lr_summary <- rbindlist(lapply(names(lr_sets), function(nm) {
  d <- lr_sets[[nm]]; cr <- cor.test(d$LR_TGFB2_TGFBR2, d$net45_score, method = "spearman")
  data.table(subset = nm, n = nrow(d), rho = unname(cr$estimate), p_value = cr$p.value,
             receiver_min_nuclei = ifelse(grepl("^QC", nm), 10L, 0L), method = cr$method)
}))
fwrite(lr_summary, file.path(out_dir, "Sensitivity_Check2_LR_Correlations_Summary.csv"))
fwrite(data.table(metric = c("TGFB2_barrier_logCPM", "TGFBR2_schwann_logCPM", "LR_Essen"),
                  p_value = c(w_lg$p.value, w_rc$p.value, w_es$p.value)),
       file.path(out_dir, "Sensitivity_Check2_Unilateral_Tests.csv"))
print(lr_summary)
stopifnot(nrow(lr_audit[pass_receiver_qc == FALSE]) == 1, lr_audit[pass_receiver_qc == FALSE, sample] == "S29")
traj <- fread(file.path(out_dir, "Schwann_4state_trajectory_45gene_scores.csv"))
pw <- dcast(traj[pnp == "PNP" & state %in% c("mySC", "damageSC", "repairSC")], sample ~ state, value.var = "net45_expr")
pw <- pw[complete.cases(pw)]
if(nrow(pw) != 22) warning("Frozen-plan expected n=22 differs from actual complete three-state PNP intersection n=", nrow(pw))
fwrite(pw, file.path(out_dir, "Schwann_4state_paired_donors.csv"))
paired <- rbindlist(list(
  data.table(test = "damageSC_vs_mySC", n = nrow(pw), p_value = wilcox.test(pw$damageSC, pw$mySC, paired = TRUE)$p.value),
  data.table(test = "repairSC_vs_mySC", n = nrow(pw), p_value = wilcox.test(pw$repairSC, pw$mySC, paired = TRUE)$p.value),
  data.table(test = "Friedman_3state", n = nrow(pw), p_value = friedman.test(as.matrix(pw[, .(mySC, damageSC, repairSC)]))$p.value)))
paired[, q_pairwise_BH := c(p.adjust(p_value[1:2], "BH"), NA_real_)]
fwrite(paired, file.path(out_dir, "Schwann_4state_paired_stats.csv"))
print(paired)
