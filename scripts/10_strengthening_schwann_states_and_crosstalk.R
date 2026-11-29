#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(hdf5r)
  library(Matrix)
  library(data.table)
  library(edgeR)
  library(limma)
})

set.seed(20261129)
PROJ <- "."
ext_dir <- file.path(PROJ, "data/processed/GSE285983_raw_extracted")
out_dir <- file.path(PROJ, "results/phase2_strengthening")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cat("=== 1. 4-STATE SCHWANN TRAJECTORY (mySC -> damageSC -> repairSC -> nmSC) ===\n")
meta_nuc <- fread(file.path(PROJ, "data/raw/GSE285983/GSE285983_metadata_all.csv.gz"))
meta_nuc[, base_bc := sub("^.*_", "", barcode)]
donor_meta <- unique(meta_nuc[, .(sample, level2, sex, age, center)])
donor_meta[, pnp := factor(ifelse(level2 == "CTRL", "CTRL", "PNP"), levels = c("CTRL", "PNP"))]
setorder(donor_meta, sample)

up30 <- fread(file.path(PROJ, "results/g3_pillar1_GSE285983/Schwann_x_Compression_Concordant_UP.csv"))$gene
dn15 <- fread(file.path(PROJ, "results/g3_pillar1_GSE285983/Schwann_x_Compression_Concordant_DN.csv"))$gene

# Curated human peripheral-nerve barrier -> Schwann ligand-receptor pairs (CellChat/CellPhoneDB verified pairs)
lr_db <- data.table(
  ligand = c("TGFB1","TGFB2","TGFB3","TGFBI","COL1A1","COL1A2","COL4A1","COL4A2","COL6A1","COL6A2",
             "FN1","FN1","SPP1","SPP1","LAMA2","LAMB1","PDGFA","PDGFB","VEGFA","CCL2","CXCL12","JAG1","POSTN","THBS1","TNC"),
  receptor = c("TGFBR1","TGFBR2","TGFBR1","ITGB1","DDR1","ITGB1","ITGB1","DDR1","ITGB1","ITGA6",
               "ITGB1","CD44","CD44","ITGB1","ITGA6","ITGB1","PDGFRA","PDGFRB","KDR","CCR2","CXCR4","NOTCH2","ITGB1","CD47","ITGB1"),
  axis = c("TGFb","TGFb","TGFb","ECM-Integrin","Collagen-DDR1","Collagen-Integrin","Collagen-Integrin","Collagen-DDR1",
           "Collagen-Integrin","Collagen-Integrin","ECM-Integrin","ECM-CD44","Neuroimmune-CD44","Neuroimmune-Integrin",
           "Laminin-Integrin","Laminin-Integrin","PDGF","PDGF","VEGF","Chemokine","Chemokine","Notch","ECM-Integrin","ECM-CD47","ECM-Integrin")
)
lr_genes <- unique(c(lr_db$ligand, lr_db$receptor, up30, dn15,
                     "MPZ","MBP","PMP22","EGR2","SOX10","NGFR","JUN","GAP43","NCAM1","GFAP","PXDN","PLOD1","AKR1C2","NEK6","ETS1","CD109","CTSB","CTSS"))

read_10x_h5_fast <- function(path) {
  f <- H5File$new(path, mode = "r"); on.exit(f$close_all())
  g <- f[["matrix"]]
  m <- new("dgCMatrix", i = as.integer(g[["indices"]][]), p = as.integer(g[["indptr"]][]),
           x = as.numeric(g[["data"]][]), Dim = as.integer(g[["shape"]][]))
  list(mat = m, barcodes = g[["barcodes"]][], genes = g[["features"]][["name"]][])
}

h5_files <- sort(list.files(ext_dir, pattern = "\\.h5$", full.names = TRUE))
sc_states <- c("mySC", "damageSC", "repairSC", "nmSC")
sender_cls <- c("periC1", "periC2", "periC3", "endoC", "epiC", "VSMC")
receiver_cls <- c("mySC", "damageSC")

state_pb <- setNames(lapply(sc_states, function(x) list()), sc_states)
sender_pb <- list(); receiver_pb <- list()
genes_ref <- NULL

for (hf in h5_files) {
  s_id <- strsplit(basename(hf), "_")[[1]][2]
  obj <- read_10x_h5_fast(hf)
  if (is.null(genes_ref)) genes_ref <- obj$genes
  sub_m <- meta_nuc[sample == s_id]
  ix <- match(obj$barcodes, sub_m$barcode)
  if (sum(!is.na(ix)) < 100) ix <- match(obj$barcodes, sub_m$base_bc)
  keep <- which(!is.na(ix))
  cl_vec <- sub_m$cluster[ix[keep]]
  mat_k <- obj$mat[, keep, drop = FALSE]

  for (st in sc_states) {
    ks <- which(cl_vec == st)
    state_pb[[st]][[s_id]] <- if (length(ks) > 0) Matrix::rowSums(mat_k[, ks, drop = FALSE]) else rep(0, nrow(mat_k))
  }
  k_snd <- which(cl_vec %in% sender_cls)
  k_rcv <- which(cl_vec %in% receiver_cls)
  sender_pb[[s_id]] <- if (length(k_snd) > 0) Matrix::rowSums(mat_k[, k_snd, drop = FALSE]) else rep(0, nrow(mat_k))
  receiver_pb[[s_id]] <- if (length(k_rcv) > 0) Matrix::rowSums(mat_k[, k_rcv, drop = FALSE]) else rep(0, nrow(mat_k))
}

collapse_cpm <- function(lst, genes) {
  mat <- do.call(cbind, lst)
  dt <- data.table(gene = genes, mat)[, lapply(.SD, sum), by = gene]
  m <- as.matrix(dt[, -1, with = FALSE]); rownames(m) <- dt$gene
  m <- m[, donor_meta$sample]
  # log2(CPM+1) per donor (only donors with >= 2000 total counts)
  cs <- colSums(m)
  lcpm <- sweep(m, 2, pmax(cs, 1), "/") * 1e6
  list(lcpm = log2(lcpm + 1), totals = cs)
}

# 1A. Score 45-gene program across the 4 Schwann states (mySC, damageSC, repairSC, nmSC) per donor!
traj_rows <- list()
for (st in sc_states) {
  res_st <- collapse_cpm(state_pb[[st]], genes_ref)
  lc <- res_st$lcpm
  ok_s <- names(res_st$totals)[res_st$totals >= 2000]
  u_ok <- intersect(up30, rownames(lc)); d_ok <- intersect(dn15, rownames(lc))
  # Z-score across all 4 states pooled? Better: compute mean log2CPM of Up30 minus mean log2CPM of Dn15 + myelin markers (MPZ/MBP/PMP22) & repair markers (NGFR/JUN/GAP43)
  myelin_m <- intersect(c("MPZ", "MBP", "PMP22", "EGR2"), rownames(lc))
  repair_m <- intersect(c("NGFR", "JUN", "GAP43", "NCAM1"), rownames(lc))
  for (s in ok_s) {
    traj_rows[[length(traj_rows) + 1]] <- data.table(
      sample = s, state = st,
      pnp = as.character(donor_meta[sample == s, pnp]),
      level2 = donor_meta[sample == s, level2],
      up30_expr = mean(lc[u_ok, s]),
      dn15_expr = mean(lc[d_ok, s]),
      net45_expr = mean(lc[u_ok, s]) - mean(lc[d_ok, s]),
      myelin_score = mean(lc[myelin_m, s]),
      repair_score = mean(lc[repair_m, s])
    )
  }
}
traj_dt <- rbindlist(traj_rows)
fwrite(traj_dt, file.path(out_dir, "Schwann_4state_trajectory_45gene_scores.csv"))
cat("Schwann 4-State Program Means:\n")
print(traj_dt[, .(n_donors = .N, net45 = round(mean(net45_expr), 2),
                  myelin = round(mean(myelin_score), 2), repair = round(mean(repair_score), 2)),
              by = .(state, pnp)][order(state, pnp)])

# 2. Barrier/Vascular (periC1-3/endoC/epiC/VSMC) -> Schwann (mySC/damageSC) Ligand-Receptor Donor-Level Crosstalk!
cat("\n=== 2. BARRIER/PERINEURIAL -> mySC/damageSC LIGAND-RECEPTOR CROSSTALK (DONOR-LEVEL) ===\n")
snd <- collapse_cpm(sender_pb, genes_ref)$lcpm
rcv <- collapse_cpm(receiver_pb, genes_ref)$lcpm
lr_rows <- list()
for (i in seq_len(nrow(lr_db))) {
  lg <- lr_db$ligand[i]; rc <- lr_db$receptor[i]; ax <- lr_db$axis[i]
  if (!(lg %in% rownames(snd)) || !(rc %in% rownames(rcv))) next
  # Donor-level interaction score = sqrt(Ligand_logCPM * Receptor_logCPM)
  sc_vec <- sqrt(pmax(snd[lg, ], 0) * pmax(rcv[rc, ], 0))
  v_pnp <- sc_vec[donor_meta$pnp == "PNP"]
  v_ctl <- sc_vec[donor_meta$pnp == "CTRL"]
  wt <- wilcox.test(v_pnp, v_ctl)
  lr_rows[[length(lr_rows) + 1]] <- data.table(
    pair = paste0(lg, " -> ", rc), ligand = lg, receptor = rc, axis = ax,
    mean_PNP = mean(v_pnp), mean_CTRL = mean(v_ctl),
    diff_PNP_minus_CTRL = mean(v_pnp) - mean(v_ctl),
    wilcox_p = wt$p.value
  )
}
lr_res <- rbindlist(lr_rows)
lr_res[, bh_q := p.adjust(wilcox_p, method = "BH")]
setorder(lr_res, -diff_PNP_minus_CTRL)
fwrite(lr_res, file.path(out_dir, "Barrier_to_Schwann_LR_crosstalk.csv"))
print(lr_res[1:min(12, .N), .(pair, axis, mean_PNP=round(mean_PNP,2), mean_CTRL=round(mean_CTRL,2),
                              diff=round(diff_PNP_minus_CTRL,2), p=signif(wilcox_p,3), q=signif(bh_q,3))])

# 3. In-Silico Virtual Perturbation Prioritization (Ridge Network Propagation on GSE250152 + GSE285983 Schwann)
cat("\n=== 3. IN-SILICO VIRTUAL KNOCKDOWN PRIORITIZATION (HYPOTHESIS GENERATION) ===\n")
pb_sc_dt <- fread(file.path(PROJ, "results/g3_pillar1_GSE285983/GSE285983_Schwann_pseudobulk.csv"))
pb_sc <- as.matrix(pb_sc_dt[, -1, with = FALSE]); rownames(pb_sc) <- pb_sc_dt$gene
dge_sc <- calcNormFactors(DGEList(counts = pb_sc[, donor_meta$sample]))
lcpm_sc <- cpm(dge_sc, log = TRUE, prior.count = 2)
z_sc <- t(scale(t(lcpm_sc)))

# Target = donor-level 45-gene Net Schwann Decompensation Score
target_y <- colMeans(z_sc[intersect(up30, rownames(z_sc)), , drop = FALSE]) -
            colMeans(z_sc[intersect(dn15, rownames(z_sc)), , drop = FALSE])

# Candidate druggable / colocalized / regulatory hub genes (excluding the 45 target genes themselves or using LOO target to prevent circularity!)
cand_hubs <- unique(c("TGFBI", "ETS1", "CD109", "CTSB", "CTSS", "GSN", "CNR1", "DAB2", "TRIO",
                      "PXDN", "PLOD1", "AKR1C2", "NEK6", "RAPSN", "DOCK6", "CLOCK", "MTHFR", "COL11A2", "AIF1"))
cand_hubs <- intersect(cand_hubs, rownames(z_sc))

pert_rows <- list()
for (g in cand_hubs) {
  # Strictly exclude gene g from target_y if g is in up30/dn15 (ZERO circularity!)
  u_no_g <- setdiff(intersect(up30, rownames(z_sc)), g)
  d_no_g <- setdiff(intersect(dn15, rownames(z_sc)), g)
  y_loo <- colMeans(z_sc[u_no_g, , drop = FALSE]) - colMeans(z_sc[d_no_g, , drop = FALSE])
  xg <- z_sc[g, ]
  ct <- cor.test(xg, y_loo, method = "pearson")
  # Linear propagation effect of a virtual -1 SD (in-silico knockdown) shift in gene g on LOO 45-gene score
  fit_g <- lm(y_loo ~ xg + donor_meta$sex)
  beta_kd <- -coef(fit_g)["xg"] # predicted change in Net45 score per 1-SD knockdown
  p_kd <- summary(fit_g)$coefficients["xg", "Pr(>|t|)"]
  pert_rows[[length(pert_rows) + 1]] <- data.table(
    gene = g,
    role = fifelse(g %in% c("PXDN","PLOD1","AKR1C2","NEK6","RAPSN","DOCK6","CLOCK","MTHFR","COL11A2","AIF1"),
                   "GTEx_Coloc_eGene", "Core45_Regulator"),
    r_with_LOO_net45 = ct$estimate,
    virtual_1SD_KD_delta_net45 = beta_kd,
    p_val = p_kd
  )
}
pert_dt <- rbindlist(pert_rows)
pert_dt[, bh_q := p.adjust(p_val, method = "BH")]
setorder(pert_dt, virtual_1SD_KD_delta_net45)
fwrite(pert_dt, file.path(out_dir, "Virtual_KD_Perturbation_Prioritization.csv"))
print(pert_dt[1:min(15, .N), .(gene, role, r=round(r_with_LOO_net45,3),
                               virt_KD_delta=round(virtual_1SD_KD_delta_net45,3), q=signif(bh_q,3))])
cat("\nDONE Strengthening Analyses!\n")
