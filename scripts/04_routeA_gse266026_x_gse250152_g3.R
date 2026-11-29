#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(Matrix)
  library(data.table)
  library(DESeq2)
  library(limma)
  library(edgeR)
  library(fgsea)
})

set.seed(20261129)
PROJ <- "."
ext_dir <- file.path(PROJ, "data/processed/GSE266026_raw_extracted")
out_dir <- file.path(PROJ, "results/g3_routeA_GSE266026")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

donors <- data.frame(
  gsm = paste0("GSM82396", 38:44),
  idx = 1:7,
  group = c("DPN", "DPN", "DPN", "DPN", "TLA", "TLA", "TLA"),
  stringsAsFactors = FALSE
)

cat("=== 1. READING & QC-FILTERING 7 HUMAN TIBIAL NERVE 10X MATRICES ===\n")
pb_list <- list()
qc_rows <- list()

for (i in seq_len(nrow(donors))) {
  pfx <- paste0(donors$gsm[i], "_", donors$idx[i])
  mtx_f <- file.path(ext_dir, paste0(pfx, "-matrix.mtx.gz"))
  feat_f <- file.path(ext_dir, paste0(pfx, "-features.tsv.gz"))
  bc_f <- file.path(ext_dir, paste0(pfx, "-barcodes.tsv.gz"))
  
  feat <- fread(feat_f, header = FALSE)
  syms <- feat[[2]]
  mat <- readMM(gzfile(mtx_f))
  mat <- as(mat, "CsparseMatrix")
  
  # Cell-level QC (especially critical for GSM8239641_4 which has raw unfiltered droplets)
  ncount <- Matrix::colSums(mat)
  nfeat <- Matrix::colSums(mat > 0)
  mt_idx <- grep("^MT-", syms, ignore.case = TRUE)
  pct_mt <- if (length(mt_idx) > 0) 100 * Matrix::colSums(mat[mt_idx, , drop = FALSE]) / pmax(ncount, 1) else rep(0, ncol(mat))
  
  keep_cells <- (ncount >= 500) & (nfeat >= 200) & (nfeat <= 8000) & (pct_mt < 20)
  mat_qc <- mat[, keep_cells, drop = FALSE]
  cat(sprintf("  %s (%s): raw_barcodes=%d -> qc_cells=%d | median_UMI=%.0f | median_genes=%.0f\n",
              donors$gsm[i], donors$group[i], ncol(mat), ncol(mat_qc),
              median(ncount[keep_cells]), median(nfeat[keep_cells])))
  
  qc_rows[[i]] <- data.frame(
    gsm = donors$gsm[i], group = donors$group[i],
    raw_barcodes = ncol(mat), qc_cells = ncol(mat_qc),
    median_umi = median(ncount[keep_cells]), median_genes = median(nfeat[keep_cells])
  )
  
  # Sum pseudobulk by unique symbol
  rs <- Matrix::rowSums(mat_qc)
  dt_pb <- data.table(symbol = syms, count = as.numeric(rs))
  dt_pb <- dt_pb[, .(count = sum(count)), by = symbol]
  pb_list[[donors$gsm[i]]] <- dt_pb
}

qc_df <- rbindlist(qc_rows)
fwrite(qc_df, file.path(out_dir, "GSE266026_donor_qc.csv"))

# Merge into donor pseudobulk matrix (genes x 7 donors)
all_syms <- Reduce(intersect, lapply(pb_list, function(x) x$symbol))
pb_mat <- matrix(0, nrow = length(all_syms), ncol = nrow(donors),
                 dimnames = list(all_syms, donors$gsm))
for (g in donors$gsm) {
  dt <- pb_list[[g]]
  pb_mat[, g] <- dt$count[match(all_syms, dt$symbol)]
}
fwrite(as.data.table(pb_mat, keep.rownames = "symbol"), file.path(out_dir, "GSE266026_whole_nerve_pseudobulk.csv"))

cat("\n=== 2. ALIGNING WITH GSE250152 PRIMARY DEGs (2,277 DEGs) ===\n")
res250 <- fread(file.path(PROJ, "results/g3_signal/GSE250152_DESeq2_primary.csv"))
# Filter GSE266026 expressed genes in common universe with GSE250152 (already blacklisted in res250!)
keep_266 <- rowSums(pb_mat >= 10) >= 3
U <- intersect(res250$gene, rownames(pb_mat)[keep_266])
cat(sprintf("Common expressed blacklisted-clean gene universe |U| = %d\n", length(U)))

# Run DESeq2 on 7-donor pseudobulk (4 DPN vs 3 TLA)
donors$group <- factor(donors$group, levels = c("TLA", "DPN"))
rownames(donors) <- donors$gsm
dds266 <- DESeqDataSetFromMatrix(countData = round(pb_mat[U, ]), colData = donors, design = ~ group)
dds266 <- DESeq(dds266, quiet = TRUE)
res266 <- as.data.frame(results(dds266, contrast = c("group", "DPN", "TLA")))
res266$gene <- rownames(res266)
res266$padj[is.na(res266$padj)] <- 1
res266$stat[is.na(res266$stat)] <- 0
cat(sprintf("GSE266026 donor-level pseudobulk (4 DPN vs 3 TLA): BH<=0.05 & |LFC|>=0.5: %d (Up=%d, Dn=%d) | BH<=0.10: %d | nom p<=0.05: %d\n",
            sum(res266$padj <= 0.05 & abs(res266$log2FoldChange) >= 0.5),
            sum(res266$padj <= 0.05 & res266$log2FoldChange >= 0.5),
            sum(res266$padj <= 0.05 & res266$log2FoldChange <= -0.5),
            sum(res266$padj <= 0.10),
            sum(res266$pvalue <= 0.05)))
fwrite(res266, file.path(out_dir, "GSE266026_DESeq2_pseudobulk_DPNvsTLA.csv"))

# Cross-cohort concordance with GSE250152
r250 <- res250[match(U, gene)]
r266 <- res266[U, ]
rho_obs <- cor(r250$stat, r266$stat, method = "spearman")
cat(sprintf("\n=== 3. ROUTE A CONVERGENCE: GSE250152 (Compression) vs GSE266026 (DPN Tibial Nerve) ===\n"))
cat(sprintf("Observed genome-wide Spearman rho_t (|U|=%d): %.4f\n", length(U), rho_obs))

# TLA IEG-filtered sensitivity (ARG-07)
iegs <- c("FOS", "FOSB", "JUN", "JUNB", "JUND", "EGR1", "EGR2", "HSPA1A", "HSPA1B", "HSP90AA1", "ATF3", "IER2", "NR4A1", "DUSP1")
U_noieg <- setdiff(U, iegs)
rho_noieg <- cor(res250[match(U_noieg, gene)]$stat, res266[U_noieg, "stat"], method = "spearman")
cat(sprintf("IEG-filtered sensitivity Spearman rho_t: %.4f\n", rho_noieg))

# Directional fgsea of locked GSE250152 Up/Down sets in GSE266026 Wald z
up250 <- U[r250$padj <= 0.05 & r250$log2FoldChange >= 0.50]
dn250 <- U[r250$padj <= 0.05 & r250$log2FoldChange <= -0.50]
up250_top <- U[order(r250$stat, decreasing = TRUE)[1:min(250, length(up250))]]
dn250_top <- U[order(r250$stat, decreasing = FALSE)[1:min(250, length(dn250))]]
stats266 <- setNames(r266$stat, U)
fg <- fgsea(pathways = list(Comp_Up_All = up250, Comp_Down_All = dn250, Comp_Up_Top250 = up250_top, Comp_Down_Top250 = dn250_top),
            stats = stats266, nPermSimple = 10000)
print(fg[, .(pathway, size, NES, pval, padj)])

# EXACT EXHAUSTIVE PERMUTATION OVER ALL C(7,3) = 35 DONOR ASSIGNMENTS (ARG-07!)
cat("\n=== 4. EXACT EXHAUSTIVE DONOR PERMUTATION (ALL 35 ASSIGNMENTS) ===\n")
dge <- calcNormFactors(DGEList(counts = pb_mat[U, ]))
lcpm <- cpm(dge, log = TRUE, prior.count = 2)
combs <- combn(7, 4) # 35 combinations of 4 DPN vs 3 TLA
rho_exact <- numeric(ncol(combs))
score_diff_exact <- numeric(ncol(combs))

# Donor-level composite program score (mean z-score of Comp_Up_Top250 minus Comp_Down_Top250)
z_lcpm <- t(scale(t(lcpm)))
comp_score <- colMeans(z_lcpm[up250_top, , drop = FALSE]) - colMeans(z_lcpm[dn250_top, , drop = FALSE])
cat("Donor-level Compression Program Score (DPN 1-4 vs TLA 5-7):\n")
print(round(setNames(comp_score, paste0(donors$gsm, "_", donors$group)), 3))

for (k in seq_len(ncol(combs))) {
  dpn_ix <- combs[, k]
  tla_ix <- setdiff(1:7, dpn_ix)
  # limma moderated t for speed & exactness
  g_k <- factor(ifelse(1:7 %in% dpn_ix, "DPN", "TLA"), levels = c("TLA", "DPN"))
  fit_k <- eBayes(lmFit(lcpm, model.matrix(~ g_k)))
  tk <- fit_k$t[, 2]
  rho_exact[k] <- cor(r250$stat, tk, method = "spearman")
  score_diff_exact[k] <- mean(comp_score[dpn_ix]) - mean(comp_score[tla_ix])
}
# Index 1 is the observed assignment (1,2,3,4 = DPN)
rho_obs_limma <- rho_exact[1]
score_obs <- score_diff_exact[1]
p_rho_1s <- mean(rho_exact >= rho_obs_limma)
p_rho_2s <- mean(abs(rho_exact) >= abs(rho_obs_limma))
p_score_1s <- mean(score_diff_exact >= score_obs)
p_score_2s <- mean(abs(score_diff_exact) >= abs(score_obs))

# Hedges' g for donor-level composite score
m1 <- mean(comp_score[1:4]); m0 <- mean(comp_score[5:7])
sd_pool <- sqrt(((3 * var(comp_score[1:4])) + (2 * var(comp_score[5:7]))) / 5)
hedges_g <- ((m1 - m0) / sd_pool) * (1 - 3 / (4 * 5 - 1))

cat(sprintf("\nExact Exhaustive Permutation (N_comb = %d, min one-sided exact p = %.4f):\n", ncol(combs), 1/35))
cat(sprintf("  Genome-wide Spearman rho_t (limma=%.4f, DESeq2=%.4f): exact one-sided p=%.4f, two-sided p=%.4f (rank %d/35)\n",
            rho_obs_limma, rho_obs, p_rho_1s, p_rho_2s, sum(rho_exact >= rho_obs_limma)))
cat(sprintf("  Donor Composite Score diff (obs=%.3f, Hedges' g=%.2f): exact one-sided p=%.4f, two-sided p=%.4f (rank %d/35)\n",
            score_obs, hedges_g, p_score_1s, p_score_2s, sum(score_diff_exact >= score_obs)))
cat("DONE Route A G3!\n")
