#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(hdf5r)
  library(Matrix)
  library(data.table)
  library(DESeq2)
  library(limma)
  library(edgeR)
  library(fgsea)
})

set.seed(20261129)
PROJ <- "."
ext_dir <- file.path(PROJ, "data/processed/GSE285983_raw_extracted")
out_dir <- file.path(PROJ, "results/g3_pillar1_GSE285983")

meta_nuc <- fread(file.path(PROJ, "data/raw/GSE285983/GSE285983_metadata_all.csv.gz"))
meta_nuc[, base_bc := sub("^.*_", "", barcode)]
meta_nuc[, is_sc := grepl("sc", tolower(cluster))]
donor_meta <- unique(meta_nuc[, .(sample, level2, sex, age, center)])
donor_meta[, pnp := factor(ifelse(level2 == "CTRL", "CTRL", "PNP"), levels = c("CTRL", "PNP"))]
setorder(donor_meta, sample)

read_10x_h5_fast <- function(path) {
  f <- H5File$new(path, mode = "r"); on.exit(f$close_all())
  g <- f[["matrix"]]
  m <- new("dgCMatrix", i = as.integer(g[["indices"]][]), p = as.integer(g[["indptr"]][]),
           x = as.numeric(g[["data"]][]), Dim = as.integer(g[["shape"]][]))
  list(mat = m, barcodes = g[["barcodes"]][], genes = g[["features"]][["name"]][])
}

h5_files <- sort(list.files(ext_dir, pattern = "\\.h5$", full.names = TRUE))
sc_list <- list(); genes_ref <- NULL
for (hf in h5_files) {
  s_id <- strsplit(basename(hf), "_")[[1]][2]
  obj <- read_10x_h5_fast(hf)
  if (is.null(genes_ref)) genes_ref <- obj$genes
  sub_m <- meta_nuc[sample == s_id & is_sc == TRUE]
  ix <- match(obj$barcodes, sub_m$barcode)
  if (sum(!is.na(ix)) < 50) ix <- match(obj$barcodes, sub_m$base_bc)
  keep <- which(!is.na(ix))
  sc_list[[s_id]] <- Matrix::rowSums(obj$mat[, keep, drop = FALSE])
}
mat_raw <- do.call(cbind, sc_list)
dt <- data.table(gene = genes_ref, mat_raw)[, lapply(.SD, sum), by = gene]
pb_sc <- as.matrix(dt[, -1, with = FALSE]); rownames(pb_sc) <- dt$gene
pb_sc <- pb_sc[, donor_meta$sample]
fwrite(as.data.table(pb_sc, keep.rownames = "gene"), file.path(out_dir, "GSE285983_Schwann_pseudobulk.csv"))

res250 <- fread(file.path(PROJ, "results/g3_signal/GSE250152_DESeq2_primary.csv"))
dm <- as.data.frame(donor_meta); rownames(dm) <- dm$sample
dm$sex <- factor(dm$sex); dm$center <- factor(dm$center)

keep_sc <- rowSums(pb_sc >= 5) >= 4
U <- intersect(res250$gene, rownames(pb_sc)[keep_sc])
r250 <- res250[match(U, gene)]

# 1. All 37 donors: Schwann DESeq2 + Stratified Donor Permutation (B=2000)
dds_all <- DESeq(DESeqDataSetFromMatrix(round(pb_sc[U, ]), dm, ~ sex + pnp), quiet = TRUE)
res_sc <- as.data.frame(results(dds_all, contrast = c("pnp", "PNP", "CTRL")))
res_sc$gene <- rownames(res_sc); res_sc$stat[is.na(res_sc$stat)] <- 0; res_sc$padj[is.na(res_sc$padj)] <- 1
fwrite(res_sc, file.path(out_dir, "GSE285983_Schwann_DESeq2_all37.csv"))

run_perm <- function(pb_sub, dm_sub, label, B = 2000) {
  dge <- calcNormFactors(DGEList(counts = pb_sub[U, rownames(dm_sub)]))
  lcpm <- cpm(dge, log = TRUE, prior.count = 2)
  Z <- model.matrix(~ sex, data = dm_sub)
  Q <- qr.Q(qr(Z))
  E_res <- lcpm - tcrossprod(lcpm %*% Q, Q)
  E_ss <- rowSums(E_res^2)
  df_r <- ncol(E_res) - ncol(Z) - 1
  fast_t <- function(y) {
    yr <- y - as.numeric(Q %*% crossprod(Q, y))
    yss <- sum(yr^2)
    if (yss < 1e-10) return(rep(0, nrow(E_res)))
    b <- as.numeric(E_res %*% yr) / yss
    rss <- pmax(E_ss - b^2 * yss, 1e-12)
    b / sqrt((rss / df_r) / yss)
  }
  y0 <- as.integer(dm_sub$pnp == "PNP")
  t_obs <- fast_t(y0)
  rho_obs <- cor(r250$stat, t_obs, method = "spearman")
  K <- 250
  tu250 <- order(r250$stat, decreasing = TRUE)[1:K]
  td250 <- order(r250$stat, decreasing = FALSE)[1:K]
  calc_or <- function(i1, i2, N) { a <- length(intersect(i1, i2)); b <- length(i1)-a; c <- length(i2)-a; d <- N-a-b-c; ((a+0.5)*(d+0.5))/((b+0.5)*(c+0.5)) }
  oru_obs <- calc_or(tu250, order(t_obs, decreasing = TRUE)[1:K], length(U))
  ord_obs <- calc_or(td250, order(t_obs, decreasing = FALSE)[1:K], length(U))

  rho_p <- numeric(B); oru_p <- numeric(B); ord_p <- numeric(B)
  st <- droplevels(dm_sub$sex)
  for (b in seq_len(B)) {
    yp <- y0
    for (lv in levels(st)) { ix <- which(st == lv); if (length(ix) > 1) yp[ix] <- sample(y0[ix]) }
    tp <- fast_t(yp)
    rho_p[b] <- cor(r250$stat, tp, method = "spearman")
    oru_p[b] <- calc_or(tu250, order(tp, decreasing = TRUE)[1:K], length(U))
    ord_p[b] <- calc_or(td250, order(tp, decreasing = FALSE)[1:K], length(U))
  }
  p_rho <- (sum(abs(rho_p) >= abs(rho_obs)) + 1) / (B + 1)
  p_oru <- (sum(oru_p >= oru_obs) + 1) / (B + 1)
  p_ord <- (sum(ord_p >= ord_obs) + 1) / (B + 1)
  q_fam <- p.adjust(c(p_oru, p_ord, p_rho), method = "BH")
  cat(sprintf("\n=== %s (n=%d: %d PNP vs %d CTRL, B=%d) ===\n", label, nrow(dm_sub), sum(y0==1), sum(y0==0), B))
  cat(sprintf("  rho_t=%.4f | two-sided p_perm=%.4f (BH q=%.4f) | null 95%%=[%.4f, %.4f]\n",
              rho_obs, p_rho, q_fam[3], quantile(rho_p, 0.025), quantile(rho_p, 0.975)))
  cat(sprintf("  OR_up (Top-%d)=%.3f | p_perm=%.4f (BH q=%.4f)\n", K, oru_obs, p_oru, q_fam[1]))
  cat(sprintf("  OR_dn (Top-%d)=%.3f | p_perm=%.4f (BH q=%.4f)\n", K, ord_obs, p_ord, q_fam[2]))
}

run_perm(pb_sc, dm, "SCHWANN ALL-37 DONORS", B = 2000)

# 2. Within-Essen center-unconfounded sensitivity (11 PNP vs 4 CTRL — ZERO center confounding!)
dm_essen <- dm[dm$center == "Essen", ]
dds_es <- DESeq(DESeqDataSetFromMatrix(round(pb_sc[U, rownames(dm_essen)]), dm_essen, ~ sex + pnp), quiet = TRUE)
res_es <- as.data.frame(results(dds_es, contrast = c("pnp", "PNP", "CTRL")))
res_es$stat[is.na(res_es$stat)] <- 0
cat(sprintf("\nWithin-Essen Schwann DESeq2 (11 PNP vs 4 CTRL): rho_t vs GSE250152 = %+.4f | rho_t vs All-37 Schwann = %+.4f\n",
            cor(r250$stat, res_es[U, "stat"], method = "spearman"),
            cor(res_sc[U, "stat"], res_es[U, "stat"], method = "spearman")))
run_perm(pb_sc, dm_essen, "SCHWANN WITHIN-ESSEN (ZERO CENTER CONFOUNDING)", B = 2000)

# 3. Print top 20 Concordant-Up and top 20 Concordant-Down Schwann x Compression genes!
comb <- data.table(gene = U, stat250 = r250$stat, lfc250 = r250$log2FoldChange, q250 = r250$padj,
                   stat_sc = res_sc[U, "stat"], lfc_sc = res_sc[U, "log2FoldChange"], q_sc = res_sc[U, "padj"])
conc_up <- comb[q250 <= 0.05 & lfc250 >= 0.5 & q_sc <= 0.05 & lfc_sc >= 0.5][order(-(stat250 + stat_sc))]
conc_dn <- comb[q250 <= 0.05 & lfc250 <= -0.5 & q_sc <= 0.05 & lfc_sc <= -0.5][order(stat250 + stat_sc)]
cat(sprintf("\nStrict BH q<=0.05 & |LFC|>=0.5 Concordant Schwann x Compression Genes: Up=%d, Down=%d\n", nrow(conc_up), nrow(conc_dn)))
cat("Top Concordant-UP:", paste(head(conc_up$gene, 20), collapse = ", "), "\n")
cat("Top Concordant-DN:", paste(head(conc_dn$gene, 20), collapse = ", "), "\n")
fwrite(conc_up, file.path(out_dir, "Schwann_x_Compression_Concordant_UP.csv"))
fwrite(conc_dn, file.path(out_dir, "Schwann_x_Compression_Concordant_DN.csv"))
