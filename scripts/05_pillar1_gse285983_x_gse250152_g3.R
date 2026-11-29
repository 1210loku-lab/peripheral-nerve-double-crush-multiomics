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
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cat("=== 1. READING GSE285983 CURATED METADATA (365,708 NUCLEI) ===\n")
meta_nuc <- fread(file.path(PROJ, "data/raw/GSE285983/GSE285983_metadata_all.csv.gz"))
meta_nuc[, base_bc := sub("^.*_", "", barcode)]
to_macro <- function(cl) {
  u <- tolower(cl)
  fifelse(grepl("sc", u), "Schwann",
  fifelse(grepl("peri|endo|epi|fib", u), "Stromal_Perineurial",
  fifelse(grepl("macro|myel|tcell|bcell|nk|mast|dc|lymph|immune|plasma|^t$|^b$", u), "Immune_Macrophage",
  fifelse(grepl("ec|pc|vasc|vsmc|smooth", u), "Vascular", "Other"))))
}
meta_nuc[, macro := to_macro(cluster)]
cat("Macro-compartment counts:\n")
print(meta_nuc[, .N, by = macro][order(-N)])

# Donor metadata
donor_meta <- unique(meta_nuc[, .(sample, level2, sex, age, center, disease_duration_in_months)])
donor_meta[, pnp := factor(ifelse(level2 == "CTRL", "CTRL", "PNP"), levels = c("CTRL", "PNP"))]
setorder(donor_meta, sample)
cat("\nDonor breakdown by level2 x center:\n")
print(table(donor_meta$level2, donor_meta$center))

# Cell-type proportions per donor
prop_dt <- dcast(meta_nuc[, .N, by = .(sample, macro)], sample ~ macro, value.var = "N", fill = 0)
prop_dt <- merge(donor_meta, prop_dt, by = "sample")
fwrite(prop_dt, file.path(out_dir, "GSE285983_donor_metadata_and_props.csv"))

# 2. Build 37-donor whole-nerve & 4-macro-compartment pseudobulk from H5 files
h5_files <- sort(list.files(ext_dir, pattern = "\\.h5$", full.names = TRUE))
cat(sprintf("\nReading %d CellBender H5 files...\n", length(h5_files)))

read_10x_h5_fast <- function(path) {
  f <- H5File$new(path, mode = "r")
  on.exit(f$close_all())
  g <- f[["matrix"]]
  dat <- g[["data"]][]
  idx <- g[["indices"]][]
  ptr <- g[["indptr"]][]
  shp <- g[["shape"]][]
  bcs <- g[["barcodes"]][]
  genes <- g[["features"]][["name"]][]
  m <- new("dgCMatrix", i = as.integer(idx), p = as.integer(ptr), x = as.numeric(dat), Dim = as.integer(shp))
  list(mat = m, barcodes = bcs, genes = genes)
}

macros <- c("Schwann", "Stromal_Perineurial", "Immune_Macrophage", "Vascular")
whole_list <- list()
macro_lists <- setNames(lapply(macros, function(x) list()), macros)
genes_ref <- NULL

for (hf in h5_files) {
  s_id <- strsplit(basename(hf), "_")[[1]][2]
  obj <- read_10x_h5_fast(hf)
  if (is.null(genes_ref)) genes_ref <- obj$genes
  sub_m <- meta_nuc[sample == s_id]
  # Match either raw barcode or base_bc
  ix <- match(obj$barcodes, sub_m$barcode)
  if (sum(!is.na(ix)) < 100) ix <- match(obj$barcodes, sub_m$base_bc)
  keep <- which(!is.na(ix))
  mc_vec <- sub_m$macro[ix[keep]]
  mat_k <- obj$mat[, keep, drop = FALSE]
  whole_list[[s_id]] <- Matrix::rowSums(mat_k)
  for (mc in macros) {
    k_mc <- which(mc_vec == mc)
    if (length(k_mc) > 0) {
      macro_lists[[mc]][[s_id]] <- Matrix::rowSums(mat_k[, k_mc, drop = FALSE])
    } else {
      macro_lists[[mc]][[s_id]] <- rep(0, nrow(mat_k))
    }
  }
}

# Aggregate duplicate gene symbols cleanly
collapse_pb <- function(lst, genes) {
  mat <- do.call(cbind, lst)
  dt <- data.table(gene = genes, mat)
  dt <- dt[, lapply(.SD, sum), by = gene]
  m <- as.matrix(dt[, -1, with = FALSE])
  rownames(m) <- dt$gene
  m[, donor_meta$sample]
}

pb_whole <- collapse_pb(whole_list, genes_ref)
cat(sprintf("Built whole-nerve pseudobulk: %d genes x %d donors\n", nrow(pb_whole), ncol(pb_whole)))
fwrite(as.data.table(pb_whole, keep.rownames = "gene"), file.path(out_dir, "GSE285983_whole_nerve_pseudobulk.csv"))

# 3. Pillar 1 G3: Compare GSE285983 (33 PNP vs 4 CTRL, adj sex + center) vs GSE250152 (22 Compression vs 11 CTRL, 2,277 DEGs!)
cat("\n=== 3. PILLAR 1 G3: GSE285983 (33 PNP vs 4 CTRL) x GSE250152 (Compression vs CTRL) ===\n")
res250 <- fread(file.path(PROJ, "results/g3_signal/GSE250152_DESeq2_primary.csv"))
dm_df <- as.data.frame(donor_meta)
rownames(dm_df) <- dm_df$sample
dm_df$sex <- factor(dm_df$sex)
dm_df$center <- factor(dm_df$center)

# Check if CTRL is spread across centers or single center
cat("CTRL vs PNP by center:\n")
print(table(dm_df$pnp, dm_df$center))
use_center <- all(rowSums(table(dm_df$pnp, dm_df$center) > 0) >= 2)
des_form <- if (use_center) ~ sex + center + pnp else ~ sex + pnp
cat("Primary DESeq2 design for GSE285983:", deparse(des_form), "\n")

keep_285 <- rowSums(pb_whole >= 10) >= 4
U <- intersect(res250$gene, rownames(pb_whole)[keep_285])
cat(sprintf("Common blacklisted-clean gene universe |U| = %d\n", length(U)))

dds285 <- DESeqDataSetFromMatrix(countData = round(pb_whole[U, ]), colData = dm_df, design = des_form)
dds285 <- DESeq(dds285, quiet = TRUE)
res285 <- as.data.frame(results(dds285, contrast = c("pnp", "PNP", "CTRL")))
res285$gene <- rownames(res285)
res285$padj[is.na(res285$padj)] <- 1
res285$stat[is.na(res285$stat)] <- 0
n285 <- sum(res285$padj <= 0.05 & abs(res285$log2FoldChange) >= 0.5)
cat(sprintf("GSE285983 Whole-Nerve Pseudobulk DEGs (BH<=0.05 & |LFC|>=0.5): total=%d (Up=%d, Dn=%d)\n",
            n285, sum(res285$padj <= 0.05 & res285$log2FoldChange >= 0.5),
            sum(res285$padj <= 0.05 & res285$log2FoldChange <= -0.5)))
fwrite(res285, file.path(out_dir, "GSE285983_whole_nerve_DESeq2_PNPvsCTRL.csv"))

r250 <- res250[match(U, gene)]
r285 <- res285[U, ]
rho_obs <- cor(r250$stat, r285$stat, method = "spearman")
cat(sprintf("\nObserved Genome-Wide Spearman rho_t (Compression vs Polyneuropathy, |U|=%d): %.4f\n", length(U), rho_obs))

# Bidirectional fgsea
up250 <- U[r250$padj <= 0.05 & r250$log2FoldChange >= 0.50]
dn250 <- U[r250$padj <= 0.05 & r250$log2FoldChange <= -0.50]
up250_top <- U[order(r250$stat, decreasing = TRUE)[1:min(250, length(up250))]]
dn250_top <- U[order(r250$stat, decreasing = FALSE)[1:min(250, length(dn250))]]
fg <- fgsea(pathways = list(Comp_Up_All = up250, Comp_Down_All = dn250, Comp_Up_Top250 = up250_top, Comp_Down_Top250 = dn250_top),
            stats = setNames(r285$stat, U), nPermSimple = 10000)
print(fg[, .(pathway, size, NES, pval, padj)])

# Stratified donor permutation (B=1000, preserving sex strata)
dge <- calcNormFactors(DGEList(counts = pb_whole[U, ]))
lcpm <- cpm(dge, log = TRUE, prior.count = 2)
Z <- model.matrix(if (use_center) ~ sex + center else ~ sex, data = dm_df)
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
y0 <- as.integer(dm_df$pnp == "PNP")
t_obs_f <- fast_t(y0)
rho_f_obs <- cor(r250$stat, t_obs_f, method = "spearman")
K <- 250
top_u250 <- order(r250$stat, decreasing = TRUE)[1:K]
top_d250 <- order(r250$stat, decreasing = FALSE)[1:K]
calc_or <- function(i1, i2, N) { a <- length(intersect(i1, i2)); b <- length(i1)-a; c <- length(i2)-a; d <- N-a-b-c; ((a+0.5)*(d+0.5))/((b+0.5)*(c+0.5)) }
or_u_obs <- calc_or(top_u250, order(t_obs_f, decreasing = TRUE)[1:K], length(U))
or_d_obs <- calc_or(top_d250, order(t_obs_f, decreasing = FALSE)[1:K], length(U))

B <- 1000
strata <- dm_df$sex
rho_p <- numeric(B); oru_p <- numeric(B); ord_p <- numeric(B)
for (b in seq_len(B)) {
  yp <- y0
  for (lv in levels(strata)) { ix <- which(strata == lv); if (length(ix) > 1) yp[ix] <- sample(y0[ix]) }
  tp <- fast_t(yp)
  rho_p[b] <- cor(r250$stat, tp, method = "spearman")
  oru_p[b] <- calc_or(top_u250, order(tp, decreasing = TRUE)[1:K], length(U))
  ord_p[b] <- calc_or(top_d250, order(tp, decreasing = FALSE)[1:K], length(U))
}
p_rho <- (sum(abs(rho_p) >= abs(rho_f_obs)) + 1) / (B + 1)
p_oru <- (sum(oru_p >= or_u_obs) + 1) / (B + 1)
p_ord <- (sum(ord_p >= or_d_obs) + 1) / (B + 1)
q_fam <- p.adjust(c(p_oru, p_ord, p_rho), method = "BH")
cat(sprintf("\n=== PILLAR 1 STRATIFIED DONOR PERMUTATION (B=%d) ===\n", B))
cat(sprintf("  rho_t (DESeq2=%.4f, limma-fast=%.4f): two-sided p_perm=%.4f (BH q=%.4f) | null 95%%=[%.4f, %.4f]\n",
            rho_obs, rho_f_obs, p_rho, q_fam[3], quantile(rho_p, 0.025), quantile(rho_p, 0.975)))
cat(sprintf("  OR_up (Top-%d, obs=%.3f): p_perm=%.4f (BH q=%.4f)\n", K, or_u_obs, p_oru, q_fam[1]))
cat(sprintf("  OR_dn (Top-%d, obs=%.3f): p_perm=%.4f (BH q=%.4f)\n", K, or_d_obs, p_ord, q_fam[2]))

# 4. Also check per-compartment pseudobulk convergence!
cat("\n=== 4. PER-COMPARTMENT PSEUDOBULK CONVERGENCE WITH GSE250152 ===\n")
for (mc in macros) {
  pb_m <- collapse_pb(macro_lists[[mc]], genes_ref)
  km <- rowSums(pb_m >= 5) >= 4
  Um <- intersect(res250$gene, rownames(pb_m)[km])
  ddsm <- DESeqDataSetFromMatrix(countData = round(pb_m[Um, ]), colData = dm_df, design = des_form)
  ddsm <- DESeq(ddsm, quiet = TRUE)
  resm <- as.data.frame(results(ddsm, contrast = c("pnp", "PNP", "CTRL")))
  resm$stat[is.na(resm$stat)] <- 0
  resm$padj[is.na(resm$padj)] <- 1
  rhom <- cor(res250[match(Um, gene)]$stat, resm[Um, "stat"], method = "spearman")
  fgm <- fgsea(pathways = list(Up250 = intersect(up250_top, Um), Dn250 = intersect(dn250_top, Um)),
               stats = setNames(resm[Um, "stat"], Um), nPermSimple = 5000)
  cat(sprintf("  %-20s | |U|=%5d | DEGs(q<=0.05)=%4d | rho_t=%+.4f | NES_Up=%+.2f(p=%.3g) | NES_Dn=%+.2f(p=%.3g)\n",
              mc, length(Um), sum(resm$padj <= 0.05 & abs(resm$log2FoldChange) >= 0.5), rhom,
              fgm[pathway=="Up250", NES], fgm[pathway=="Up250", pval],
              fgm[pathway=="Dn250", NES], fgm[pathway=="Dn250", pval]))
}
cat("\nDONE Pillar 1 G3!\n")
