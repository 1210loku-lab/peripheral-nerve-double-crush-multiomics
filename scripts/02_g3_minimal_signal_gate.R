#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(DESeq2)
  library(limma)
  library(edgeR)
  library(fgsea)
  library(org.Hs.eg.db)
  library(AnnotationDbi)
})

set.seed(20261129)
PROJ <- "."
out_dir <- file.path(PROJ, "results/g3_signal")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# 1. Helper to parse GEO series matrix metadata
parse_series_meta <- function(gz_path) {
  lines <- readLines(gzfile(gz_path), warn = FALSE)
  get_row <- function(prefix) {
    idx <- grep(paste0("^", prefix), lines)
    if (length(idx) == 0) return(NULL)
    lapply(idx, function(i) {
      parts <- strsplit(lines[i], "\t")[[1]][-1]
      gsub('^"|"$', "", parts)
    })
  }
  df <- data.frame(
    gsm = get_row("!Sample_geo_accession")[[1]],
    title = get_row("!Sample_title")[[1]],
    stringsAsFactors = FALSE
  )
  chars <- get_row("!Sample_characteristics_ch1")
  for (k in seq_along(chars)) {
    v <- chars[[k]]
    nm <- sub(":.*$", "", v[1])
    nm <- tolower(gsub("[^a-zA-Z0-9]+", "_", trimws(nm)))
    df[[nm]] <- trimws(sub("^[^:]+:", "", v))
  }
  df
}

cat("=== LOADING GSE250152 ===\n")
m250 <- parse_series_meta(file.path(PROJ, "data/raw/GSE250152/GSE250152_series_matrix.txt.gz"))
m250$disease <- ifelse(grepl("Morton", m250$disease_state, ignore.case = TRUE), "Compression", "Control")
m250$disease <- factor(m250$disease, levels = c("Control", "Compression"))
m250$sex <- factor(m250$sex)

raw250 <- fread(file.path(PROJ, "data/raw/GSE250152/GSE250152_ens_genes_toc_all.csv.gz"))
ens_ids <- raw250[[1]]
cnt250 <- as.matrix(raw250[, -1, with = FALSE])
rownames(cnt250) <- ens_ids
stopifnot(all(m250$title %in% colnames(cnt250)))
cnt250 <- cnt250[, m250$title]
rownames(m250) <- m250$title

# Map Ensembl -> SYMBOL, CHR, GENETYPE
ann250 <- AnnotationDbi::select(org.Hs.eg.db, keys = unique(ens_ids),
                                keytype = "ENSEMBL",
                                columns = c("SYMBOL", "CHR", "GENETYPE"))
ann250 <- ann250[!is.na(ann250$SYMBOL) & ann250$SYMBOL != "", ]
ann250 <- ann250[!duplicated(ann250$ENSEMBL), ]
# Keep protein-coding
pc_ens <- ann250$ENSEMBL[ann250$GENETYPE == "protein-coding"]
cnt250_pc <- cnt250[rownames(cnt250) %in% pc_ens, , drop = FALSE]
syms250 <- ann250$SYMBOL[match(rownames(cnt250_pc), ann250$ENSEMBL)]
# Collapse duplicate symbols by highest mean count
ord <- order(rowMeans(cnt250_pc), decreasing = TRUE)
cnt250_pc <- cnt250_pc[ord, , drop = FALSE]
syms250 <- syms250[ord]
keep_uniq <- !duplicated(syms250)
cnt250_sym <- cnt250_pc[keep_uniq, , drop = FALSE]
rownames(cnt250_sym) <- syms250[keep_uniq]
cat(sprintf("GSE250152 protein-coding unique symbols: %d x %d\n", nrow(cnt250_sym), ncol(cnt250_sym)))

cat("\n=== LOADING GSE148059 ===\n")
m148 <- parse_series_meta(file.path(PROJ, "data/raw/GSE148059/GSE148059_series_matrix.txt.gz"))
ext_dir <- file.path(PROJ, "data/processed/GSE148059_raw_extracted")
f148 <- list.files(ext_dir, full.names = TRUE)
gsm_from_file <- sub("_.*$", "", basename(f148))
idx_match <- match(m148$gsm, gsm_from_file)
stopifnot(!any(is.na(idx_match)))
f148_ord <- f148[idx_match]

# Read all 77 files
first_dt <- fread(f148_ord[1], header = FALSE)
genes148 <- first_dt[[1]]
mat148 <- matrix(NA_real_, nrow = length(genes148), ncol = nrow(m148),
                 dimnames = list(genes148, m148$gsm))
for (i in seq_along(f148_ord)) {
  dt <- fread(f148_ord[i], header = FALSE)
  stopifnot(identical(dt[[1]], genes148))
  mat148[, i] <- as.numeric(dt[[2]])
}
rownames(m148) <- m148$gsm
cat(sprintf("GSE148059 expression matrix: %d x %d (range: %.2f to %.2f)\n",
            nrow(mat148), ncol(mat148), min(mat148), max(mat148)))

# Genetic sex inference in GSE148059 (ARG-05)
chrY_genes <- intersect(c("RPS4Y1", "DDX3Y", "KDM5D", "UTY"), rownames(mat148))
cat("Found chrY sex markers:", paste(chrY_genes, collapse = ","), "| XIST:", "XIST" %in% rownames(mat148), "\n")
y_score <- colMeans(mat148[chrY_genes, , drop = FALSE])
xist_val <- as.numeric(mat148["XIST", ])
sex_diff <- y_score - xist_val
# Bimodal check via kmeans k=2
km <- kmeans(cbind(y_score, xist_val), centers = 2, nstart = 25)
male_cl <- which.max(tapply(y_score, km$cluster, mean))
m148$sex_inferred <- factor(ifelse(km$cluster == male_cl, "M", "F"))
cat("Sex inference separation (Y_mean - XIST):\n")
cat(sprintf("  Inferred M (n=%d): range [%.2f, %.2f]\n",
            sum(m148$sex_inferred == "M"), min(sex_diff[m148$sex_inferred == "M"]), max(sex_diff[m148$sex_inferred == "M"])))
cat(sprintf("  Inferred F (n=%d): range [%.2f, %.2f]\n",
            sum(m148$sex_inferred == "F"), min(sex_diff[m148$sex_inferred == "F"]), max(sex_diff[m148$sex_inferred == "F"])))
cat("Cross-tab dmfd_class x sex_inferred:\n")
print(table(m148$dmfd_class, m148$sex_inferred))

# Save clean metadata
write.csv(m250, file.path(PROJ, "data/processed/GSE250152_metadata_clean.csv"), row.names = FALSE)
write.csv(m148, file.path(PROJ, "data/processed/GSE148059_metadata_clean.csv"), row.names = FALSE)

# 2. Apply Sensitivity blacklist & common protein-coding gene universe U (ARG-06, ARG-09)
chr_map <- AnnotationDbi::select(org.Hs.eg.db, keys = unique(rownames(cnt250_sym)),
                                 keytype = "SYMBOL", columns = c("CHR", "GENETYPE"))
chr_map <- chr_map[!duplicated(chr_map$SYMBOL), ]
sex_chr_genes <- chr_map$SYMBOL[chr_map$CHR %in% c("X", "Y")]

is_blacklisted <- function(g) {
  grepl("^MT-|^RPL|^RPS|^MALAT1$|^NEAT1$|^ACTA1$|^MYH|^TNNT|^ADIPOQ$|^PLIN1$|^LEP$|^KRT1$|^KRT10$", g) |
    (g %in% sex_chr_genes)
}

# Expression filtering per cohort
keep250 <- rowSums(cnt250_sym >= 10) >= 6 & !is_blacklisted(rownames(cnt250_sym))
g250 <- rownames(cnt250_sym)[keep250]

# GSE148059 is rlog; keep expressed genes (median > 2 & IQR > 0.1) & protein-coding & not blacklisted
g148_pc <- intersect(rownames(mat148), rownames(cnt250_sym))
mat148_sub <- mat148[g148_pc, , drop = FALSE]
keep148 <- apply(mat148_sub, 1, median) > 2 & apply(mat148_sub, 1, IQR) > 0.05 & !is_blacklisted(rownames(mat148_sub))
g148 <- rownames(mat148_sub)[keep148]

U <- intersect(g250, g148)
cat(sprintf("\nCommon expressed protein-coding gene universe |U| = %d (G250=%d, G148=%d)\n",
            length(U), length(g250), length(g148)))
stopifnot(length(U) >= 10000)

# 3. Primary DE Model 1: GSE250152 (DESeq2, ~ sex + disease, unshrunk Wald z)
cat("\n=== RUNNING PRIMARY DE: GSE250152 (DESeq2 ~ sex + disease) ===\n")
dds250 <- DESeqDataSetFromMatrix(countData = round(cnt250_sym[U, ]), colData = m250, design = ~ sex + disease)
dds250 <- DESeq(dds250, quiet = TRUE)
res250 <- as.data.frame(results(dds250, contrast = c("disease", "Compression", "Control")))
res250$gene <- rownames(res250)
res250$padj[is.na(res250$padj)] <- 1
res250$stat[is.na(res250$stat)] <- 0
n250_05 <- sum(res250$padj <= 0.05 & abs(res250$log2FoldChange) >= 0.50)
n250_05_up <- sum(res250$padj <= 0.05 & res250$log2FoldChange >= 0.50)
n250_05_dn <- sum(res250$padj <= 0.05 & res250$log2FoldChange <= -0.50)
cat(sprintf("GSE250152 DEGs (BH q<=0.05 & |log2FC|>=0.50): total=%d (Up=%d, Down=%d)\n",
            n250_05, n250_05_up, n250_05_dn))
write.csv(res250, file.path(out_dir, "GSE250152_DESeq2_primary.csv"), row.names = FALSE)

# Female-only sensitivity in GSE250152 (18F vs 4F)
m250_f <- m250[m250$sex == "F", ]
dds250_f <- DESeqDataSetFromMatrix(countData = round(cnt250_sym[U, rownames(m250_f)]), colData = m250_f, design = ~ disease)
dds250_f <- DESeq(dds250_f, quiet = TRUE)
res250_f <- as.data.frame(results(dds250_f, contrast = c("disease", "Compression", "Control")))
cor_f <- cor(res250$stat, res250_f$stat, method = "spearman", use = "complete.obs")
cat(sprintf("GSE250152 Female-only sensitivity Spearman rho vs primary: %.3f\n", cor_f))

# 4. Primary DE Model 2: GSE148059 (limma robust=TRUE, Degenerator vs Regenerator n=49, ~ dmfd_class + clustered_group + sex_inferred)
cat("\n=== RUNNING PRIMARY DE: GSE148059 (limma robust=TRUE, Deg vs Reg n=49) ===\n")
m148_49 <- m148[m148$dmfd_class %in% c("Regenerator", "Degenerator"), ]
m148_49$dmfd_class <- factor(m148_49$dmfd_class, levels = c("Regenerator", "Degenerator"))
m148_49$clustered_group <- factor(m148_49$clustered_group)
expr148_49 <- mat148[U, rownames(m148_49)]

des148 <- model.matrix(~ dmfd_class + clustered_group + sex_inferred, data = m148_49)
fit148 <- eBayes(lmFit(expr148_49, des148), robust = TRUE)
res148 <- topTable(fit148, coef = "dmfd_classDegenerator", number = Inf, sort.by = "none")
res148$gene <- rownames(res148)
n148_05 <- sum(res148$adj.P.Val <= 0.05 & abs(res148$logFC) >= 0.50)
n148_05_anyfc <- sum(res148$adj.P.Val <= 0.05)
n148_10_anyfc <- sum(res148$adj.P.Val <= 0.10)
n148_p05 <- sum(res148$P.Value <= 0.05)
cat(sprintf("GSE148059 (Deg vs Reg, n=49): BH<=0.05 & |logFC|>=0.5: %d | BH<=0.05 (any FC): %d | BH<=0.10: %d | nominal p<=0.05: %d\n",
            n148_05, n148_05_anyfc, n148_10_anyfc, n148_p05))
write.csv(res148, file.path(out_dir, "GSE148059_limma_DegVsReg_primary.csv"), row.names = FALSE)

# Also check full n=77 ordinal trend (Reg=0, Int=1, Deg=2)
m148$dmfd_ord <- c(Regenerator = 0, Intermediate = 1, Degenerator = 2)[m148$dmfd_class]
m148$clustered_group <- factor(m148$clustered_group)
des148_77 <- model.matrix(~ dmfd_ord + clustered_group + sex_inferred, data = m148)
fit148_77 <- eBayes(lmFit(mat148[U, rownames(m148)], des148_77), robust = TRUE)
res148_77 <- topTable(fit148_77, coef = "dmfd_ord", number = Inf, sort.by = "none")
cat(sprintf("GSE148059 (Full n=77 ordinal trend): BH<=0.05: %d | BH<=0.10: %d | nominal p<=0.05: %d\n",
            sum(res148_77$adj.P.Val <= 0.05), sum(res148_77$adj.P.Val <= 0.10), sum(res148_77$P.Value <= 0.05)))
write.csv(res148_77, file.path(out_dir, "GSE148059_limma_ordinal77.csv"), row.names = TRUE)

# 5. Gate 3B: Cross-cohort concordance (observed) + Stratified Donor Permutation (B=500 fast-fail first!)
cat("\n=== GATE 3B: CROSS-COHORT CONCORDANCE & STRATIFIED DONOR PERMUTATION (B=500 fast-fail) ===\n")
t250 <- res250[U, "stat"]
t148 <- res148[U, "t"]
rho_obs <- cor(t250, t148, method = "spearman")
cat(sprintf("Observed genome-wide Spearman rho_t (Compression vs DPN-Degenerator, |U|=%d): %.4f\n", length(U), rho_obs))

# Also check directional GSEA (GSE250152 locked Up/Down sets enriched in GSE148059 t-stats)
up250 <- U[res250[U, "padj"] <= 0.05 & res250[U, "log2FoldChange"] >= 0.50]
dn250 <- U[res250[U, "padj"] <= 0.05 & res250[U, "log2FoldChange"] <= -0.50]
# Top 200 Up / Down by stat if huge
up250_top <- U[order(t250, decreasing = TRUE)[1:min(250, length(up250))]]
dn250_top <- U[order(t250, decreasing = FALSE)[1:min(250, length(dn250))]]
stats148 <- setNames(t148, U)
fg <- fgsea(pathways = list(Comp_Up_All = up250, Comp_Down_All = dn250, Comp_Up_Top250 = up250_top, Comp_Down_Top250 = dn250_top),
            stats = stats148, nPermSimple = 10000)
print(fg[, .(pathway, size, NES, pval, padj)])

# Stratified donor permutation on GSE148059 (preserving clustered_group x sex_inferred strata)
# Testing whether observed rho_obs & bidirectional enrichment exceed donor-label permutation null!
B <- 500
strata148 <- interaction(m148_49$clustered_group, m148_49$sex_inferred, drop = TRUE)
y_orig <- as.integer(m148_49$dmfd_class == "Degenerator")
# Fast residualized limma-equivalent t-stat for permutation
Z148 <- model.matrix(~ clustered_group + sex_inferred, data = m148_49)
Q148 <- qr.Q(qr(Z148))
E_res <- expr148_49 - tcrossprod(expr148_49 %*% Q148, Q148) # genes x 49 residualized
E_res_ss <- rowSums(E_res^2)
df_res <- ncol(E_res) - ncol(Z148) - 1

fast_t <- function(y_vec) {
  y_r <- y_vec - as.numeric(Q148 %*% crossprod(Q148, y_vec))
  y_ss <- sum(y_r^2)
  if (y_ss < 1e-10) return(rep(0, nrow(E_res)))
  beta <- as.numeric(E_res %*% y_r) / y_ss
  rss <- pmax(E_res_ss - beta^2 * y_ss, 1e-12)
  se <- sqrt((rss / df_res) / y_ss)
  beta / se
}

t148_fast_obs <- fast_t(y_orig)
rho_fast_obs <- cor(t250, t148_fast_obs, method = "spearman")
# Fixed-K top 200 overlap (ARG-01)
K <- 200
top_up_250 <- order(t250, decreasing = TRUE)[1:K]
top_dn_250 <- order(t250, decreasing = FALSE)[1:K]
calc_or <- function(idx1, idx2, N) {
  a <- length(intersect(idx1, idx2))
  b <- length(idx1) - a
  c <- length(idx2) - a
  d <- N - a - b - c
  ((a + 0.5) * (d + 0.5)) / ((b + 0.5) * (c + 0.5))
}
or_up_obs <- calc_or(top_up_250, order(t148_fast_obs, decreasing = TRUE)[1:K], length(U))
or_dn_obs <- calc_or(top_dn_250, order(t148_fast_obs, decreasing = FALSE)[1:K], length(U))

rho_perm <- numeric(B)
or_up_perm <- numeric(B)
or_dn_perm <- numeric(B)
for (b in seq_len(B)) {
  y_p <- y_orig
  for (lv in levels(strata148)) {
    ix <- which(strata148 == lv)
    if (length(ix) > 1) y_p[ix] <- sample(y_orig[ix])
  }
  tp <- fast_t(y_p)
  rho_perm[b] <- cor(t250, tp, method = "spearman")
  or_up_perm[b] <- calc_or(top_up_250, order(tp, decreasing = TRUE)[1:K], length(U))
  or_dn_perm[b] <- calc_or(top_dn_250, order(tp, decreasing = FALSE)[1:K], length(U))
}

p_rho <- (sum(abs(rho_perm) >= abs(rho_fast_obs)) + 1) / (B + 1)
p_or_up <- (sum(or_up_perm >= or_up_obs) + 1) / (B + 1)
p_or_dn <- (sum(or_dn_perm >= or_dn_obs) + 1) / (B + 1)
q_fam <- p.adjust(c(p_or_up, p_or_dn, p_rho), method = "BH")

cat(sprintf("\n=== FAST-FAIL STRATIFIED DONOR PERMUTATION SUMMARY (B=%d) ===\n", B))
cat(sprintf("rho_t (obs=%.4f, fast=%.4f): two-sided p_perm=%.4f (BH q=%.4f) | null 95%%=[%.4f, %.4f]\n",
            rho_obs, rho_fast_obs, p_rho, q_fam[3], quantile(rho_perm, 0.025), quantile(rho_perm, 0.975)))
cat(sprintf("OR_up (Top-%d, obs=%.3f): p_perm=%.4f (BH q=%.4f)\n", K, or_up_obs, p_or_up, q_fam[1]))
cat(sprintf("OR_dn (Top-%d, obs=%.3f): p_perm=%.4f (BH q=%.4f)\n", K, or_dn_obs, p_or_dn, q_fam[2]))