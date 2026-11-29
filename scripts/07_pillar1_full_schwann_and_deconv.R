#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(hdf5r)
  library(Matrix)
  library(data.table)
  library(DESeq2)
  library(limma)
  library(edgeR)
  library(fgsea)
  library(BayesPrism)
  library(decoupleR)
  library(org.Hs.eg.db)
  library(AnnotationDbi)
})

set.seed(20261129)
PROJ <- "."
ext_dir <- file.path(PROJ, "data/processed/GSE285983_raw_extracted")
out_dir <- file.path(PROJ, "results/phase2_pillar1")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cat("=== 1. BUILDING GSE285983 SUBTYPE (mySC vs nmSC) & 24-CLUSTER REFERENCE ===\n")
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
donor_meta <- unique(meta_nuc[, .(sample, level2, sex, age, center, disease_duration_in_months)])
donor_meta[, pnp := factor(ifelse(level2 == "CTRL", "CTRL", "PNP"), levels = c("CTRL", "PNP"))]
setorder(donor_meta, sample)

# Exact donor-level cell proportions across 4 macro + mySC/nmSC
prop_macro <- dcast(meta_nuc[, .N, by = .(sample, macro)], sample ~ macro, value.var = "N", fill = 0)
prop_sc <- dcast(meta_nuc[cluster %in% c("mySC", "nmSC"), .N, by = .(sample, cluster)], sample ~ cluster, value.var = "N", fill = 0)
prop_all <- merge(merge(donor_meta, prop_macro, by = "sample"), prop_sc, by = "sample", all.x = TRUE)
prop_all[, total_n := Schwann + Stromal_Perineurial + Immune_Macrophage + Vascular + Other]
prop_all[, `:=`(
  pct_Schwann = 100 * Schwann / total_n,
  pct_mySC = 100 * mySC / total_n,
  pct_nmSC = 100 * nmSC / total_n,
  pct_Stromal = 100 * Stromal_Perineurial / total_n,
  pct_Immune = 100 * Immune_Macrophage / total_n,
  pct_Vascular = 100 * Vascular / total_n
)]
fwrite(prop_all, file.path(out_dir, "GSE285983_donor_proportions_full.csv"))

# Read 37 H5s once to build: mySC pseudobulk, nmSC pseudobulk, and 24-cluster aggregated expression profile (for BayesPrism + Pillar 2 cell-type specificity!)
read_10x_h5_fast <- function(path) {
  f <- H5File$new(path, mode = "r"); on.exit(f$close_all())
  g <- f[["matrix"]]
  m <- new("dgCMatrix", i = as.integer(g[["indices"]][]), p = as.integer(g[["indptr"]][]),
           x = as.numeric(g[["data"]][]), Dim = as.integer(g[["shape"]][]))
  list(mat = m, barcodes = g[["barcodes"]][], genes = g[["features"]][["name"]][])
}

h5_files <- sort(list.files(ext_dir, pattern = "\\.h5$", full.names = TRUE))
mysc_list <- list(); nmsc_list <- list()
clusters_24 <- sort(unique(meta_nuc$cluster))
cl24_sum <- NULL
cl24_ncells <- setNames(integer(length(clusters_24)), clusters_24)
# Also sample up to 150 nuclei per cluster per macro for BayesPrism reference (compact ~3,600 cells)
bp_mats <- list(); bp_labels <- character(0); bp_states <- character(0)
genes_ref <- NULL

for (hf in h5_files) {
  s_id <- strsplit(basename(hf), "_")[[1]][2]
  obj <- read_10x_h5_fast(hf)
  if (is.null(genes_ref)) {
    genes_ref <- obj$genes
    cl24_sum <- matrix(0, nrow = length(genes_ref), ncol = length(clusters_24),
                       dimnames = list(genes_ref, clusters_24))
  }
  sub_m <- meta_nuc[sample == s_id]
  ix <- match(obj$barcodes, sub_m$barcode)
  if (sum(!is.na(ix)) < 100) ix <- match(obj$barcodes, sub_m$base_bc)
  keep <- which(!is.na(ix))
  cl_vec <- sub_m$cluster[ix[keep]]
  mc_vec <- sub_m$macro[ix[keep]]
  mat_k <- obj$mat[, keep, drop = FALSE]

  # mySC & nmSC donor pseudobulk
  k_my <- which(cl_vec == "mySC"); k_nm <- which(cl_vec == "nmSC")
  mysc_list[[s_id]] <- if (length(k_my) > 0) Matrix::rowSums(mat_k[, k_my, drop = FALSE]) else rep(0, nrow(mat_k))
  nmsc_list[[s_id]] <- if (length(k_nm) > 0) Matrix::rowSums(mat_k[, k_nm, drop = FALSE]) else rep(0, nrow(mat_k))

  # 24-cluster sums across all 365,708 nuclei
  for (cl in unique(cl_vec)) {
    kc <- which(cl_vec == cl)
    cl24_sum[, cl] <- cl24_sum[, cl] + Matrix::rowSums(mat_k[, kc, drop = FALSE])
    cl24_ncells[cl] <- cl24_ncells[cl] + length(kc)
  }

  # Subsample ~10 cells per cluster per donor for BayesPrism (excluding "Other")
  sel_idx <- integer(0)
  for (cl in unique(cl_vec[mc_vec != "Other"])) {
    kc <- which(cl_vec == cl)
    sel_idx <- c(sel_idx, if (length(kc) > 8) sample(kc, 8) else kc)
  }
  if (length(sel_idx) > 0) {
    bp_mats[[s_id]] <- mat_k[, sel_idx, drop = FALSE]
    bp_labels <- c(bp_labels, mc_vec[sel_idx])
    bp_states <- c(bp_states, cl_vec[sel_idx])
  }
}

collapse_mat <- function(mat, genes) {
  dt <- data.table(gene = genes, mat)[, lapply(.SD, sum), by = gene]
  m <- as.matrix(dt[, -1, with = FALSE]); rownames(m) <- dt$gene
  m
}

pb_mysc <- collapse_mat(do.call(cbind, mysc_list), genes_ref)[, donor_meta$sample]
pb_nmsc <- collapse_mat(do.call(cbind, nmsc_list), genes_ref)[, donor_meta$sample]
cl24_mat <- collapse_mat(cl24_sum, genes_ref)
fwrite(as.data.table(pb_mysc, keep.rownames = "gene"), file.path(out_dir, "GSE285983_mySC_pseudobulk.csv"))
fwrite(as.data.table(pb_nmsc, keep.rownames = "gene"), file.path(out_dir, "GSE285983_nmSC_pseudobulk.csv"))
fwrite(as.data.table(cl24_mat, keep.rownames = "gene"), file.path(out_dir, "GSE285983_24cluster_counts.csv"))
fwrite(data.table(cluster = names(cl24_ncells), n_nuclei = as.integer(cl24_ncells)),
       file.path(out_dir, "GSE285983_24cluster_ncells.csv"))

# 2. mySC vs nmSC DE & convergence with GSE250152
cat("\n=== 2. mySC vs nmSC SUB-COMPARTMENT CONVERGENCE WITH GSE250152 ===\n")
res250 <- fread(file.path(PROJ, "results/g3_signal/GSE250152_DESeq2_primary.csv"))
dm <- as.data.frame(donor_meta); rownames(dm) <- dm$sample; dm$sex <- factor(dm$sex)
up250_top <- res250[order(-stat)][1:250, gene]
dn250_top <- res250[order(stat)][1:250, gene]

for (nm in c("mySC", "nmSC")) {
  pbm <- if (nm == "mySC") pb_mysc else pb_nmsc
  # Keep donors with >= 5000 total UMI in this sub-compartment
  ok_d <- colSums(pbm) >= 5000
  dm_ok <- dm[ok_d, , drop = FALSE]
  pbm_ok <- pbm[, ok_d, drop = FALSE]
  Um <- intersect(res250$gene, rownames(pbm_ok)[rowSums(pbm_ok >= 5) >= 4])
  ddsm <- DESeq(DESeqDataSetFromMatrix(round(pbm_ok[Um, ]), dm_ok, ~ sex + pnp), quiet = TRUE)
  resm <- as.data.frame(results(ddsm, contrast = c("pnp", "PNP", "CTRL")))
  resm$gene <- rownames(resm); resm$stat[is.na(resm$stat)] <- 0; resm$padj[is.na(resm$padj)] <- 1
  fwrite(resm, file.path(out_dir, paste0("GSE285983_", nm, "_DESeq2.csv")))
  r250_m <- res250[match(Um, gene)]
  rhom <- cor(r250_m$stat, resm[Um, "stat"], method = "spearman")
  fgm <- fgsea(pathways = list(Up250 = intersect(up250_top, Um), Dn250 = intersect(dn250_top, Um)),
               stats = setNames(resm[Um, "stat"], Um), nPermSimple = 5000)
  cat(sprintf("  %-6s (donors=%d: %d PNP vs %d CTRL) | |U|=%d | DEGs=%d | rho_t=%+.4f | NES_Up=%+.2f(p=%.3g) | NES_Dn=%+.2f(p=%.3g)\n",
              nm, nrow(dm_ok), sum(dm_ok$pnp=="PNP"), sum(dm_ok$pnp=="CTRL"), length(Um),
              sum(resm$padj <= 0.05 & abs(resm$log2FoldChange) >= 0.5), rhom,
              fgm[pathway=="Up250", NES], fgm[pathway=="Up250", pval],
              fgm[pathway=="Dn250", NES], fgm[pathway=="Dn250", pval]))
}

# 3. Per-disease-subtype (CTRL, CIAP, CIDP, VN, DPN, PPN, ONIN) 45-gene Schwann Concordant Program Score
cat("\n=== 3. PER-SUBTYPE 45-GENE CONCORDANT SCHWANN PROGRAM GRADIENT ===\n")
pb_sc_dt <- fread(file.path(PROJ, "results/g3_pillar1_GSE285983/GSE285983_Schwann_pseudobulk.csv"))
pb_sc <- as.matrix(pb_sc_dt[, -1, with = FALSE]); rownames(pb_sc) <- pb_sc_dt$gene
dge_sc <- calcNormFactors(DGEList(counts = pb_sc[, donor_meta$sample]))
lcpm_sc <- cpm(dge_sc, log = TRUE, prior.count = 2)
z_sc <- t(scale(t(lcpm_sc)))
up30 <- fread(file.path(PROJ, "results/g3_pillar1_GSE285983/Schwann_x_Compression_Concordant_UP.csv"))$gene
dn15 <- fread(file.path(PROJ, "results/g3_pillar1_GSE285983/Schwann_x_Compression_Concordant_DN.csv"))$gene

prog_df <- copy(donor_meta)
prog_df[, `:=`(
  score_up30 = colMeans(z_sc[intersect(up30, rownames(z_sc)), sample, drop = FALSE]),
  score_dn15 = colMeans(z_sc[intersect(dn15, rownames(z_sc)), sample, drop = FALSE])
)]
prog_df[, score_net45 := score_up30 - score_dn15]
fwrite(prog_df, file.path(out_dir, "GSE285983_donor_45gene_Schwann_scores.csv"))
print(prog_df[, .(n = .N, mean_up30 = round(mean(score_up30), 3),
                  mean_dn15 = round(mean(score_dn15), 3),
                  mean_net45 = round(mean(score_net45), 3)), by = level2][order(-mean_net45)])

# 4. BayesPrism (key=NULL, Argon ARG-06 compliant!) Deconvolution of GSE250152 + Composition-Adjusted Regression (Gate 3C!)
cat("\n=== 4. BAYESPRISM (key=NULL) DECONVOLUTION OF GSE250152 & GATE 3C COMPOSITION ADJUSTMENT ===\n")
raw250 <- fread(file.path(PROJ, "data/raw/GSE250152/GSE250152_ens_genes_toc_all.csv.gz"))
m250 <- fread(file.path(PROJ, "data/processed/GSE250152_metadata_clean.csv"))
ens_ids <- raw250[[1]]
cnt250 <- as.matrix(raw250[, -1, with = FALSE]); rownames(cnt250) <- ens_ids
cnt250 <- cnt250[, m250$title]
ann250 <- AnnotationDbi::select(org.Hs.eg.db, keys = unique(ens_ids), keytype = "ENSEMBL", columns = c("SYMBOL", "GENETYPE"))
ann250 <- ann250[!is.na(ann250$SYMBOL) & ann250$GENETYPE == "protein-coding" & !duplicated(ann250$ENSEMBL), ]
cnt250_pc <- cnt250[rownames(cnt250) %in% ann250$ENSEMBL, , drop = FALSE]
syms250 <- ann250$SYMBOL[match(rownames(cnt250_pc), ann250$ENSEMBL)]
ord <- order(rowMeans(cnt250_pc), decreasing = TRUE)
cnt250_pc <- cnt250_pc[ord, , drop = FALSE]; syms250 <- syms250[ord]
cnt250_sym <- cnt250_pc[!duplicated(syms250), , drop = FALSE]; rownames(cnt250_sym) <- syms250[!duplicated(syms250)]

# Combine sampled snRNA cells for BayesPrism reference
sc_ref_sparse <- do.call(cbind, bp_mats)
# Remove duplicate gene names in sc_ref
keep_g_ref <- !duplicated(genes_ref)
sc_ref_sparse <- sc_ref_sparse[keep_g_ref, , drop = FALSE]
rownames(sc_ref_sparse) <- genes_ref[keep_g_ref]

# Apply Argon ARG-06 blacklist to common genes
common_bp <- intersect(rownames(cnt250_sym), rownames(sc_ref_sparse))
common_bp <- common_bp[!grepl("^MT-|^RPL|^RPS|^MALAT1$|^NEAT1$|^ACTA1$|^MYH|^TNNT|^ADIPOQ$|^PLIN1$|^LEP$|^KRT1$|^KRT10$", common_bp)]
cat(sprintf("BayesPrism reference: %d cells x %d clean protein-coding genes (4 macro-compartments)\n", ncol(sc_ref_sparse), length(common_bp)))

sc_dat_mat <- t(as.matrix(sc_ref_sparse[common_bp, ]))
bk_dat_mat <- t(cnt250_sym[common_bp, ])
# Filter outlier/low-expressed genes via BayesPrism cleanup
sc_clean <- cleanup.genes(input = sc_dat_mat, input.type = "count.matrix", species = "hs",
                          gene.group = c("Rb", "Mrp", "other_Rb", "chrM", "MALAT1", "chrX", "chrY"), exp.cells = 5)
sc_clean_pc <- select.gene.type(sc_clean, gene.type = "protein_coding")
myPrism <- new.prism(reference = sc_clean_pc, mixture = bk_dat_mat, input.type = "count.matrix",
                     cell.type.labels = bp_labels, cell.state.labels = bp_states, key = NULL,
                     outlier.cut = 0.01, outlier.fraction = 0.1)
bp_res <- run.prism(prism = myPrism, n.cores = 4)
theta <- get.fraction(bp = bp_res, which.theta = "final", state.or.type = "type")
theta_df <- cbind(m250[, .(title, gsm, disease, sex)], as.data.frame(theta))
fwrite(theta_df, file.path(out_dir, "GSE250152_BayesPrism_fractions.csv"))

cat("\nGSE250152 BayesPrism Estimated Cell Fractions (Mean % by Group):\n")
for (col in colnames(theta)) {
  v_c <- theta[m250$disease == "Compression", col]
  v_0 <- theta[m250$disease == "Control", col]
  wt <- wilcox.test(v_c, v_0)
  cat(sprintf("  %-20s | Compression=%.1f%% vs Control=%.1f%% | Wilcoxon p=%.4g\n",
              col, 100 * mean(v_c), 100 * mean(v_0), wt$p.value))
}

# Gate 3C: Composition-Adjusted Regression (CLR-transformed 3 macro-compartments to avoid sum-to-1 collinearity, ARG-03!)
clr_mat <- log(pmax(theta, 1e-4))
clr_mat <- clr_mat - rowMeans(clr_mat)
df_reg <- data.frame(
  disease = factor(m250$disease, levels = c("Control", "Compression")),
  sex = factor(m250$sex),
  clr_Schwann = clr_mat[, "Schwann"],
  clr_Stromal = clr_mat[, "Stromal_Perineurial"],
  clr_Immune  = clr_mat[, "Immune_Macrophage"]
)
# Check VIF of disease with CLR composition covariates
lm_vif <- lm(as.numeric(disease == "Compression") ~ sex + clr_Schwann + clr_Stromal + clr_Immune, data = df_reg)
vif_disease <- 1 / (1 - summary(lm_vif)$r.squared)
cat(sprintf("\nGate 3C Collinearity Audit: VIF(disease | sex + 3 CLR macro-compartments) = %.2f\n", vif_disease))

# Compare unadjusted (~ sex + disease) vs composition-adjusted (~ sex + clr_Schwann + clr_Stromal + clr_Immune + disease) on the 45 concordant Schwann genes!
dge250 <- calcNormFactors(DGEList(counts = cnt250_sym[res250$gene, ]))
v_unadj <- voom(dge250, model.matrix(~ sex + disease, data = df_reg), plot = FALSE)
fit_unadj <- eBayes(lmFit(v_unadj, model.matrix(~ sex + disease, data = df_reg)), robust = TRUE)
tt_unadj <- topTable(fit_unadj, coef = "diseaseCompression", number = Inf, sort.by = "none")

v_adj <- voom(dge250, model.matrix(~ sex + clr_Schwann + clr_Stromal + clr_Immune + disease, data = df_reg), plot = FALSE)
fit_adj <- eBayes(lmFit(v_adj, model.matrix(~ sex + clr_Schwann + clr_Stromal + clr_Immune + disease, data = df_reg)), robust = TRUE)
tt_adj <- topTable(fit_adj, coef = "diseaseCompression", number = Inf, sort.by = "none")

g45 <- intersect(c(up30, dn15), rownames(tt_adj))
comp45 <- data.table(
  gene = g45,
  arm = ifelse(g45 %in% up30, "Up30", "Dn15"),
  lfc_unadj = tt_unadj[g45, "logFC"], p_unadj = tt_unadj[g45, "P.Value"],
  lfc_adj = tt_adj[g45, "logFC"], p_adj = tt_adj[g45, "P.Value"],
  same_sign = sign(tt_unadj[g45, "logFC"]) == sign(tt_adj[g45, "logFC"]),
  retention = abs(tt_adj[g45, "logFC"]) / pmax(abs(tt_unadj[g45, "logFC"]), 1e-6)
)
fwrite(comp45, file.path(out_dir, "Gate3C_45gene_composition_adjusted_audit.csv"))
cat(sprintf("Gate 3C 45-Gene Audit: same_sign=%.1f%% (%d/%d) | median effect retention=%.2f | median VIF=%.2f\n",
            100 * mean(comp45$same_sign), sum(comp45$same_sign), nrow(comp45),
            median(comp45$retention), vif_disease))

# 5. decoupleR Pathway Activity (PROGENy) on GSE250152 and GSE285983 Schwann
cat("\n=== 5. DECOUPLER PATHWAY ACTIVITY (PROGENy) ===\n")
tryCatch({
  net_prog <- get_progeny(organism = "human", top = 500)
  res_sc <- fread(file.path(PROJ, "results/g3_pillar1_GSE285983/GSE285983_Schwann_DESeq2_all37.csv"))
  U_tf <- intersect(res250$gene, res_sc$gene)
  mat_t <- cbind(Compression = res250[match(U_tf, gene)]$stat,
                 Schwann_PNP = res_sc[match(U_tf, gene)]$stat)
  rownames(mat_t) <- U_tf
  prog_acts <- run_ulm(mat = mat_t, net = net_prog, .source = "source", .target = "target", .mor = "weight", minsize = 5)
  prog_wide <- dcast(as.data.table(prog_acts), source ~ condition, value.var = c("score", "p_value"))
  fwrite(prog_wide, file.path(out_dir, "decoupleR_PROGENy_pathways.csv"))
  print(prog_wide[order(-score_Compression)])
}, error = function(e) cat("PROGENy online fetch skipped/failed:", e$message, "\n"))

cat("\nDONE Phase 2 Pillar 1 Full Analysis!\n")
