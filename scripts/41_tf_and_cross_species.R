#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(decoupleR)
  library(dorothea)
})

PROJ <- "."
out_dir <- file.path(PROJ, "results/final_tables_20261206")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Load DoRothEA human regulons (confidence A, B, C)
data(dorothea_hs, package = "dorothea")
net <- as.data.table(dorothea_hs)[confidence %in% c("A", "B", "C"),
                                  .(source = tf, target = target, mor = mor)]
net <- unique(net, by = c("source", "target"))
cat(sprintf("Loaded DoRothEA (A/B/C): %d interactions, %d unique TFs.\n",
            nrow(net), uniqueN(net$source)))

load_stat_mat <- function(path, col_name) {
  dt <- fread(path)
  dt <- dt[!is.na(stat) & !is.na(gene) & gene != ""]
  # Deduplicate by max |stat|
  dt[, abs_s := abs(stat)]
  setorder(dt, gene, -abs_s)
  dt <- dt[, .SD[1], by = gene]
  mat <- matrix(dt$stat, ncol = 1, dimnames = list(dt$gene, col_name))
  mat
}

m_comp <- load_stat_mat(file.path(PROJ, "results/g3_signal/GSE250152_DESeq2_primary.csv"), "Compression")
m_mysc <- load_stat_mat(file.path(PROJ, "results/phase2_pillar1/GSE285983_mySC_DESeq2.csv"), "mySC_PNP")
m_all  <- load_stat_mat(file.path(PROJ, "results/g3_pillar1_GSE285983/GSE285983_Schwann_DESeq2_all37.csv"), "Schwann_All")

run_tf <- function(mat, label) {
  res <- run_ulm(mat = mat, net = net, .source = "source", .target = "target", .mor = "mor", minsize = 10)
  dt <- as.data.table(res)[, .(tf = source, score, p_value)]
  dt[, q_value := p.adjust(p_value, method = "BH")]
  setnames(dt, c("score", "p_value", "q_value"),
           paste0(c("score_", "p_", "q_"), label))
  dt
}

tf_comp <- run_tf(m_comp, "Comp")
tf_mysc <- run_tf(m_mysc, "mySC")
tf_all  <- run_tf(m_all,  "Schwann")

merged <- Reduce(function(x, y) merge(x, y, by = "tf", all = FALSE), list(tf_comp, tf_mysc, tf_all))
merged[, concordant_Comp_mySC := sign(score_Comp) == sign(score_mySC)]
merged[, both_q05 := (q_Comp <= 0.05) & (q_mySC <= 0.05) & concordant_Comp_mySC]
merged[, both_p05 := (p_Comp <= 0.05) & (p_mySC <= 0.05) & concordant_Comp_mySC]
merged[, mean_abs_score := (abs(score_Comp) + abs(score_mySC)) / 2]
setorder(merged, -both_q05, -concordant_Comp_mySC, -mean_abs_score)

fwrite(merged, file.path(out_dir, "TF_regulon_concordance.csv"))
cat(sprintf("Total TFs tested: %d | Concordant Comp+mySC (q<=0.05 in both): %d | (p<=0.05 in both): %d\n",
            nrow(merged), sum(merged$both_q05), sum(merged$both_p05)))
cat("Top concordant TFs (Comp x mySC, q<=0.05 in both):\n")
print(merged[both_q05 == TRUE, .(tf, score_Comp = round(score_Comp, 2), q_Comp = signif(q_Comp, 3),
                                  score_mySC = round(score_mySC, 2), q_mySC = signif(q_mySC, 3),
                                  score_Schwann = round(score_Schwann, 2), q_Schwann = signif(q_Schwann, 3))])

# Donor-level TF activity in GSE285983 mySC pseudobulk (check correlation with 45-gene score)
pb_mysc <- fread(file.path(PROJ, "results/phase2_pillar1/GSE285983_mySC_pseudobulk.csv"))
scores_df <- fread(file.path(PROJ, "results/phase2_pillar1/GSE285983_donor_45gene_Schwann_scores.csv"))
cat("mySC pseudobulk cols:", head(names(pb_mysc), 6), "\n")
cat("donor scores cols:", paste(names(scores_df), collapse=", "), "\n")
