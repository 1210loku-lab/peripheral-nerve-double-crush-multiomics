#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(limma)
  library(edgeR)
  library(org.Hs.eg.db)
  library(AnnotationDbi)
})

set.seed(20261129)
PROJ <- "."
out_dir <- file.path(PROJ, "results/g3_gse302658_audit")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cat("=== 1. PARSING GSE302658 CLINICAL METADATA ===\n")
lines <- readLines(gzfile(file.path(PROJ, "data/raw/GSE302658/GSE302658_series_matrix.txt.gz")), warn = FALSE)
gsms <- gsub('^"|"$', "", strsplit(lines[grep("^!Sample_geo_accession", lines)[1]], "\t")[[1]][-1])
desc_idx <- grep("^!Sample_description", lines)
# Second !Sample_description line has full CSV metadata
raw_csv <- gsub('^"|"$', "", strsplit(lines[desc_idx[2]], "\t")[[1]][-1])

parse_one <- function(s) {
  parts <- strsplit(s, ",")[[1]]
  # Key-value pairs after index 13
  get_kv <- function(label) {
    pos <- which(parts == label)
    if (length(pos) == 0 || pos[1] >= length(parts)) return(NA_real_)
    suppressWarnings(as.numeric(parts[pos[1] + 1]))
  }
  data.frame(
    lib_id = gsub("-", "_", parts[1]),
    subject = parts[2],
    visit = parts[3],
    arm = parts[4],
    age = suppressWarnings(as.numeric(parts[5])),
    sex = parts[6],
    bmi = suppressWarnings(as.numeric(parts[9])),
    race = parts[10],
    day = suppressWarnings(as.numeric(parts[13])),
    avg_nrs = get_kv("Average Pain NRS Last 12 Hours"),
    worst_nrs = get_kv("Worst Pain NRS Last 12 Hours"),
    npsi_total = get_kv("NPSI Total Score"),
    burning = get_kv("Burning Pain"),
    stringsAsFactors = FALSE
  )
}
meta <- rbindlist(lapply(raw_csv, parse_one))
meta$gsm <- gsms
cat(sprintf("Parsed %d samples from %d unique subjects.\n", nrow(meta), uniqueN(meta$subject)))
cat("Arms x Visits:\n")
print(table(meta$arm, meta$visit))
cat(sprintf("Non-NA avg_nrs: %d | Non-NA npsi_total: %d\n", sum(!is.na(meta$avg_nrs)), sum(!is.na(meta$npsi_total))))
fwrite(meta, file.path(out_dir, "GSE302658_clinical_metadata.csv"))

# Summarize paired pain changes by arm
v3 <- meta[visit == "Visit 3", .(subject, arm, age, sex, bmi, nrs_v3 = avg_nrs, npsi_v3 = npsi_total)]
v8 <- meta[visit == "Visit 8", .(subject, nrs_v8 = avg_nrs, npsi_v8 = npsi_total)]
paired_clin <- merge(v3, v8, by = "subject")
paired_clin[, delta_nrs := nrs_v8 - nrs_v3]
paired_clin[, pct_nrs := 100 * (nrs_v8 - nrs_v3) / nrs_v3]
paired_clin[, responder30 := as.integer(pct_nrs <= -30)]
cat("\nPaired subjects clinical pain summary by arm:\n")
print(paired_clin[, .(n = .N, n_nrs = sum(!is.na(delta_nrs)),
                      mean_v3 = round(mean(nrs_v3, na.rm=TRUE), 2),
                      mean_delta = round(mean(delta_nrs, na.rm=TRUE), 2),
                      resp30_n = sum(responder30 == 1, na.rm=TRUE)), by = arm])

cat("\n=== 2. AGGREGATING SALMON TRANSCRIPT COUNTS TO GENE LEVEL ===\n")
tx <- fread(file.path(PROJ, "data/raw/GSE302658/GSE302658_salmon.merged.transcript_counts.tsv.gz"))
sample_cols <- intersect(meta$lib_id, colnames(tx))
cat(sprintf("Matched %d / %d samples in count matrix.\n", length(sample_cols), nrow(meta)))
meta <- meta[match(sample_cols, lib_id)]
gene_dt <- tx[, lapply(.SD, sum), by = gene_id, .SDcols = sample_cols]
ens_clean <- sub("\\..*$", "", gene_dt$gene_id)
mat <- as.matrix(gene_dt[, -1, with = FALSE])
rownames(mat) <- ens_clean

# Filter low-expressed genes
dge <- DGEList(counts = mat)
keep <- filterByExpr(dge, group = interaction(meta$arm, meta$visit))
dge <- dge[keep, , keep.lib.sizes = FALSE]
dge <- calcNormFactors(dge)
cat(sprintf("Retained %d expressed genes across %d samples.\n", nrow(dge), ncol(dge)))

# Map Ensembl -> Symbol for reporting
sym_map <- mapIds(org.Hs.eg.db, keys = rownames(dge), column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first")

# === TEST B1: PAIRED PHARMACODYNAMIC INTERACTION (Arm x Visit 8 vs Visit 3, controlling for Subject) ===
cat("\n=== TEST B1: PAIRED RCT PHARMACODYNAMIC INTERACTION (Visit 8 vs Visit 3: AZD2423 vs Placebo) ===\n")
paired_subjs <- paired_clin$subject
idx_p <- which(meta$subject %in% paired_subjs)
mp <- copy(meta[idx_p])
mp[, visit_f := factor(visit, levels = c("Visit 3", "Visit 8"))]
mp[, arm_f := factor(arm, levels = c("Placebo", "AZD2423 20 mg", "AZD2423 150 mg"))]
mp[, subj_f := factor(subject)]
mp[, grp := factor(paste0(gsub(" ", "_", arm), "_", gsub(" ", "", visit)))]

des_b1 <- model.matrix(~ 0 + grp, data = mp)
v_b1 <- voom(dge[, idx_p], des_b1, plot = FALSE)
corfit <- duplicateCorrelation(v_b1, des_b1, block = mp$subj_f)
cat(sprintf("Within-subject consensus correlation: %.3f\n", corfit$consensus.correlation))
fit_b1 <- lmFit(v_b1, des_b1, block = mp$subj_f, correlation = corfit$consensus.correlation)
cm <- makeContrasts(
  V8_vs_V3_150mg = grpAZD2423_150_mg_Visit8 - grpAZD2423_150_mg_Visit3,
  V8_vs_V3_20mg  = grpAZD2423_20_mg_Visit8 - grpAZD2423_20_mg_Visit3,
  V8_vs_V3_Plac  = grpPlacebo_Visit8 - grpPlacebo_Visit3,
  DiD_150_vs_Plac = (grpAZD2423_150_mg_Visit8 - grpAZD2423_150_mg_Visit3) - (grpPlacebo_Visit8 - grpPlacebo_Visit3),
  DiD_20_vs_Plac  = (grpAZD2423_20_mg_Visit8 - grpAZD2423_20_mg_Visit3) - (grpPlacebo_Visit8 - grpPlacebo_Visit3),
  levels = des_b1
)
fit_b1c <- eBayes(contrasts.fit(fit_b1, cm), robust = TRUE)
for (cname in colnames(cm)) {
  tt <- topTable(fit_b1c, coef = cname, number = Inf)
  tt$symbol <- sym_map[rownames(tt)]
  cat(sprintf("  %-16s | BH<=0.05: %4d | BH<=0.10: %4d | nom p<=0.05: %4d | top: %s (logFC=%.2f, q=%.3g)\n",
              cname, sum(tt$adj.P.Val <= 0.05), sum(tt$adj.P.Val <= 0.10), sum(tt$P.Value <= 0.05),
              ifelse(is.na(tt$symbol[1]), rownames(tt)[1], tt$symbol[1]), tt$logFC[1], tt$adj.P.Val[1]))
  fwrite(as.data.table(tt, keep.rownames = "ensembl"), file.path(out_dir, paste0("B1_", cname, ".csv")))
}

# === TEST B2: BASELINE PAIN SEVERITY AT VISIT 3 (avg_nrs & npsi_total, adj age+sex+bmi) ===
cat("\n=== TEST B2: BASELINE PAIN SEVERITY AT VISIT 3 (adj age+sex+bmi) ===\n")
idx_v3 <- which(meta$visit == "Visit 3" & !is.na(meta$avg_nrs) & !is.na(meta$bmi))
m3 <- meta[idx_v3]
des_nrs <- model.matrix(~ avg_nrs + age + sex + bmi, data = m3)
v_nrs <- voom(dge[, idx_v3], des_nrs, plot = FALSE)
fit_nrs <- eBayes(lmFit(v_nrs, des_nrs), robust = TRUE)
tt_nrs <- topTable(fit_nrs, coef = "avg_nrs", number = Inf)
cat(sprintf("  Baseline avg_nrs (n=%d): BH<=0.05: %d | BH<=0.10: %d | nom p<=0.05: %d\n",
            nrow(m3), sum(tt_nrs$adj.P.Val <= 0.05), sum(tt_nrs$adj.P.Val <= 0.10), sum(tt_nrs$P.Value <= 0.05)))

idx_npsi <- which(meta$visit == "Visit 3" & !is.na(meta$npsi_total) & !is.na(meta$bmi))
m3n <- meta[idx_npsi]
des_npsi <- model.matrix(~ npsi_total + age + sex + bmi, data = m3n)
v_npsi <- voom(dge[, idx_npsi], des_npsi, plot = FALSE)
fit_npsi <- eBayes(lmFit(v_npsi, des_npsi), robust = TRUE)
tt_npsi <- topTable(fit_npsi, coef = "npsi_total", number = Inf)
cat(sprintf("  Baseline NPSI    (n=%d): BH<=0.05: %d | BH<=0.10: %d | nom p<=0.05: %d\n",
            nrow(m3n), sum(tt_npsi$adj.P.Val <= 0.05), sum(tt_npsi$adj.P.Val <= 0.10), sum(tt_npsi$P.Value <= 0.05)))

# === TEST B3: LONGITUDINAL DELTA-EXPRESSION VS DELTA-NRS (n=paired with NRS) ===
cat("\n=== TEST B3: WITHIN-PATIENT DELTA-EXPRESSION VS DELTA-NRS (adj arm+age+sex+bmi) ===\n")
# Compute paired logCPM(V8) - logCPM(V3) for each subject
lcpm <- cpm(dge, log = TRUE, prior.count = 2)
pc_ok <- paired_clin[!is.na(delta_nrs) & !is.na(bmi)]
d_mat <- matrix(NA_real_, nrow = nrow(lcpm), ncol = nrow(pc_ok), dimnames = list(rownames(lcpm), pc_ok$subject))
for (i in seq_len(nrow(pc_ok))) {
  s <- pc_ok$subject[i]
  c3 <- meta[subject == s & visit == "Visit 3", lib_id][1]
  c8 <- meta[subject == s & visit == "Visit 8", lib_id][1]
  d_mat[, i] <- lcpm[, c8] - lcpm[, c3]
}
des_d <- model.matrix(~ delta_nrs + arm + age + sex + bmi, data = pc_ok)
fit_d <- eBayes(lmFit(d_mat, des_d), robust = TRUE)
tt_d <- topTable(fit_d, coef = "delta_nrs", number = Inf)
tt_d$symbol <- sym_map[rownames(tt_d)]
cat(sprintf("  Delta-Expr vs Delta-NRS (n=%d): BH<=0.05: %d | BH<=0.10: %d | nom p<=0.05: %d | top: %s (q=%.3g)\n",
            nrow(pc_ok), sum(tt_d$adj.P.Val <= 0.05), sum(tt_d$adj.P.Val <= 0.10), sum(tt_d$P.Value <= 0.05),
            ifelse(is.na(tt_d$symbol[1]), rownames(tt_d)[1], tt_d$symbol[1]), tt_d$adj.P.Val[1]))
fwrite(as.data.table(tt_d, keep.rownames = "ensembl"), file.path(out_dir, "B3_delta_expr_vs_delta_nrs.csv"))
cat("\nDONE final route G3!\n")
