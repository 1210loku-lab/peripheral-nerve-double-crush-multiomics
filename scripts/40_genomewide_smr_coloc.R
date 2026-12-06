#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
})

PROJ <- "."
out_dir <- file.path(PROJ, "results/final_tables_20261206")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cat("Loading GTEx v8 Nerve_Tibial eGenes...\n")
eg_path <- file.path(PROJ, "data/processed/GTEx_v8/GTEx_Analysis_v8_eQTL/Nerve_Tibial.v8.egenes.txt.gz")
eg <- fread(eg_path)
eg_sig <- eg[qval <= 0.05 & !is.na(slope) & !is.na(slope_se) & slope_se > 0]
eg_sig[, chrom_num := sub("^chr", "", chr)]
eg_sig[, stable_id := sub("\\..*$", "", gene_id)]
cat(sprintf("Total GTEx Nerve_Tibial eGenes (qval <= 0.05): %d\n", nrow(eg_sig)))

cat("Loading GTEx v8 Nerve_Tibial signif_variant_gene_pairs for fallback...\n")
sp_path <- file.path(PROJ, "data/processed/GTEx_v8/GTEx_Analysis_v8_eQTL/Nerve_Tibial.v8.signif_variant_gene_pairs.txt.gz")
sp <- fread(sp_path, select = c("variant_id", "gene_id", "pval_nominal", "slope", "slope_se"))
sp <- sp[!is.na(slope) & !is.na(slope_se) & slope_se > 0]
sp[, stable_id := sub("\\..*$", "", gene_id)]
# Keep only genes in eg_sig
sp <- sp[stable_id %in% eg_sig$stable_id]
# Parse variant_id: chr1_17005_A_G_b38
parts <- tstrsplit(sp$variant_id, "_", fixed = TRUE)
sp[, `:=`(
  chrom_num = sub("^chr", "", parts[[1]]),
  variant_pos = as.integer(parts[[2]]),
  ref = parts[[3]],
  alt = parts[[4]]
)]
setorder(sp, stable_id, pval_nominal)

traits <- list(
  CTS    = "finngen_R12_G6_CARPTU.gz",
  DPN    = "finngen_R12_DM_NEUROPATHY.gz",
  Tarsal = "finngen_R12_G6_TARSTUN.gz"
)

# Restrict FinnGen reads to unique positions present in eg_sig or sp to keep memory low
all_pos <- unique(rbind(
  eg_sig[, .(chrom_num, pos = variant_pos)],
  sp[, .(chrom_num, pos = variant_pos)]
))
setkey(all_pos, chrom_num, pos)

run_smr_for_trait <- function(trait_name, fg_file) {
  cat(sprintf("\n--- Running Genome-Wide SMR for %s (%s) ---\n", trait_name, fg_file))
  fg_path <- file.path(PROJ, "data/raw/FinnGen_R12", fg_file)
  fg <- fread(fg_path, select = c("#chrom", "pos", "ref", "alt", "rsids", "pval", "beta", "sebeta", "af_alt"))
  setnames(fg, "#chrom", "chrom_num")
  fg[, chrom_num := as.character(chrom_num)]
  fg[chrom_num == "23", chrom_num := "X"]
  setkey(fg, chrom_num, pos)
  fg <- fg[all_pos, nomatch = 0L]
  cat(sprintf("Matched %d FinnGen variants at GTEx Nerve_Tibial eQTL positions.\n", nrow(fg)))

  # First try lead eQTL from eg_sig
  m1 <- merge(
    eg_sig[, .(gene_id, stable_id, gene_name, chrom_num, pos = variant_pos, ref, alt,
               rsid = rs_id_dbSNP151_GRCh38p7, eqtl_pval = pval_nominal, eqtl_qval = qval,
               eqtl_beta = slope, eqtl_se = slope_se, log2_aFC)],
    fg,
    by = c("chrom_num", "pos"),
    all.x = FALSE,
    allow.cartesian = TRUE
  )
  # Harmonize alleles
  m1[, direction_match := fifelse(ref.x == ref.y & alt.x == alt.y, 1L,
                           fifelse(ref.x == alt.y & alt.x == ref.y, -1L, 0L))]
  m1 <- m1[direction_match != 0L]
  m1[, gwas_beta := beta * direction_match]
  m1[, source := "lead_eQTL"]
  # If multiple rows per gene (rare), keep smallest eqtl_pval
  setorder(m1, stable_id, eqtl_pval, pval)
  m1 <- m1[, .SD[1], by = stable_id]

  # Fallback for missing eGenes using signif_variant_gene_pairs
  missing_genes <- setdiff(eg_sig$stable_id, m1$stable_id)
  cat(sprintf("Lead eQTL matched: %d genes; attempting fallback for %d missing eGenes...\n",
              nrow(m1), length(missing_genes)))

  if (length(missing_genes) > 0) {
    sp_sub <- sp[stable_id %in% missing_genes]
    m2 <- merge(
      sp_sub[, .(gene_id, stable_id, chrom_num, pos = variant_pos, ref, alt,
                 eqtl_pval = pval_nominal, eqtl_beta = slope, eqtl_se = slope_se)],
      fg,
      by = c("chrom_num", "pos"),
      all.x = FALSE,
      allow.cartesian = TRUE
    )
    m2[, direction_match := fifelse(ref.x == ref.y & alt.x == alt.y, 1L,
                             fifelse(ref.x == alt.y & alt.x == ref.y, -1L, 0L))]
    m2 <- m2[direction_match != 0L]
    if (nrow(m2) > 0) {
      m2[, gwas_beta := beta * direction_match]
      setorder(m2, stable_id, eqtl_pval, pval)
      m2 <- m2[, .SD[1], by = stable_id]
      # Attach gene_name, eqtl_qval, log2_aFC from eg_sig
      m2 <- merge(m2, eg_sig[, .(stable_id, gene_name, eqtl_qval = qval, log2_aFC)],
                  by = "stable_id", all.x = TRUE)
      m2[, rsid := rsids]
      m2[, source := "proxy_signif_eQTL"]
      common_cols <- intersect(names(m1), names(m2))
      res <- rbindlist(list(m1[, ..common_cols], m2[, ..common_cols]), use.names = TRUE)
    } else {
      res <- m1
    }
  } else {
    res <- m1
  }

  # Compute SMR statistics
  res <- res[!is.na(gwas_beta) & !is.na(sebeta) & sebeta > 0 & eqtl_se > 0]
  res[, z_eqtl := eqtl_beta / eqtl_se]
  res[, z_gwas := gwas_beta / sebeta]
  res[, T_SMR := (z_gwas^2 * z_eqtl^2) / (z_gwas^2 + z_eqtl^2)]
  res[, p_SMR := pchisq(T_SMR, df = 1, lower.tail = FALSE)]
  res[, q_SMR := p.adjust(p_SMR, method = "BH")]
  res[, b_SMR := gwas_beta / eqtl_beta]
  res[, se_SMR := abs(b_SMR) * sqrt((1 / (z_gwas^2)) + (1 / (z_eqtl^2)))]
  res[, trait := trait_name]

  out_dt <- res[, .(
    trait, gene_name, stable_id, gene_id, chrom = chrom_num, pos,
    rsid = fifelse(is.na(rsid) | rsid == "", rsids, rsid),
    ref = ref.x, alt = alt.x, source,
    eqtl_beta, eqtl_se, eqtl_pval, eqtl_qval, z_eqtl,
    gwas_beta, gwas_se = sebeta, gwas_pval = pval, af_alt, z_gwas,
    b_SMR, se_SMR, T_SMR, p_SMR, q_SMR
  )]
  setorder(out_dt, p_SMR)
  out_file <- file.path(out_dir, sprintf("SMR_genomewide_%s.csv", trait_name))
  fwrite(out_dt, out_file)
  cat(sprintf("Saved %d eGenes to %s | SMR q<=0.05: %d | SMR p<1e-4: %d\n",
              nrow(out_dt), out_file,
              sum(out_dt$q_SMR <= 0.05, na.rm = TRUE),
              sum(out_dt$p_SMR < 1e-4, na.rm = TRUE)))
  out_dt
}

res_list <- lapply(names(traits), function(tr) run_smr_for_trait(tr, traits[[tr]]))
names(res_list) <- names(traits)

# Print top 15 hits per trait
for (tr in names(res_list)) {
  cat(sprintf("\nTop 15 SMR hits for %s:\n", tr))
  print(res_list[[tr]][1:min(15, nrow(res_list[[tr]])),
        .(gene_name, chrom, pos, rsid, eqtl_beta = round(eqtl_beta, 3),
          gwas_beta = round(gwas_beta, 3), b_SMR = round(b_SMR, 3),
          p_SMR = signif(p_SMR, 3), q_SMR = signif(q_SMR, 3))])
}

# Build prioritized eGenes functional summary (combining existing coloc hits + new SMR q<=0.05 hits)
prior_genes <- c("LTBP3", "CELF1", "AKR1C2", "CLOCK", "PLOD1",
                 "SSSCA1-AS1", "NR1H3", "RNF123", "UBA7", "RBM5", "UBP1")
new_sig <- unique(unlist(lapply(res_list, function(d) d[q_SMR <= 0.05, gene_name])))
all_focus <- unique(c(prior_genes, new_sig))

all_smr <- rbindlist(res_list)
focus_smr <- all_smr[gene_name %in% all_focus]
fwrite(focus_smr, file.path(out_dir, "prioritized_eGenes_SMR_summary.csv"))
cat(sprintf("\nSaved prioritized_eGenes_SMR_summary.csv (%d rows covering %d unique genes).\n",
            nrow(focus_smr), uniqueN(focus_smr$gene_name)))
