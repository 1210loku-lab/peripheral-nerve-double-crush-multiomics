#!/usr/bin/env Rscript
# Workflow-diagram embeds: 3 minimal, real-result PNGs at 600 DPI.
# Reads ONLY frozen CSVs under results/; no statistics are recomputed, no numbers altered.
# No panel letters, no redundant titles (host workflow figure carries the framing).
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

PROJ <- "."
out  <- file.path(PROJ, "results/figures/workflow_embeds")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

theme_embed <- function(base_size = 9) {
  theme_classic(base_size = base_size, base_family = "Arial") +
    theme(
      axis.title   = element_text(size = 8.5, family = "Arial", color = "black"),
      axis.text    = element_text(size = 8, family = "Arial", color = "black"),
      axis.line    = element_line(linewidth = 0.4, color = "black"),
      axis.ticks   = element_line(linewidth = 0.4, color = "black"),
      legend.title = element_blank(),
      legend.text  = element_text(size = 8, family = "Arial"),
      legend.key.size = unit(0.9, "lines"),
      plot.margin  = margin(4, 4, 4, 4)
    )
}
save_embed <- function(p, name, w, h) {
  path <- file.path(out, paste0(name, ".png"))
  ggsave(path, p, width = w, height = h, dpi = 600, bg = "white")
  cat(sprintf("Saved %s (600 DPI, %.2f x %.2f in)\n", basename(path), w, h))
}

# ---------------------------------------------------------------------------
# 1) BayesPrism deconvolution: Compression vs Control for the two gate
#    compartments (Stromal_Perineurial, Schwann). Source:
#    results/phase2_pillar1/GSE250152_BayesPrism_fractions.csv +
#    results/phase2_upgrade95/BayesPrism_Fraction_Tests.csv (frozen p-labels).
# ---------------------------------------------------------------------------
bp <- fread(file.path(PROJ, "results/phase2_pillar1/GSE250152_BayesPrism_fractions.csv"))
bpt <- fread(file.path(PROJ, "results/phase2_upgrade95/BayesPrism_Fraction_Tests.csv"))
bp2 <- melt(bp, id.vars = c("title", "disease", "sex"),
            measure.vars = c("Stromal_Perineurial", "Schwann"),
            variable.name = "Compartment", value.name = "Fraction")
bp2[, Pct := 100 * Fraction]
bp2[, Compartment := factor(Compartment, levels = c("Stromal_Perineurial", "Schwann"))]
lab <- merge(bpt[Compartment %in% c("Stromal_Perineurial", "Schwann"), .(Compartment, label)],
             bp2[, .(y = max(Pct) * 1.08), by = Compartment], by = "Compartment")
p_embed1 <- ggplot(bp2, aes(x = disease, y = Pct, fill = disease)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.78, width = 0.55) +
  geom_jitter(width = 0.12, size = 1.0, alpha = 0.6) +
  geom_text(data = lab, aes(x = 1.5, y = y, label = label), inherit.aes = FALSE,
            size = 3.2, family = "Arial", fontface = "bold") +
  facet_wrap(~ Compartment, scales = "free_y", ncol = 2) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.14))) +
  scale_fill_manual(values = c("Control" = "#5DADE2", "Compression" = "#E74C3C")) +
  labs(x = NULL, y = "Estimated Fraction (%)", fill = NULL) +
  theme_embed() + theme(legend.position = c(0.98, 0.98), legend.justification = c(1, 1),
                        strip.text = element_text(size = 8.5, face = "bold", family = "Arial"))
save_embed(p_embed1, "embed_bayesprism_clr", 3.6, 2.2)

# ---------------------------------------------------------------------------
# 2) Full-region unfiltered coloc mirror: CLOCK CTS x GTEx tibial nerve.
#    Source: results/phase2_upgrade95/Mirror_CLOCK_CTS_GTEx.csv (81.2% nominal
#    coverage, best covered CTS mirror per Mirror_nominal_coverage.csv).
# ---------------------------------------------------------------------------
dm <- fread(file.path(PROJ, "results/phase2_upgrade95/Mirror_CLOCK_CTS_GTEx.csv"))
dm[, pos_mb := pos / 1e6]
dm[, logp_gwas := pmin(-log10(pmax(gwas_p, 1e-30)), 20)]
dm[, logp_eqtl := ifelse(is.na(eqtl_p), NA_real_, -pmin(-log10(pmax(eqtl_p, 1e-30)), 20))]
p_embed2 <- ggplot(dm, aes(x = pos_mb)) +
  geom_point(aes(y = logp_gwas), color = "#C0392B", alpha = 0.65, size = 1.1) +
  geom_point(data = dm[!is.na(logp_eqtl)], aes(y = logp_eqtl), color = "#2471A3", alpha = 0.75, size = 1.2) +
  geom_hline(yintercept = 0, linewidth = 0.45, color = "black") +
  annotate("text", x = min(dm$pos_mb), y = max(dm$logp_gwas, na.rm = TRUE) * 0.92,
           label = as.expression(bquote(italic(CLOCK)*" GWAS −log10(p)")), hjust = 0,
           size = 2.9, color = "#C0392B", family = "Arial", fontface = "bold") +
  annotate("text", x = min(dm$pos_mb), y = min(dm$logp_eqtl, na.rm = TRUE) * 0.92,
           label = as.expression(bquote(italic(CLOCK)*" tibial eQTL −log10(p)")), hjust = 0,
           size = 2.9, color = "#2471A3", family = "Arial", fontface = "bold") +
  labs(x = "Genomic Position (Mb, GRCh38)", y = "Signed −log10(p)") +
  theme_embed()
save_embed(p_embed2, "embed_coloc_mirror", 3.4, 2.4)

# ---------------------------------------------------------------------------
# 3) Cross-sectional Schwann state gradient (PNP donors): mySC -> damageSC ->
#    repairSC, nmSC separated beyond a dotted line. Source:
#    results/phase2_strengthening/Schwann_4state_trajectory_45gene_scores.csv.
# ---------------------------------------------------------------------------
traj <- fread(file.path(PROJ, "results/phase2_strengthening/Schwann_4state_trajectory_45gene_scores.csv"))
tr <- traj[pnp == "PNP"]
tr[, state := factor(state, levels = c("mySC", "damageSC", "repairSC", "nmSC"))]
p_embed3 <- ggplot(tr, aes(x = state, y = net45_expr, fill = state)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8, width = 0.62) +
  geom_jitter(width = 0.10, size = 1.0, alpha = 0.55) +
  geom_vline(xintercept = 3.5, linetype = "dotted", color = "grey40", linewidth = 0.5) +
  scale_fill_manual(values = c("mySC" = "#5DADE2", "damageSC" = "#E67E22",
                               "repairSC" = "#C0392B", "nmSC" = "grey70")) +
  labs(x = NULL, y = "Net 45-Gene Score (log2CPM)") +
  theme_embed() + theme(legend.position = "none",
                        axis.text.x = element_text(size = 8.5, face = "bold"))
save_embed(p_embed3, "embed_paired_states", 2.9, 2.4)

cat("Workflow embeds finished.\n")
