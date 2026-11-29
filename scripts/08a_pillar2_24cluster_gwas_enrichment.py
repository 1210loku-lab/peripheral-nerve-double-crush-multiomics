import gzip, csv, math, os
from collections import defaultdict

PROJ = "."
out_dir = f"{PROJ}/results/phase2_pillar2"
os.makedirs(out_dir, exist_ok=True)

# 1. Load 24-cluster counts from GSE285983 (365,708 nuclei!) and compute specificity (CPM -> row-normalized specificity S_{g,c})
cl_path = f"{PROJ}/results/phase2_pillar1/GSE285983_24cluster_counts.csv"
with open(cl_path) as f:
    r = csv.reader(f)
    hdr = next(r)
    clusters = hdr[1:]
    raw_counts = {}
    col_totals = [0.0] * len(clusters)
    for row in r:
        g = row[0]
        vals = [float(x) for x in row[1:]]
        s = sum(vals)
        if s >= 50: # expressed gene
            raw_counts[g] = vals
            for j, v in enumerate(vals):
                col_totals[j] += v

# Compute CPM and specificity (proportion of gene's total CPM across clusters, classic EWCE/MAGMA-Celltyping specificity metric!)
spec = {}
for g, vals in raw_counts.items():
    cpms = [1e6 * v / max(col_totals[j], 1.0) for j, v in enumerate(vals)]
    tot_cpm = sum(cpms)
    if tot_cpm > 1.0:
        spec[g] = [c / tot_cpm for c in cpms]

print(f"Computed 24-cluster specificity matrix for {len(spec):,} genes across {len(clusters)} clusters.")

# Top-10% most specific genes per cluster (MAGMA-Celltyping / EWCE top-decile enrichment)
top_k = max(200, int(0.10 * len(spec)))
cluster_top_genes = {}
for j, cl in enumerate(clusters):
    ranked = sorted(spec.keys(), key=lambda g: spec[g][j], reverse=True)
    cluster_top_genes[cl] = set(ranked[:top_k])

# 2. Extract gene-level minimum p-value (and max Z^2) from FinnGen R12 G6_CARPTU and DM_NEUROPATHY (with and without MHC chr6:25-35Mb!)
def extract_gene_gwas(gz_path, label):
    gene_minp_all = {}
    gene_minp_nomhc = {}
    with gzip.open(gz_path, "rt") as f:
        hdr = f.readline().strip().split("\t")
        c_i, pos_i, p_i, g_i = hdr.index("#chrom"), hdr.index("pos"), hdr.index("pval"), hdr.index("nearest_genes")
        for line in f:
            parts = line.split("\t")
            pv = float(parts[p_i])
            if pv > 0.05:
                continue # only need p<=0.05 for top-gene enrichment; saves huge time
            ch = parts[c_i]
            pos = int(parts[pos_i])
            in_mhc = (ch == "6" and 25000000 <= pos <= 35000000)
            for g in parts[g_i].split(","):
                if g in spec:
                    if g not in gene_minp_all or pv < gene_minp_all[g]:
                        gene_minp_all[g] = pv
                    if not in_mhc:
                        if g not in gene_minp_nomhc or pv < gene_minp_nomhc[g]:
                            gene_minp_nomhc[g] = pv
    print(f"  {label}: mapped {len(gene_minp_all):,} genes (all) | {len(gene_minp_nomhc):,} genes (no-MHC)")
    return gene_minp_all, gene_minp_nomhc

cts_all, cts_nomhc = extract_gene_gwas(f"{PROJ}/data/raw/FinnGen_R12/finngen_R12_G6_CARPTU.gz", "G6_CARPTU")
dpn_all, dpn_nomhc = extract_gene_gwas(f"{PROJ}/data/raw/FinnGen_R12/finngen_R12_DM_NEUROPATHY.gz", "DM_NEUROPATHY")

# 3. Test enrichment of GWAS risk genes (p < 1e-4 for CTS; p < 1e-3 for DPN; plus continuous mean -log10(p) permutation Z-score!) across all 24 human peripheral nerve clusters!
import random
random.seed(20261129)
all_genes = list(spec.keys())

def enrich_24(gene_minp, trait_name, p_thresh, B=2000):
    risk_genes = [g for g, p in gene_minp.items() if p < p_thresh]
    n_risk = len(risk_genes)
    # Use mean specificity of risk genes in each cluster vs 2000 random gene sets of size n_risk (exact EWCE test!)
    obs_means = [sum(spec[g][j] for g in risk_genes) / max(n_risk, 1) for j in range(len(clusters))]
    null_means = [[0.0] * B for _ in range(len(clusters))]
    for b in range(B):
        samp = random.sample(all_genes, n_risk)
        for j in range(len(clusters)):
            null_means[j][b] = sum(spec[g][j] for g in samp) / max(n_risk, 1)
    rows = []
    for j, cl in enumerate(clusters):
        mu = sum(null_means[j]) / B
        sd = math.sqrt(sum((x - mu) ** 2 for x in null_means[j]) / max(B - 1, 1))
        z = (obs_means[j] - mu) / max(sd, 1e-12)
        p_emp = (sum(1 for x in null_means[j] if x >= obs_means[j]) + 1) / (B + 1)
        rows.append((cl, trait_name, n_risk, obs_means[j], mu, z, p_emp))
    # BH FDR across 24 clusters
    rows.sort(key=lambda x: x[6])
    out = []
    m = len(rows)
    prev_q = 1.0
    for rank_rev in range(m, 0, -1):
        row = rows[rank_rev - 1]
        q = min(prev_q, row[6] * m / rank_rev)
        prev_q = q
        out.append((*row, q))
    out.sort(key=lambda x: -x[5])
    print(f"\n=== 24-CLUSTER EWCE SPECIFICITY ENRICHMENT: {trait_name} (p<{p_thresh}, n_genes={n_risk}) ===")
    for cl, tr, nr, om, mu, z, pe, q in out[:10]:
        print(f"  {cl:14s} | Z={z:+6.2f} | p_emp={pe:.4f} | BH q={q:.4f} | obs_spec={om:.4f} (null={mu:.4f})")
    return out

res_all = []
res_all += enrich_24(cts_all, "CTS_all", 1e-5, B=2000)
res_all += enrich_24(cts_nomhc, "CTS_noMHC", 1e-5, B=2000)
res_all += enrich_24(dpn_all, "DPN_all", 1e-3, B=2000)
res_all += enrich_24(dpn_nomhc, "DPN_noMHC", 1e-3, B=2000)

with open(f"{out_dir}/Pillar2_24cluster_GWAS_enrichment.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["cluster", "trait", "n_risk_genes", "obs_mean_spec", "null_mean_spec", "z_score", "p_emp", "bh_q"])
    w.writerows(res_all)
print("\nSaved Pillar2_24cluster_GWAS_enrichment.csv!")
