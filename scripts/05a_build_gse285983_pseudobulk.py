import os, glob, gzip, csv, h5py
import numpy as np
from collections import defaultdict, Counter

PROJ = "."
ext_dir = f"{PROJ}/data/processed/GSE285983_raw_extracted"
meta_gz = f"{PROJ}/data/raw/GSE285983/GSE285983_metadata_all.csv.gz"
out_dir = f"{PROJ}/data/processed/GSE285983_pseudobulk"
os.makedirs(out_dir, exist_ok=True)

# 1. Read curated 365,708 nuclei metadata
sample_barcodes = defaultdict(dict) # sample -> {clean_bc: cluster}
donor_meta = {}
all_clusters = Counter()

with gzip.open(meta_gz, "rt", errors="ignore") as f:
    r = csv.DictReader(f)
    for row in r:
        s = row["sample"]
        bc = row["barcode"]
        # barcode may be prefixed with sample or suffixed; store both raw and base barcode (e.g. ACGT...-1)
        base_bc = bc.split("_")[-1] if "_" in bc else bc
        cl = row["cluster"]
        sample_barcodes[s][bc] = cl
        sample_barcodes[s][base_bc] = cl
        all_clusters[cl] += 1
        if s not in donor_meta:
            donor_meta[s] = {
                "sample": s, "level2": row["level2"], "sex": row["sex"],
                "age": row["age"], "center": row["center"],
                "duration_months": row["disease_duration_in_months"]
            }

print(f"Loaded metadata for {len(donor_meta)} donors, {len(all_clusters)} clusters:")
for cl, cnt in all_clusters.most_common():
    print(f"  {cl:20s}: {cnt:,}")

# Define macro-compartments cleanly
def to_macro(cl):
    u = cl.lower()
    if "sc" in u:
        return "Schwann"
    if any(k in u for k in ["peri", "endo", "epi", "fib"]):
        return "Stromal_Perineurial"
    if any(k in u for k in ["macro", "myel", "tcell", "bcell", "nk", "mast", "dc", "lymph", "immune", "t_", "b_", "plasma"]):
        return "Immune_Macrophage"
    if any(k in u for k in ["ec", "pc", "vasc", "vsmc", "smooth"]):
        return "Vascular"
    return "Other"

# 2. Process all 37 H5 files
h5_files = sorted(glob.glob(f"{ext_dir}/*.h5"))
print(f"\nProcessing {len(h5_files)} H5 files...")

genes_ref = None
whole_pb = {}
macro_pb = defaultdict(dict) # macro -> {sample: counts}
donor_counts = defaultdict(Counter)

for hf in h5_files:
    bn = os.path.basename(hf)
    # e.g. GSM8714455_S01_cellbender_...
    parts = bn.split("_")
    s_id = parts[1]
    with h5py.File(hf, "r") as f:
        grp = f["matrix"]
        data = grp["data"][:]
        indices = grp["indices"][:]
        indptr = grp["indptr"][:]
        shape = grp["shape"][:]
        bcs = [x.decode() if isinstance(x, bytes) else x for x in grp["barcodes"][:]]
        feat = [x.decode() if isinstance(x, bytes) else x for x in grp["features"]["name"][:]]
    if genes_ref is None:
        genes_ref = feat
    else:
        assert len(feat) == len(genes_ref), f"Feature mismatch in {s_id}"

    bc_map = sample_barcodes[s_id]
    keep_idx = []
    keep_macro = []
    for j, b in enumerate(bcs):
        cl = bc_map.get(b) or bc_map.get(f"{s_id}_{b}")
        if cl is not None:
            keep_idx.append(j)
            mc = to_macro(cl)
            keep_macro.append(mc)
            donor_counts[s_id][mc] += 1
            donor_counts[s_id][f"cl_{cl}"] += 1

    # Sum CSC columns cleanly without scipy dependency issues (pure numpy!)
    n_genes = shape[0]
    w_sum = np.zeros(n_genes, dtype=np.int64)
    m_sums = {m: np.zeros(n_genes, dtype=np.int64) for m in ["Schwann", "Stromal_Perineurial", "Immune_Macrophage", "Vascular"]}
    for j, mc in zip(keep_idx, keep_macro):
        st, en = indptr[j], indptr[j+1]
        idx_slice = indices[st:en]
        dat_slice = data[st:en]
        np.add.at(w_sum, idx_slice, dat_slice)
        if mc in m_sums:
            np.add.at(m_sums[mc], idx_slice, dat_slice)
    whole_pb[s_id] = w_sum
    for m, arr in m_sums.items():
        macro_pb[m][s_id] = arr
    print(f"  {s_id} ({donor_meta[s_id]['level2']:4s}): matched {len(keep_idx):6d} / {len(bcs):6d} barcodes")

samples_sorted = sorted(whole_pb.keys())

# Collapse duplicate gene names by sum & write CSVs
def write_pb(pb_dict, out_csv):
    # aggregate duplicate gene symbols
    sym_to_idx = defaultdict(list)
    for i, g in enumerate(genes_ref):
        sym_to_idx[g].append(i)
    uniq_genes = sorted(sym_to_idx.keys())
    with open(out_csv, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["gene"] + samples_sorted)
        mat_cols = [pb_dict[s] for s in samples_sorted]
        for g in uniq_genes:
            idxs = sym_to_idx[g]
            if len(idxs) == 1:
                i0 = idxs[0]
                vals = [int(c[i0]) for c in mat_cols]
            else:
                vals = [int(sum(c[i] for i in idxs)) for c in mat_cols]
            if sum(vals) > 0:
                w.writerow([g] + vals)

write_pb(whole_pb, f"{out_dir}/GSE285983_whole_nerve_pseudobulk.csv")
for m in ["Schwann", "Stromal_Perineurial", "Immune_Macrophage", "Vascular"]:
    write_pb(macro_pb[m], f"{out_dir}/GSE285983_{m}_pseudobulk.csv")

# Write donor metadata + cell-type proportions
with open(f"{out_dir}/GSE285983_donor_metadata_and_props.csv", "w", newline="") as f:
    macros = ["Schwann", "Stromal_Perineurial", "Immune_Macrophage", "Vascular", "Other"]
    w = csv.writer(f)
    w.writerow(["sample", "level2", "pnp_status", "sex", "age", "center", "duration_months", "total_nuclei"] + macros)
    for s in samples_sorted:
        dm = donor_meta[s]
        tot = sum(donor_counts[s][m] for m in macros)
        pnp = "CTRL" if dm["level2"] == "CTRL" else "PNP"
        w.writerow([s, dm["level2"], pnp, dm["sex"], dm["age"], dm["center"], dm["duration_months"], tot] +
                   [donor_counts[s][m] for m in macros])
print("DONE building GSE285983 pseudobulk & proportions!")
