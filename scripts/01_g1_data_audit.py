import gzip, tarfile, os, re, glob
import pandas as pd
import numpy as np

PROJ = "."

def parse_series_matrix(gz_path):
    meta = {}
    chars = []
    with gzip.open(gz_path, "rt", encoding="utf-8", errors="ignore") as f:
        for line in f:
            if line.startswith("!Sample_geo_accession"):
                meta["gsm"] = [x.strip('"') for x in line.strip().split("\t")[1:]]
            elif line.startswith("!Sample_title"):
                meta["title"] = [x.strip('"') for x in line.strip().split("\t")[1:]]
            elif line.startswith("!Sample_source_name_ch1"):
                meta["source"] = [x.strip('"') for x in line.strip().split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1"):
                vals = [x.strip('"') for x in line.strip().split("\t")[1:]]
                chars.append(vals)
            elif line.startswith("!series_matrix_table_begin"):
                break
    df = pd.DataFrame(meta)
    for idx, ch in enumerate(chars):
        # determine key name from first non-empty entry
        key = f"char_{idx}"
        for v in ch:
            if ":" in v:
                key = v.split(":", 1)[0].strip().lower().replace(" ", "_")
                break
        df[key] = [v.split(":", 1)[1].strip() if ":" in v else v for v in ch]
    return df

print("=== 1. GSE250152 AUDIT ===")
m250 = parse_series_matrix(f"{PROJ}/data/raw/GSE250152/GSE250152_series_matrix.txt.gz")
print("GSE250152 metadata shape:", m250.shape)
print("Columns:", list(m250.columns))
print(m250.head(5).to_string())
print("\nCross-tab disease_state x sex:")
print(pd.crosstab(m250["disease_state"], m250["sex"]))
print("\nUnique titles:", m250["title"].nunique(), "| Unique GSMs:", m250["gsm"].nunique())

df250 = pd.read_csv(f"{PROJ}/data/raw/GSE250152/GSE250152_ens_genes_toc_all.csv.gz")
print("\nGSE250152 matrix shape:", df250.shape)
print("First 8 columns:", list(df250.columns[:8]))
print("First 3 rows:\n", df250.iloc[:3, :6])
num_cols = df250.select_dtypes(include=[np.number]).columns
vals = df250[num_cols].values
is_int = np.all(np.isclose(vals, np.round(vals)))
print(f"Numeric cols={len(num_cols)}, min={vals.min()}, max={vals.max()}, all_integer={is_int}")

print("\n=== 2. GSE148059 AUDIT ===")
m148 = parse_series_matrix(f"{PROJ}/data/raw/GSE148059/GSE148059_series_matrix.txt.gz")
print("GSE148059 metadata shape:", m148.shape)
print("Columns:", list(m148.columns))
print(m148.head(5).to_string())
print("\nCross-tab dmfd_class x clustered_group:")
print(pd.crosstab(m148["dmfd_class"], m148["clustered_group"]))

ext_dir = f"{PROJ}/data/processed/GSE148059_raw_extracted"
os.makedirs(ext_dir, exist_ok=True)
with tarfile.open(f"{PROJ}/data/raw/GSE148059/GSE148059_RAW.tar", "r") as tf:
    names = tf.getnames()
    print(f"\nGSE148059_RAW.tar contains {len(names)} files. First 5:", names[:5])
    tf.extractall(ext_dir)

sample_files = sorted(glob.glob(f"{ext_dir}/*"))
print("Extracted count:", len(sample_files))
# Inspect first extracted file
first_f = sample_files[0]
opener = gzip.open if first_f.endswith(".gz") else open
with opener(first_f, "rt", errors="ignore") as f:
    for i in range(6):
        print("  ", f.readline().rstrip())
