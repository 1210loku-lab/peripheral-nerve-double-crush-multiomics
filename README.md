# Tibial-Nerve Expression Genetics and Myelinating Schwann Remodeling in Peripheral Nerve Compression and Polyneuropathy

Reproducible analysis and figure scripts supporting the manuscript:
> *Tibial-nerve expression genetics prioritize carpal tunnel syndrome susceptibility genes with shared myelinating Schwann remodeling in nerve compression and polyneuropathy*

**Authors**: Mingyang Li†, Qingyi Huo†, Zhimin Wu, Lixin Huang, Tao Sun, Yibo Zhao, Hui Wang*

## Public Data Sources
- **Disease GWAS summary statistics**: FinnGen Release 12 (`G6_CARPTU` for carpal tunnel syndrome, 31,181 cases / 435,371 controls; `DM_NEUROPATHY` for diabetic neuropathy, 3,862 cases / 92,612 controls; `G6_TARSTUN` for tarsal tunnel, 355 cases / 435,371 controls)
- **Tibial nerve cis-eQTLs**: GTEx v8 `Nerve_Tibial` nominal associations via EBI eQTL Catalogue (`QTD000286`, n = 532) and 49-tissue GTEx v8 eQTL summary lookup
- **Chronic focal nerve compression bulk RNA-seq**: NCBI GEO `GSE250152` (n = 33 donors)
- **Human sural nerve single-nucleus RNA-seq atlas**: NCBI GEO `GSE285983` (37 donors, 365,708 nuclei, 24 clusters)
- **Companion Xenium targeted spatial panel (99 genes)**: NCBI GEO `GSE285984`
- **Cohort-screening and mouse injury resources**: `GSE148059` (`GSE24290`), `GSE302658`, `GSE266026`, `GSE319328`

## Key Analytical Scope (v2.0.0 — Genetics-First HMG Submission)
- Genome-wide tibial-nerve SMR (`q_SMR <= 0.05` full-family and `chr6:25-35 Mb` MHC-excluded sensitivity: 72 CTS, 0 DPN, 0 tarsal tunnel)
- Full-region `coloc.abf` across the 96-gene non-MHC CTS SMR panel (83 fetched, 82 with >=200 shared variants; 28 colocalized genes at `PP.H4 >= 0.70` across 25 non-overlapping genomic locus groups; 23 passing non-MHC SMR BH, 18 under conservative prior `p12=5e-6`, 10 in windows with `GWAS p <= 5e-8`, 6 meeting all three)
- Positional novelty audit against 74 unique published CTS GWAS lead variants (25/28 colocalized genes >500 kb from published leads)
- 49-tissue GTEx eGene breadth scan and 7-tissue colocalization specificity panel (`CELF1` and exploratory DPN candidate `PLOD1` nerve-selective within the 7-tissue panel)
- Donor-level snRNA-seq/bulk convergence in myelinating Schwann cells, BayesPrism + CLR composition adjustment, Schwann state gradients, `TGFB2-TGFBR2` coupling (direct `beta` coefficients), DoRothEA regulons, V2F annotations, and mouse nerve-injury GSEA

## Repository Structure
- `scripts/`: Sanitized, numbered R and Python pipeline scripts (`01`–`49`) matching `Supplementary_Code_HMG.zip` with repository-relative paths (`.`).
- `results/`: Derived summary tables supporting figures and manuscript claims.
- `code_support/`: Shared plotting helpers.
- `data/processed/`: Public-resource metadata and candidate-window definitions; raw controlled-access datasets are not redistributed.
- `records/claim-evidence-ledger.csv`: Claim-to-evidence provenance table.

## License
MIT License (code). Original human datasets remain governed by their respective repository terms.

## Archived Releases & Citation
- **v2.0.0** (HMG Genetics-First submission): Synced with `Supplementary_Code_HMG.zip` (2026-12-06).
- **v1.0.0** (initial archive, 2026-11-30, commit `70278e2`): Retained for provenance under the same Zenodo Concept DOI.
- **Zenodo Concept DOI**: https://doi.org/10.5281/zenodo.24674305 (resolves to the latest archived version).

Li, M., Huo, Q., Wu, Z., Huang, L., Sun, T., Zhao, Y., & Wang, H. (2026). Tibial-nerve expression genetics prioritize carpal tunnel syndrome susceptibility genes with shared myelinating Schwann remodeling in nerve compression and polyneuropathy (v2.0.0). Zenodo. https://doi.org/10.5281/zenodo.24674305
