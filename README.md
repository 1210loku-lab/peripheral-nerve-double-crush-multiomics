# Compartment-Resolved Schwann Cell Remodeling and Tibial-Nerve eGenes in Peripheral Nerve Compression and Polyneuropathy

Reproducible analysis scripts and summary tables supporting the manuscript:
> *Compartment-resolved Schwann cell remodeling and tibial-nerve eGenes nominate a molecular substrate for double-crush vulnerability*

## Public Data Sources
- **Chronic focal nerve compression bulk RNA-seq**: NCBI GEO `GSE250152` (n = 33 donors)
- **Human sural nerve single-nucleus RNA-seq atlas**: NCBI GEO `GSE285983` (37 donors, 365,708 nuclei, 24 clusters)
- **Companion Xenium targeted spatial panel (99 genes)**: NCBI GEO `GSE285984` (Supplementary Data 7)
- **Cohort-screening resources (screening and read-only audit outputs retained)**: `GSE148059` (and parent cohort `GSE24290`), `GSE302658`, `GSE266026`
- **Disease GWAS summary statistics**: FinnGen Release 12 (`G6_CARPTU` for carpal tunnel syndrome; `DM_NEUROPATHY` for diabetic polyneuropathy)
- **Tibial nerve cis-eQTLs**: GTEx v8 `Nerve_Tibial` nominal associations via EBI eQTL Catalogue (`QTD000286`, n = 532)

## Repository Structure
- `scripts/`: End-to-end R and Python analysis scripts (DESeq2 donor-level pseudobulk, BayesPrism deconvolution + CLR adjustment, 8-signature/Hallmark/Reactome GSEA, 24-cluster SNP-decile & 1-Mb physical-block GWAS enrichment, full-region unfiltered `coloc.abf`, within-donor paired Schwann state analysis, receiver-QC ligand–receptor coupling, within-PNP leave-one-gene-out program coupling, Xenium 99-gene panel audit, and publication figure generation).
- `results/`: Frozen derived tables supporting the figures and manuscript, including the final limited-revision outputs and plot-source inputs.
- `results/summary_tables/`: Original release summary tables retained for provenance.
- `code_support/`: Shared plotting helpers.
- `data/processed/`: Public-resource metadata and candidate-window definitions; raw controlled-access datasets are not redistributed.
- `records/claim-evidence-ledger.csv`: Claim-to-evidence provenance table.

## License
MIT License (code). Original human datasets remain governed by their respective repository terms.

## Submission snapshot update (2026-11-30)
The local submission snapshot includes the fixed-protocol 35-donor mySC permutation and receptor-adjusted incremental comparisons, aligned lead-variant/eGene reporting, and plot-only workflow/GA inserts. Existing statistical results are frozen. This snapshot matches the submission code/source-data archive. The repository contains analysis code and derived outputs from the public resources listed above; original raw data remain governed by their respective terms. The v1.0.0 submission snapshot is archived at https://doi.org/10.5281/zenodo.24674305 (source commit 70278e2). This Concept DOI remains stable across future releases.

## Cite the archived submission snapshot

Li, M. and Wang, H. (2026). Code and summary tables: Compartment-resolved Schwann cell remodeling and tibial-nerve eGenes nominate a molecular substrate for double-crush vulnerability (v1.0.0). Zenodo. https://doi.org/10.5281/zenodo.24674305
