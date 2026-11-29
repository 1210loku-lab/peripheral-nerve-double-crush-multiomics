# Compartment-Resolved Schwann Cell Remodeling and Tibial-Nerve eGenes in Peripheral Nerve Compression and Polyneuropathy

Reproducible analysis scripts and summary tables supporting the manuscript:
> *Compartment-resolved Schwann cell remodeling and tibial-nerve eGenes nominate a molecular substrate for double-crush vulnerability*

## Public Data Sources
- **Chronic focal nerve compression bulk RNA-seq**: NCBI GEO `GSE250152` (n = 33 donors)
- **Human sural nerve single-nucleus RNA-seq atlas**: NCBI GEO `GSE285983` (37 donors, 365,708 nuclei, 24 clusters)
- **Companion Xenium targeted spatial panel (99 genes)**: NCBI GEO `GSE285984` (Supplementary Data 7)
- **Prespecified minimal-signal screening cohorts (retained as null analyses)**: `GSE148059` (and parent cohort `GSE24290`), `GSE302658`, `GSE266026`
- **Disease GWAS summary statistics**: FinnGen Release 12 (`G6_CARPTU` for carpal tunnel syndrome; `DM_NEUROPATHY` for diabetic polyneuropathy)
- **Tibial nerve cis-eQTLs**: GTEx v8 `Nerve_Tibial` nominal associations via EBI eQTL Catalogue (`QTD000286`, n = 532)

## Repository Structure
- `scripts/`: End-to-end R and Python analysis scripts (DESeq2 donor-level pseudobulk, BayesPrism deconvolution + CLR adjustment, 8-signature/Hallmark/Reactome GSEA, 24-cluster SNP-decile & 1-Mb physical-block GWAS enrichment, full-region unfiltered `coloc.abf`, within-donor paired Schwann state analysis, receiver-QC ligand–receptor coupling, within-PNP leave-one-gene-out program coupling, Xenium 99-gene panel audit, and publication figure generation).
- `results/summary_tables/`: Frozen summary CSV outputs backing Tables 1–2 and Figures 1–6.
- `records/claim-evidence-ledger.csv`: Claim-to-evidence provenance table.

## License
MIT License (code). Original human datasets remain governed by their respective repository terms.
