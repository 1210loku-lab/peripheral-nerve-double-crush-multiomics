#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(DESeq2)
  library(edgeR)
  library(fgsea)
  library(msigdbr)
  library(org.Hs.eg.db)
  library(AnnotationDbi)
})

set.seed(20261129)
PROJ <- "."
up_dir <- file.path(PROJ, "results/phase2_upgrade95")
dir.create(up_dir, recursive = TRUE, showWarnings = FALSE)

cat("=== 1. FEMALE-ONLY GSE250152 & ESSEN-ONLY GSE285983 SENSITIVITY TABLES ===\n")
res250 <- fread(file.path(PROJ, "results/g3_signal/GSE250152_DESeq2_primary.csv"))
raw250 <- fread(file.path(PROJ, "data/raw/GSE250152/GSE250152_ens_genes_toc_all.csv.gz"))
m250 <- fread(file.path(PROJ, "data/processed/GSE250152_metadata_clean.csv"))
ens_ids <- raw250[[1]]
cnt250 <- as.matrix(raw250[, -1, with = FALSE]); rownames(cnt250) <- ens_ids
cnt250 <- cnt250[, m250$title]
ann250 <- AnnotationDbi::select(org.Hs.eg.db, keys = unique(ens_ids), keytype = "ENSEMBL", columns = c("SYMBOL", "GENETYPE"))
ann250 <- ann250[!is.na(ann250$SYMBOL) & ann250$GENETYPE == "protein-coding" & !duplicated(ann250$ENSEMBL), ]
cnt250_pc <- cnt250[rownames(cnt250) %in% ann250$ENSEMBL, , drop = FALSE]
syms250 <- ann250$SYMBOL[match(rownames(cnt250_pc), ann250$ENSEMBL)]
ord <- order(rowMeans(cnt250_pc), decreasing = TRUE)
cnt250_pc <- cnt250_pc[ord, , drop = FALSE]; syms250 <- syms250[ord]
cnt250_sym <- cnt250_pc[!duplicated(syms250), , drop = FALSE]; rownames(cnt250_sym) <- syms250[!duplicated(syms250)]

# Save GSE250152 normalized logCPM for 45-gene heatmap
dge250 <- calcNormFactors(DGEList(counts = cnt250_sym[res250$gene, ]))
lcpm250 <- cpm(dge250, log = TRUE, prior.count = 2)
up30 <- fread(file.path(PROJ, "results/g3_pillar1_GSE285983/Schwann_x_Compression_Concordant_UP.csv"))$gene
dn15 <- fread(file.path(PROJ, "results/g3_pillar1_GSE285983/Schwann_x_Compression_Concordant_DN.csv"))$gene
g45 <- intersect(c(up30, dn15), rownames(lcpm250))
fwrite(as.data.table(lcpm250[g45, ], keep.rownames = "gene"), file.path(up_dir, "GSE250152_45gene_logCPM.csv"))

# Female-only GSE250152 DESeq2
m250_f <- as.data.frame(m250[sex == "F"]); rownames(m250_f) <- m250_f$title
m250_f$disease <- factor(m250_f$disease, levels = c("Control", "Compression"))
dds_f <- DESeq(DESeqDataSetFromMatrix(round(cnt250_sym[res250$gene, rownames(m250_f)]), m250_f, ~ disease), quiet = TRUE)
res_f <- as.data.frame(results(dds_f, contrast = c("disease", "Compression", "Control")))
sens_f <- data.table(gene = res250$gene, stat_primary = res250$stat, stat_female = res_f[res250$gene, "stat"])
sens_f <- sens_f[!is.na(stat_primary) & !is.na(stat_female)]
fwrite(sens_f, file.path(up_dir, "GSE250152_female_sensitivity.csv"))
cat(sprintf("GSE250152 female sensitivity saved (%d genes, rho=%.3f)\n", nrow(sens_f), cor(sens_f$stat_primary, sens_f$stat_female, method="spearman")))

# Essen-only GSE285983 Schwann DESeq2
pb_sc_dt <- fread(file.path(PROJ, "results/g3_pillar1_GSE285983/GSE285983_Schwann_pseudobulk.csv"))
dm285 <- fread(file.path(PROJ, "results/phase2_pillar1/GSE285983_donor_proportions_full.csv"))
res_sc <- fread(file.path(PROJ, "results/g3_pillar1_GSE285983/GSE285983_Schwann_DESeq2_all37.csv"))
pb_sc <- as.matrix(pb_sc_dt[, -1, with = FALSE]); rownames(pb_sc) <- pb_sc_dt$gene
dm_es <- as.data.frame(dm285[center == "Essen"]); rownames(dm_es) <- dm_es$sample
dm_es$pnp <- factor(dm_es$pnp, levels = c("CTRL", "PNP")); dm_es$sex <- factor(dm_es$sex)
dds_es <- DESeq(DESeqDataSetFromMatrix(round(pb_sc[res_sc$gene, rownames(dm_es)]), dm_es, ~ sex + pnp), quiet = TRUE)
res_es <- as.data.frame(results(dds_es, contrast = c("pnp", "PNP", "CTRL")))
sens_es <- data.table(gene = res_sc$gene, stat_all37 = res_sc$stat, stat_essen = res_es[res_sc$gene, "stat"])
sens_es <- sens_es[!is.na(stat_all37) & !is.na(stat_essen)]
fwrite(sens_es, file.path(up_dir, "GSE285983_Schwann_Essen_sensitivity.csv"))
cat(sprintf("GSE285983 Essen sensitivity saved (%d genes, rho=%.3f)\n", nrow(sens_es), cor(sens_es$stat_all37, sens_es$stat_essen, method="spearman")))

cat("\n=== 2. MULTI-SIGNATURE CONSENSUS (8 CURATED PERIPHERAL-NERVE / ECM / INFLAMMATION / SENESCENCE SETS) & REACTOME ===\n")
m_r <- msigdbr(species = "Homo sapiens", collection = "C2", subcollection = "CP:REACTOME")
pw_r <- split(m_r$gene_symbol, m_r$gs_name)
s250 <- setNames(res250$stat, res250$gene); s250 <- s250[!is.na(s250) & !duplicated(names(s250))]
ssc  <- setNames(res_sc$stat, res_sc$gene); ssc  <- ssc[!is.na(ssc) & !duplicated(names(ssc))]
fg_r1 <- fgsea(pw_r, s250, minSize = 15, maxSize = 300, nPermSimple = 5000)
fg_r2 <- fgsea(pw_r, ssc,  minSize = 15, maxSize = 300, nPermSimple = 5000)
rmerge <- merge(fg_r1[, .(pathway, NES_Comp = NES, q_Comp = padj)],
                fg_r2[, .(pathway, NES_SC = NES, q_SC = padj)], by = "pathway")
rmerge <- rmerge[q_Comp <= 0.05 & q_SC <= 0.05 & sign(NES_Comp) == sign(NES_SC)]
rmerge[, sum_abs := abs(NES_Comp) + abs(NES_SC)]
setorder(rmerge, -sum_abs)
fwrite(rmerge, file.path(up_dir, "Reactome_concordant_pathways.csv"))
cat(sprintf("Reactome concordant pathways (both q<=0.05, same sign): %d\n", nrow(rmerge)))
print(rmerge[1:min(10, .N), .(pathway = substr(pathway, 1, 52), NES_Comp=round(NES_Comp,2), NES_SC=round(NES_SC,2), q_SC=signif(q_SC,2))])

# 8-Signature Consensus Matrix (Paper 2 inspired!) across GSE250152, Schwann, mySC
sig8 <- list(
  Myelin_Homeostasis   = c("MPZ","MBP","PMP22","EGR2","MAG","PRX","PLP1","SOX10","CLDN19","GJB1","DRP2","NCMAP","MAL","FXYD6","CLCN2"),
  Schwann_Repair_State = c("NGFR","JUN","GAP43","NCAM1","GFAP","GDNF","BDNF","SHH","SOX2","RUNX2","CD44","MET","OLIG1","HMGA2"),
  TGFb_Fibrotic_ECM    = c("TGFB1","TGFB2","TGFBR1","TGFBR2","TGFBI","CD109","COL1A1","COL1A2","COL3A1","COL6A1","FN1","POSTN","ACTA2","SERPINE1","CTGF"),
  Senescence_SASP_Core = c("CDKN1A","CDKN2A","IL6","CCL2","CXCL8","MMP2","MMP9","SERPINE1","IGFBP4","IGFBP7","GDF15","PLAUR","TIMP1","CTSB","CTSS"),
  Neuroinflammation    = c("TNF","IL1B","NFKB1","NFKBIA","ICAM1","VCAM1","PTGS2","CCL2","CCL3","CXCL10","STAT3","SOCS3","C1QA","C1QB","C3"),
  Hypoxia_Glycolysis   = c("HIF1A","VEGFA","LDHA","SLC2A1","HK2","PFKFB3","PDK1","BNIP3","ADM","ENO1","PGK1","CA9"),
  Lipid_Mito_Metab     = c("PPARA","PPARG","CPT1A","ACADM","PDK4","GAMT","PPM1K","SREBF1","FASN","SCD","HMGCR","LDLR"),
  Axon_Ion_Transport   = c("SCN9A","SCN10A","KCNQ2","KCNQ3","ATP1A1","ATP1A2","SLC12A5","CLCN2","FXYD1","FXYD6","ANK3","SPTBN4")
)
res_my <- fread(file.path(PROJ, "results/phase2_pillar1/GSE285983_mySC_DESeq2.csv"))
smy <- setNames(res_my$stat, res_my$gene); smy <- smy[!is.na(smy) & !duplicated(names(smy))]
fg8_1 <- fgsea(sig8, s250, nPermSimple = 5000)[, Layer := "Compression (GSE250152)"]
fg8_2 <- fgsea(sig8, ssc,  nPermSimple = 5000)[, Layer := "Schwann All (GSE285983)"]
fg8_3 <- fgsea(sig8, smy,  nPermSimple = 5000)[, Layer := "mySC (GSE285983)"]
fg8_all <- rbindlist(list(fg8_1, fg8_2, fg8_3))[, .(Layer, pathway, size, NES, pval, padj)]
fwrite(fg8_all, file.path(up_dir, "Consensus_8Signatures_GSEA.csv"))

# Complete nominal mirrors have one owner: script 08c. Never regenerate
# mirrors from signif_variant_gene_pairs here.
source(file.path(PROJ, "scripts/sensitivity_center_permutations.R"))

cat("\n=== 4. CTS GWS (28 OVERLAP) x GSE250152 DEG TABLE ===\n")
# Quick extract of the 28 overlapping CTS GWS genes + their GSE250152 LFC/q
fg_cts_gws <- fread(cmd = sprintf("gzip -dc '%s' | awk -F'\\t' 'NR==1 || $7 < 5e-8'", file.path(PROJ, "data/raw/FinnGen_R12/finngen_R12_G6_CARPTU.gz")),
                    select = c("#chrom", "pos", "nearest_genes", "pval", "beta"))
# explode nearest_genes
fg_cts_gws[, in_mhc := (`#chrom` == 6 & pos >= 25e6 & pos <= 35e6)]
fg_cts_gws <- fg_cts_gws[, .(gene = trimws(unlist(strsplit(nearest_genes, ",", fixed = TRUE)))), by = .(pos, pval, in_mhc)]
gws_minp <- fg_cts_gws[, .(min_gwas_p = min(pval), in_mhc = any(in_mhc)), by = gene]
ov28 <- merge(gws_minp, res250[padj <= 0.05 & abs(log2FoldChange) >= 0.5, .(gene, lfc250 = log2FoldChange, q250 = padj)], by = "gene")
setorder(ov28, min_gwas_p)
fwrite(ov28, file.path(up_dir, "CTS_GWS_x_GSE250152_overlap.csv"))
cat(sprintf("Saved CTS GWS x GSE250152 DEG overlap: %d genes\n", nrow(ov28)))


# Hallmark concordance is generated here (never hand-assembled from numbers).
h <- msigdbr(species="Homo sapiens",collection="H")
hp <- split(h$gene_symbol,h$gs_name)
hall <- NULL
for(nm in c("Compression_GSE250152","Schwann_GSE285983","mySC_GSE285983")) {
  ranks <- switch(nm,Compression_GSE250152=s250,Schwann_GSE285983=ssc,mySC_GSE285983=smy)
  set.seed(20261129)
  v <- fgsea(hp,ranks,minSize=15,maxSize=500,nPermSimple=5000)[,.(pathway,NES,padj)]
  setnames(v,c("NES","padj"),paste0(c("NES_","padj_"),nm))
  hall <- if(is.null(hall)) v else merge(hall,v,by="pathway",all=TRUE)
}
fwrite(hall,file.path(PROJ,"results/phase2_pillar1/Hallmark_GSEA_concordance.csv"))

# Rebuild unpersisted macro-compartment summaries from donor pseudobulks.
# Frozen primary DESeq2/BayesPrism matrices are read-only inputs.
macro_paths <- setNames(file.path(up_dir,paste0(c("Stromal_Perineurial","Vascular","Immune_Macrophage"),"_audit_DESeq2.csv")),c("Stromal_Perineurial","Vascular","Immune_Macrophage"))
if(!all(file.exists(macro_paths))) {
  suppressPackageStartupMessages({library(hdf5r);library(Matrix)})
  mn<-fread(file.path(PROJ,"data/raw/GSE285983/GSE285983_metadata_all.csv.gz"))
  mn[,base_bc:=sub("^.*_","",barcode)]
  macro_of<-function(cl) {u<-tolower(cl);fifelse(grepl("sc",u),"Schwann",fifelse(grepl("peri|endo|epi|fib",u),"Stromal_Perineurial",fifelse(grepl("macro|myel|tcell|bcell|nk|mast|dc|lymph|immune|plasma|^t$|^b$",u),"Immune_Macrophage",fifelse(grepl("ec|pc|vasc|vsmc|smooth",u),"Vascular","Other"))))}
  ls_pb<-setNames(lapply(macro_paths,function(x) list()),names(macro_paths))
  for(hf in sort(list.files(file.path(PROJ,"data/processed/GSE285983_raw_extracted"),pattern="\\.h5$",full.names=TRUE))) {
    sid<-strsplit(basename(hf),"_")[[1]][2];f<-H5File$new(hf,mode="r");g<-f[["matrix"]]
    genes<-g[["features"]][["name"]][];bc<-g[["barcodes"]][]
    mat<-new("dgCMatrix",i=as.integer(g[["indices"]][]),p=as.integer(g[["indptr"]][]),x=as.numeric(g[["data"]][]),Dim=as.integer(g[["shape"]][]));f$close_all()
    sub<-mn[sample==sid];ix<-match(bc,sub$barcode);if(sum(!is.na(ix))<100) ix<-match(bc,sub$base_bc)
    kk<-which(!is.na(ix));mc<-macro_of(sub$cluster[ix[kk]])
    for(nm in names(ls_pb)) ls_pb[[nm]][[sid]]<-Matrix::rowSums(mat[,kk[mc==nm],drop=FALSE])
  }
  dd<-as.data.frame(dm285);rownames(dd)<-dd$sample;dd$sex<-factor(dd$sex);dd$pnp<-factor(dd$pnp,levels=c("CTRL","PNP"))
  for(nm in names(ls_pb)) {
    cdt<-data.table(gene=genes,do.call(cbind,ls_pb[[nm]]))[,lapply(.SD,sum),by=gene]
    cm<-as.matrix(cdt[,-1,with=FALSE]);rownames(cm)<-cdt$gene
    uu<-intersect(res250$gene,rownames(cm)[rowSums(cm>=5)>=4])
    fit<-DESeq(DESeqDataSetFromMatrix(round(cm[uu,dd$sample]),dd,~sex+pnp),quiet=TRUE)
    rr<-as.data.frame(results(fit,contrast=c("pnp","PNP","CTRL")))
    rr$stat[is.na(rr$stat)]<-0;rr$padj[is.na(rr$padj)]<-1
    fwrite(data.table(gene=rownames(rr),rr),macro_paths[[nm]])
  }
}
comp_sources<-c("Whole Nerve"=file.path(PROJ,"results/g3_pillar1_GSE285983/GSE285983_whole_nerve_DESeq2_PNPvsCTRL.csv"),
 "Schwann (All)"=file.path(PROJ,"results/g3_pillar1_GSE285983/GSE285983_Schwann_DESeq2_all37.csv"),
 "mySC (Myelinating)"=file.path(PROJ,"results/phase2_pillar1/GSE285983_mySC_DESeq2.csv"),
 "nmSC (Remak)"=file.path(PROJ,"results/phase2_pillar1/GSE285983_nmSC_DESeq2.csv"),
 "Stromal / Perineurial"=macro_paths[['Stromal_Perineurial']],"Vascular"=macro_paths[['Vascular']],"Immune / Macrophage"=macro_paths[['Immune_Macrophage']])
comp_summary<-rbindlist(lapply(names(comp_sources),function(nm) {
  rr<-fread(comp_sources[[nm]]);m<-merge(res250[,.(gene,stat250=stat)],rr[,.(gene,stat,padj,log2FoldChange)],by="gene")
  m<-m[is.finite(stat)&is.finite(stat250)]
  topu<-res250[order(-stat)][1:250,gene];topd<-res250[order(stat)][1:250,gene]
  set.seed(20261129);fg<-fgsea(list(Up250=intersect(topu,m$gene),Dn250=intersect(topd,m$gene)),setNames(m$stat,m$gene),nPermSimple=5000)
  orf<-function(a,b) {k<-length(intersect(a,b));((k+.5)*(nrow(m)-length(a)-length(b)+k+.5))/((length(a)-k+.5)*(length(b)-k+.5))}
  data.table(Compartment=nm,rho_t=cor(m$stat250,m$stat,method="spearman"),n_genes=nrow(m),n_DEG=sum(m$padj<=.05&abs(m$log2FoldChange)>=.5),
    NES_Up=fg[pathway=="Up250",NES],NES_Dn=fg[pathway=="Dn250",NES],q_Up=fg[pathway=="Up250",padj],q_Dn=fg[pathway=="Dn250",padj],
    OR_up=orf(intersect(topu,m$gene),m[order(-stat)][1:250,gene]),OR_dn=orf(intersect(topd,m$gene),m[order(stat)][1:250,gene]),source=comp_sources[[nm]])
}))
perm<-fread(file.path(up_dir,"GSE285983_center_age_and_10k_perm_audit.csv"))[analysis=="all37_sex_stratified_10000"]
comp_summary[,`:=`(p_perm_up=NA_real_,p_perm_dn=NA_real_,B=NA_integer_)]
comp_summary[Compartment=="Schwann (All)",`:=`(OR_up=perm[metric=="OR_up",observed],OR_dn=perm[metric=="OR_dn",observed],p_perm_up=perm[metric=="OR_up",p_perm],p_perm_dn=perm[metric=="OR_dn",p_perm],B=10000L)]
comp_summary[,Concordant:=fifelse(q_Up<=.05&q_Dn<=.05&NES_Up>0&NES_Dn<0,"Strong",fifelse(NES_Up<0&NES_Dn>0,"Opposite",fifelse(sign(NES_Up)==sign(NES_Dn),"Discordant","Null")))]
fwrite(comp_summary,file.path(up_dir,"Compartment_Convergence_Summary.csv"))

# Every inferential annotation used in script 13 is persisted as source data.
ann<-list()
add_ann<-function(key,value) ann[[length(ann)+1]]<<-data.table(annotation_id=key,label=gsub("\n", "\\n", value, fixed=TRUE))
add_ann("female",sprintf("Spearman rho = %.3f",cor(sens_f$stat_primary,sens_f$stat_female,method="spearman")))
add_ann("Essen",sprintf("Spearman rho = %+.3f\nSingle-Center Sensitivity (Essen, n=%d)",cor(sens_es$stat_all37,sens_es$stat_essen,method="spearman"),nrow(dm_es)))
gc<-fread(file.path(PROJ,"results/phase2_pillar1/CLR_45gene_composition_adjusted_audit.csv"))
add_ann("CLR",sprintf("%.1f%% (%d/%d) same sign\nMedian effect retention = %.3f",100*mean(gc$same_sign),sum(gc$same_sign),nrow(gc),median(gc$retention)))
fwrite(rbindlist(ann),file.path(up_dir,"Figure_Annotation_Labels.csv"))
frac<-fread(file.path(PROJ,"results/phase2_pillar1/GSE250152_BayesPrism_fractions.csv"))
frac_test<-rbindlist(lapply(c("Stromal_Perineurial","Schwann","Immune_Macrophage","Vascular"),function(nm) data.table(Compartment=nm,p_value=wilcox.test(frac[[nm]]~frac$disease)$p.value)))
frac_test[,label:=fifelse(p_value<.001,"***",fifelse(p_value<.01,"**",fifelse(p_value<.05,"*","ns")))]
fwrite(frac_test,file.path(up_dir,"BayesPrism_Fraction_Tests.csv"))
source(file.path(PROJ,"scripts/sensitivity_xenium_audit.R"))

cat("Data generation complete; external-source status is recorded separately.\n")
