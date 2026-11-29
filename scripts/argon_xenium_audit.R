suppressPackageStartupMessages(library(data.table))
PROJ <- "."
# Called by script 12. Unknown panel membership must never be coded FALSE.
xdir<-file.path(PROJ,"data/processed/GSE285984_audit");dir.create(xdir,recursive=TRUE,showWarnings=FALSE)
PROJ <- "."
up_dir <- file.path(PROJ,"results/phase2_upgrade95")
up30 <- fread(file.path(PROJ,"results/g3_pillar1_GSE285983/Schwann_x_Compression_Concordant_UP.csv"))$gene
dn15 <- fread(file.path(PROJ,"results/g3_pillar1_GSE285983/Schwann_x_Compression_Concordant_DN.csv"))$gene
workbook <- file.path(xdir,"41467_2025_62964_MOESM9_ESM.xlsx")
panel <- readxl::read_excel(workbook,sheet="Xenium_gene_panel",range="A1:A100")$gene
panel <- unique(trimws(panel))
stopifnot(length(panel)==99L,!anyNA(panel),all(nzchar(panel)))
fwrite(data.table(gene=panel),file.path(xdir,"panel_genes_verified.csv"))
col<-fread(file.path(PROJ,"results/phase2_pillar2/Pillar2_GTEx_TibialNerve_coloc.csv"))
ready<-all(c("analysis_status","PP_H4_p12_5e6")%in%names(col))
survivors<-if(ready) unique(col[analysis_status=="full_region"&n_snps>=200&PP_H4>=.70,gene]) else character()
target<-rbindlist(list(data.table(target_set="Core45",gene=unique(c(up30,dn15))),data.table(target_set="TGFB_axis",gene=c("TGFB2","TGFBR2")),data.table(target_set="surviving_eGene",gene=survivors)))
# Normalize an authoritative panel list only after the actual supplement is
# obtained and inspected. No inference from marker genes mentioned in prose.
plist<-file.path(xdir,"panel_genes_verified.csv")
if(file.exists(plist)) {
 panel<-unique(fread(plist)$gene);stopifnot(length(panel)>0,!anyNA(panel),!anyDuplicated(panel))
 target[,`:=`(in_panel=gene%in%panel,panel_n=length(panel),status="measured")]
} else target[,`:=`(in_panel=NA,panel_n=NA_integer_,status="BLOCKED_authoritative_panel_not_downloaded")]
target[,`:=`(source="https://pmc.ncbi.nlm.nih.gov/articles/PMC12375038/; Supplementary Data 7",reported_panel_n=99L,coloc_dependency_ready=ready)]
fwrite(target,file.path(up_dir,"GSE285984_Xenium_panel_coverage_audit.csv"))
