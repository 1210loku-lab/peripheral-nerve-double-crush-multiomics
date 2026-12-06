#!/usr/bin/env Rscript
# Full, unfiltered regional statistics only. Sensitivity significant-pair results
# are candidate discovery inputs, never colocalization evidence.
suppressPackageStartupMessages({library(data.table); library(coloc); library(jsonlite)})
PROJ <- "."
out_dir <- file.path(PROJ,"results/phase2_cluster24")
up_dir <- file.path(PROJ,"results/phase2_upgrade95")
cache <- file.path(PROJ,"data/processed/GTEx_v8/nominal_cache")
dir.create(cache,recursive=TRUE,showWarnings=FALSE)
eg <- fread(file.path(PROJ,"data/processed/GTEx_v8/GTEx_Analysis_v8_eQTL/Nerve_Tibial.v8.egenes.txt.gz"))
base <- file.path(PROJ,"records/sensitivity-execution-20261129/baseline")
sensitivity_path <- file.path(base,"Cluster24_GTEx_TibialNerve_coloc.csv")
if (!file.exists(sensitivity_path)) file.copy(file.path(out_dir,"Cluster24_GTEx_TibialNerve_coloc.csv"),sensitivity_path)
sensitivity <- fread(sensitivity_path)
nominal_path <- file.path(cache,"QTD000286_candidates_nominal.tsv.gz")
nominal <- fread(nominal_path)
nominal[, gene_id := sub("\\..*$","",gene_id)]
eg[, stable_id := sub("\\..*$","",gene_id)]
candidates <- eg[stable_id %in% unique(nominal$gene_id)]
stopifnot(uniqueN(nominal$gene_id)==226L, nrow(candidates)==226L, "TGFB2" %in% candidates$gene_name)
candidates[, chr := sub("^chr","",gene_chr)]
candidates[, tss := ifelse(strand=="+",gene_start,gene_end)]
candidates[, `:=`(start=pmax(1,tss-500000L),end=tss+500000L)]
fwrite(candidates[,.(gene=gene_name,gene_id,chr,tss,start,end)],file.path(cache,"candidate_windows.csv"))
# A single pass per trait; associative 1-Mb bins accelerate the unfiltered
# stream. Exact TSS window restriction is applied again at gene-level below.
sensitivity_ct <- file.path(base,"Cluster24_CTS_x_DPN_locus_coloc.csv")
if (!file.exists(sensitivity_ct)) file.copy(file.path(out_dir,"Cluster24_CTS_x_DPN_locus_coloc.csv"),sensitivity_ct)
cts_old <- fread(sensitivity_ct)
loci <- cts_old$locus
parse_locus <- function(x) {z<-tstrsplit(sub("Mb$","",sub("^chr","",x)),"_");data.table(chr=z[[1]],bin=as.integer(z[[2]]))}
lb <- parse_locus(loci)
bins <- unique(rbindlist(list(rbindlist(lapply(seq_len(nrow(candidates)),function(i) data.table(chr=candidates$chr[i],bin=seq.int(floor(candidates$start[i]/1e6),floor(candidates$end[i]/1e6))))),lb)))
binfile <- file.path(cache,"regional_bins.tsv"); fwrite(bins,binfile,sep="\t",col.names=FALSE)
load_fg <- function(tr,nm) {
  dest <- file.path(cache,paste0(tr,"_unfiltered_regional.csv.gz"))
  if (!file.exists(dest)) {
    awk <- sprintf("BEGIN{FS=OFS=\"\\t\"} NR==FNR{k[$1 SUBSEP $2]=1;next} FNR==1 || (($1 SUBSEP int($2/1000000)) in k)")
    cmd <- sprintf("gzip -dc %s | awk %s %s -", shQuote(file.path(PROJ,"data/raw/FinnGen_R12",nm)),shQuote(awk),shQuote(binfile))
    d<-fread(cmd=cmd,select=c("#chrom","pos","ref","alt","rsids","nearest_genes","pval","beta","sebeta","af_alt"))
    setnames(d,"#chrom","chr"); d[,chr:=as.character(chr)]; fwrite(d,dest)
  }
  d<-fread(dest);d[,chr:=as.character(chr)];d[,snp:=paste(chr,pos,ref,alt,sep=":")];d
}
cts<-load_fg("CTS","finngen_R12_G6_CARPTU.gz")
dpn<-load_fg("DPN","finngen_R12_DM_NEUROPATHY.gz")
cc <- function(d) list(beta=d$beta,varbeta=d$sebeta^2,snp=d$snp,type="cc",MAF=pmin(d$af_alt,1-d$af_alt))
valid <- function(d) d[is.finite(beta)&sebeta>0&af_alt>.005&af_alt<.995]
# Fixed shared-window discovery is preserved; all SNPs within each selected
# 1-Mb window are used, including p>=0.05, at both priors.
rows<-list()
for(i in seq_len(nrow(lb))) {
  ch<-lb$chr[i]; lo<-lb$bin[i]*1e6; hi<-lo+1e6
  a<-valid(cts[chr==ch&pos>=lo&pos<hi]); b<-valid(dpn[chr==ch&pos>=lo&pos<hi]); sn<-intersect(a$snp,b$snp)
  a<-a[match(sn,snp)]; b<-b[match(sn,snp)]; stopifnot(length(sn)>=200)
  r<-suppressMessages(coloc.abf(cc(a),cc(b),p12=1e-5))$summary
  r2<-suppressMessages(coloc.abf(cc(a),cc(b),p12=5e-6))$summary
  rows[[i]]<-data.table(locus=loci[i],in_mhc=ch=="6"&lo<35e6&hi>25e6,n_snps=length(sn),lead_gene=a$nearest_genes[which.min(a$pval)],p_cts=min(a$pval),p_dpn=min(b$pval),PP_H1=r['PP.H1.abf'],PP_H2=r['PP.H2.abf'],PP_H3=r['PP.H3.abf'],PP_H4=r['PP.H4.abf'],PP_H4_p12_5e6=r2['PP.H4.abf'],analysis_status="full_region")
}
fwrite(rbindlist(rows),file.path(out_dir,"Cluster24_CTS_x_DPN_locus_coloc.csv"))
# Local complete, unfiltered nominal associations; exact stable Ensembl match.
setnames(nominal,c("chromosome","position","ref","alt","beta","se","pvalue"),
 c("chr","pos","ref_eqtl","alt_eqtl","slope","slope_se","eqtl_p"))
nominal[, chr := sub("^chr","",as.character(chr))]
setkey(nominal,gene_id)
fetch_nominal <- function(gid) copy(nominal[.(sub("\\..*$","",gid))])
col_rows<-list(); mirrors<-list(); err<-NULL
for(i in seq_len(nrow(candidates))) {
  g<-candidates[i]; q<-tryCatch(fetch_nominal(g$gene_id),error=function(e){err<<-conditionMessage(e);NULL})
  if(is.null(q)) break
  q<-q[chr==g$chr&pos>=g$start&pos<=g$end&maf>.005&maf<.995&slope_se>0]
  for(tr in c("CTS","DPN")) {
    f<-valid(if(tr=="CTS") cts else dpn);f<-f[chr==g$chr&pos>=g$start&pos<=g$end]
    m<-merge(f,q,by=c("chr","pos"),allow.cartesian=TRUE)
    m<-m[(ref==ref_eqtl&alt==alt_eqtl)|(ref==alt_eqtl&alt==ref_eqtl)]
    m[,slope_al:=ifelse(ref==ref_eqtl,slope,-slope)]; m<-unique(m,by="snp")
    if(nrow(m)<200) stop("Insufficient full-region SNPs for ",g$gene_name,": ",nrow(m))
    e<-list(beta=m$slope_al,varbeta=m$slope_se^2,snp=m$snp,type="quant",N=532,MAF=pmin(m$maf,1-m$maf))
    r<-suppressMessages(coloc.abf(cc(m),e,p12=1e-5))$summary;r2<-suppressMessages(coloc.abf(cc(m),e,p12=5e-6))$summary
    ti<-which.min(m$pval)
    col_rows[[length(col_rows)+1]]<-data.table(trait=paste0(tr,"_x_TibialNerve"),gene=g$gene_name,chr=g$chr,in_mhc=g$chr=="6"&g$tss>=25e6&g$tss<=35e6,n_snps=nrow(m),top_snp=m$rsids[ti],gwas_p=m$pval[ti],gwas_beta=m$beta[ti],eqtl_p=m$eqtl_p[ti],eqtl_slope=m$slope_al[ti],PP_H4=r['PP.H4.abf'],PP_H3=r['PP.H3.abf'],PP_H4_p12_5e6=r2['PP.H4.abf'],analysis_status="full_region")
    if(r['PP.H4.abf']>=.70) {
      mm<-merge(f,m[,.(snp,eqtl_p,eqtl_slope=slope_al)],by="snp",all.x=TRUE)
      setnames(mm,c("pval","beta"),c("gwas_p","gwas_beta"));mm[,gene:=g$gene_name]
      coverage<-mean(!is.na(mm$eqtl_p))
      mirrors[[length(mirrors)+1]]<-data.table(gene=g$gene_name,trait=tr,n_snps=nrow(mm),nominal_coverage_pct=100*coverage)
      message(g$gene_name," ",tr," mirror coverage=",coverage)
      fwrite(mm,file.path(up_dir,paste0("Mirror_",g$gene_name,"_",tr,"_GTEx.csv")))
    }
  }
}
if(!is.null(err)) {
  fwrite(data.table(gene=candidates$gene_name,status="BLOCKED_nominal_unavailable",reason=err),file.path(cache,"download_status.csv"))
  stop(err)
}
z<-rbindlist(col_rows)
r250<-fread(file.path(PROJ,"results/g3_signal/GSE250152_DESeq2_primary.csv"));rsc<-fread(file.path(PROJ,"results/g3_pillar1_GSE285983/GSE285983_Schwann_DESeq2_all37.csv"))
cl<-fread(file.path(PROJ,"results/phase2_pillar1/GSE285983_24cluster_counts.csv"));mat<-as.matrix(cl[,-1,with=FALSE]);mat<-sweep(mat,2,pmax(colSums(mat),1),"/")
peak<-setNames(colnames(mat)[max.col(mat,ties.method="first")],cl$gene)
z[,`:=`(gse250152_lfc=r250$log2FoldChange[match(gene,r250$gene)],gse250152_q=r250$padj[match(gene,r250$gene)],schwann_lfc=rsc$log2FoldChange[match(gene,rsc$gene)],schwann_q=rsc$padj[match(gene,rsc$gene)],peak_nerve_cluster=peak[gene],primary_colocalized=PP_H4>=.70)]
fwrite(z,file.path(out_dir,"Cluster24_GTEx_TibialNerve_coloc.csv"))

fwrite(rbindlist(mirrors),file.path(up_dir,"Mirror_nominal_coverage.csv"))
fwrite(data.table(gene=candidates$gene_name,status="complete_local_nominal",source=nominal_path),file.path(cache,"download_status.csv"))
