#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(data.table);library(coloc)})
PROJ<-Sys.getenv('PROJ','.')
OUT<-Sys.getenv('OUT_DIR',file.path(PROJ,'results/final_tables_20261206'))
CACHE<-Sys.getenv('CACHE_DIR',file.path(PROJ,'data/processed/GTEx_v8/nominal_cache'))
dir.create(OUT,recursive=TRUE,showWarnings=FALSE);dir.create(CACHE,recursive=TRUE,showWarnings=FALSE)
read_smr<-function(tr){d<-fread(file.path(PROJ,'results/final_tables_20261206',paste0('SMR_genomewide_',tr,'.csv')));d[,chrom:=as.character(chrom)];d[,in_mhc:=chrom=='6'&pos>=25e6&pos<=35e6];d[,q_SMR_nonMHC:=NA_real_];d[in_mhc==FALSE,q_SMR_nonMHC:=p.adjust(p_SMR,'BH')];d[,`:=`(instrument_source=source,eqtl_p_le_5e8=eqtl_pval<=5e-8)];d}
get_windows<-function(){d<-fread(file.path(PROJ,'data/processed/GTEx_v8/GTEx_Analysis_v8_eQTL/Nerve_Tibial.v8.egenes.txt.gz'));d[,stable_id:=sub('\\..*$','',gene_id)];d[,`:=`(gene_chr=sub('^chr','',gene_chr),tss=ifelse(strand=='+',gene_start,gene_end))];d[,`:=`(start=pmax(1,tss-500000),end=tss+500000)];d[,.(stable_id,gene_chr,tss,start,end)]}
load_regions<-function(w,trait){
 bins<-unique(rbindlist(lapply(seq_len(nrow(w)),function(i)data.table(chr=w$gene_chr[i],bin=seq.int(floor(w$start[i]/1e6),floor(w$end[i]/1e6))))))
 bf<-file.path(CACHE,paste0('47_',trait,'_bins.tsv'));fwrite(bins,bf,sep='\t',col.names=FALSE)
 nm<-switch(trait,CTS='finngen_R12_G6_CARPTU.gz',DPN='finngen_R12_DM_NEUROPATHY.gz')
 awk<-'BEGIN{FS=OFS="\t"} NR==FNR{k[$1 SUBSEP $2]=1;next} FNR==1 || (($1 SUBSEP int($2/1000000)) in k)'
 cmd<-sprintf('gzip -dc %s | awk %s %s -',shQuote(file.path(PROJ,'data/raw/FinnGen_R12',nm)),shQuote(awk),shQuote(bf))
 d<-fread(cmd=cmd,select=c('#chrom','pos','ref','alt','rsids','pval','beta','sebeta','af_alt'));setnames(d,'#chrom','chr');d[,chr:=as.character(chr)];d[chr=='23',chr:='X'];d[,snp:=paste(chr,pos,ref,alt,sep=':')];d
}
run_coloc<-function(f,q,w,N){
 f<-f[chr==w$gene_chr&pos>=w$start&pos<=w$end&is.finite(beta)&is.finite(sebeta)&sebeta>0&af_alt>.005&af_alt<.995]
 gp<-if(nrow(f))min(f$pval,na.rm=TRUE) else NA_real_;gl<-if(nrow(f))f$snp[which.min(f$pval)] else NA_character_
 ans<-list(PP_H3=NA_real_,PP_H4=NA_real_,PP_H4_p12_5e6=NA_real_,n_snps=0L,top_snp=NA_character_,gwas_min_p=gp,gwas_lead_snp=gl,analysis_status='missing_nominal')
 if(is.null(q)||!nrow(q))return(ans)
 q<-copy(q);setnames(q,c('chromosome','position','ref','alt','beta','se','pvalue'),c('chr','pos','ref_e','alt_e','slope','slope_se','eqtl_p'))
 q[,chr:=sub('^chr','',as.character(chr))];q<-q[chr==w$gene_chr&pos>=w$start&pos<=w$end&is.finite(slope)&is.finite(slope_se)&slope_se>0&maf>.005&maf<.995]
 m<-merge(f,q,by=c('chr','pos'),allow.cartesian=TRUE);m<-m[(ref==ref_e&alt==alt_e)|(ref==alt_e&alt==ref_e)];m[,slope_al:=ifelse(ref==ref_e,slope,-slope)]
 m<-unique(m,by='snp');ans$n_snps<-nrow(m)
 if(nrow(m)<200){ans$analysis_status<-'insufficient_overlap';return(ans)}
 a<-list(beta=m$beta,varbeta=m$sebeta^2,snp=m$snp,type='cc',MAF=pmin(m$af_alt,1-m$af_alt))
 b<-list(beta=m$slope_al,varbeta=m$slope_se^2,snp=m$snp,type='quant',N=N,MAF=pmin(m$maf,1-m$maf))
 tryCatch({r<-suppressMessages(coloc.abf(a,b,p12=1e-5));r2<-suppressMessages(coloc.abf(a,b,p12=5e-6));ans$PP_H3<-unname(r$summary['PP.H3.abf']);ans$PP_H4<-unname(r$summary['PP.H4.abf']);ans$PP_H4_p12_5e6<-unname(r2$summary['PP.H4.abf']);ans$top_snp<-r$results$snp[which.max(r$results$SNP.PP.H4)];ans$analysis_status<-'complete';ans},error=function(e){ans$analysis_status<-paste('coloc_error',conditionMessage(e));ans})
}
main_panel<-function(){
 mf<-file.path(OUT,'MultiTissue_coloc_manifest.csv');if(!file.exists(mf))stop('Run 47c first: missing panel manifest')
 manifest<-fread(mf);allout<-list()
 for(tr in unique(manifest$trait)){
  sub<-manifest[trait==tr];f<-load_regions(unique(sub[,.(gene_chr,tss,start,end)]),tr)
  for(i in seq_len(nrow(sub))){g<-sub[i];q<-NULL
   if(g$fetch_status=='complete'&&file.exists(g$nominal_path))q<-fread(g$nominal_path)
   a<-run_coloc(f,q,g,g$sample_size);allout[[length(allout)+1]]<-cbind(g,as.data.table(a))
  }
 }
 z<-rbindlist(allout,fill=TRUE);fwrite(z,file.path(OUT,'MultiTissue_coloc_panel.csv'));print(z[,.(n=.N,complete=sum(analysis_status=='complete'),H4_ge_070=sum(PP_H4>=.7,na.rm=TRUE)),by=.(trait,tissue)])
}
if(sys.nframe()==0L)main_panel()
