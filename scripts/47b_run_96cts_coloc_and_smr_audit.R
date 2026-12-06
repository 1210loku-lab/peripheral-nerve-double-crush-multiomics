#!/usr/bin/env Rscript
arg<-grep('^--file=',commandArgs(),value=TRUE);sd<-dirname(normalizePath(sub('^--file=','',arg[1])))
source(file.path(sd,'47d_multitissue_coloc.R'))
audit<-lapply(c('CTS','DPN','Tarsal'),read_smr);names(audit)<-c('CTS','DPN','Tarsal')
summary<-rbindlist(lapply(names(audit),function(tr){d<-audit[[tr]];n<-d[in_mhc==FALSE];data.table(record_type='trait_summary',trait=tr,gene_name=NA_character_,total_tested=nrow(d),MHC_tested=sum(d$in_mhc),nonMHC_tested=nrow(n),all_q_SMR_le_005=sum(d$q_SMR<=.05),MHC_q_SMR_le_005=sum(d$in_mhc&d$q_SMR<=.05),nonMHC_q_SMR_le_005=sum(n$q_SMR<=.05),nonMHC_q_SMR_nonMHC_le_005=sum(n$q_SMR_nonMHC<=.05),nonMHC_eqtl_p_le_5e8=sum(n$eqtl_p_le_5e8),nonMHC_hits_eqtl_p_le_5e8=sum(n$q_SMR<=.05&n$eqtl_p_le_5e8),nonMHC_proxy_signif_eQTL=sum(n$source=='proxy_signif_eQTL'),nonMHC_hits_proxy_signif_eQTL=sum(n$q_SMR<=.05&n$source=='proxy_signif_eQTL'))}))
keys<-rbindlist(audit)[gene_name%in%c('PLOD1','LTBP3','CELF1','CLOCK'),.(record_type='key_gene',trait,gene_name,p_SMR,q_SMR,q_SMR_nonMHC,eqtl_pval,eqtl_p_le_5e8,instrument_source,in_mhc)]
fwrite(rbindlist(list(summary,keys),fill=TRUE),file.path(OUT,'SMR_nonMHC_audit_summary.csv'));fwrite(rbindlist(audit),file.path(OUT,'SMR_nonMHC_audit_all_genes.csv'));print(summary);print(keys)
d<-merge(audit$CTS[!in_mhc&q_SMR<=.05],get_windows(),by='stable_id');stopifnot(nrow(d)==96)
f<-load_regions(d,'CTS');nf<-file.path(CACHE,'QTD000286_96cts_smr_nominal.tsv.gz');q<-fread(nf);q[,stable_id:=sub('\\..*$','',gene_id)]
z<-rbindlist(lapply(seq_len(nrow(d)),function(i){g<-d[i];qq<-q[stable_id==g$stable_id];a<-run_coloc(f,qq,g,532)
 # Reconcile identical instrument position and alleles, rather than comparing different lead SNPs.
 qp<-qq[position==g$pos&((ref==g$ref&alt==g$alt)|(ref==g$alt&alt==g$ref)),pvalue]
 cbind(g,as.data.table(a),eqtl_pval_gtex_v8=g$eqtl_pval,eqtl_pval_qtd000286=if(length(qp))min(qp) else NA_real_,eqtl_min_p_qtd000286=if(nrow(qq))min(qq$pvalue) else NA_real_)
}));z[,locus_group:=NA_character_]
ix<-which(!is.na(z$PP_H4)&z$PP_H4>=.7);parent<-seq_along(ix)
root<-function(i){while(parent[i]!=i)i<-parent[i];i}
if(length(ix)>1)for(a in seq_len(length(ix)-1))for(b in (a+1):length(ix)){
 x<-z[ix[a]];y<-z[ix[b]];sn1<-na.omit(c(x$top_snp,x$gwas_lead_snp));sn2<-na.omit(c(y$top_snp,y$gwas_lead_snp))
 if(x$gene_chr==y$gene_chr&&(abs(x$tss-y$tss)<=500000||length(intersect(sn1,sn2))>0))parent[root(b)]<-root(a)
}
if(length(ix)){rr<-vapply(seq_along(ix),root,integer(1));z[ix,locus_group:=sprintf('L%02d',match(rr,unique(rr)))]}
fwrite(z,file.path(OUT,'SMR_96_nonMHC_CTS_coloc.csv'))
print(z[,.(requested=.N,complete=sum(analysis_status=='complete'),H4_ge_070=sum(PP_H4>=.7,na.rm=TRUE),independent_groups=uniqueN(na.omit(locus_group)),conservative_H4_ge_070=sum(PP_H4_p12_5e6>=.7,na.rm=TRUE))])
