#!/usr/bin/env Rscript
# Scope B only; protocol locked in records/limited-revision-20261130-protocol.md.
suppressPackageStartupMessages({library(data.table); library(edgeR)})
setDTthreads(1)
P <- "."
O <- file.path(P,"results/limited_revision_20261130")
dir.create(O,recursive=TRUE,showWarnings=FALSE)
read <- function(x) fread(file.path(P,x))
dm <- read("results/phase2_pillar1/GSE285983_donor_proportions_full.csv")
dm$sex <- factor(dm$sex); dm$pnp <- factor(dm$pnp,levels=c("CTRL","PNP"))
pb <- read("results/phase2_pillar1/GSE285983_mySC_pseudobulk.csv")
m <- as.matrix(pb[,-1,with=FALSE]); rownames(m)<-pb$gene
rc <- read("results/g3_signal/GSE250152_DESeq2_primary.csv")
rs <- read("results/phase2_pillar1/GSE285983_mySC_DESeq2.csv")
U <- intersect(rc[is.finite(stat),gene],rs[is.finite(stat),gene])
U <- U[U %in% rownames(m)[rowSums(m)>0]]
m <- m[U,dm$sample]
stopifnot(identical(names(which(colSums(m)==0)),c("S07","S29")))
dm <- dm[!sample %in% c("S07","S29")]
m <- m[,dm$sample]; stopifnot(ncol(m)==35,all(colSums(m)>0))
lc <- cpm(calcNormFactors(DGEList(m)),log=TRUE,prior.count=2)
X <- model.matrix(~sex,dm); Q<-qr.Q(qr(X))
E <- lc-tcrossprod(lc%*%Q,Q); ss<-rowSums(E^2); df<-ncol(E)-ncol(X)-1
fast_t <- function(y) {
 yr<-y-as.numeric(Q%*%crossprod(Q,y)); sy<-sum(yr^2)
 b<-as.numeric(E%*%yr)/sy
 b/sqrt(pmax(ss-b^2*sy,1e-12)/df/sy)
}
r250<-rc$stat[match(U,rc$gene)]; rrank<-rank(r250)
padj_col <- if("padj" %in% names(rc)) "padj" else "qval"
stopifnot(all(c("log2FoldChange",padj_col) %in% names(rc)))
upgenes<-rc[get(padj_col)<=.05 & log2FoldChange>=.5,gene]
dngenes<-rc[get(padj_col)<=.05 & log2FoldChange<= -.5,gene]
us<-U %in% upgenes; ds<-U %in% dngenes
topup<-head(order(r250,decreasing=TRUE),250); topdn<-head(order(r250),250)
orfun<-function(a,b){k<-length(intersect(a,b));((k+.5)*(length(U)-length(a)-length(b)+k+.5))/((length(a)-k+.5)*(length(b)-k+.5))}
es<-function(t,hit,ord){h<-hit[ord]; w<-abs(t[ord]); v<-cumsum(ifelse(h,w/sum(w[h]),-1/sum(!h)));v[which.max(abs(v))]}
metrics<-function(t){ord<-order(t,decreasing=TRUE);c(rho=cor(rrank,rank(t)),ES_up=es(t,us,ord),ES_down=es(t,ds,ord),OR_up=orfun(topup,head(ord,250)),OR_down=orfun(topdn,tail(ord,250)))}
y<-as.integer(dm$pnp=="PNP"); observed<-metrics(fast_t(y))
stopifnot(all(is.finite(observed)),sum(us)>0,sum(ds)>0)
# Verify the fast statistic against an ordinary donor-level linear model.
direct<-summary(lm(lc[1,]~dm$sex+y))$coefficients["y","t value"]
stopifnot(abs(direct-fast_t(y)[1])<1e-7)
B<-10000L; set.seed(20261130); null<-matrix(NA_real_,B,5)
for(b in seq_len(B)){
 yp<-y
 for(sx in levels(dm$sex)){ix<-which(dm$sex==sx);yp[ix]<-sample(y[ix])}
 null[b,]<-metrics(fast_t(yp))
 if(b%%1000==0)cat("mySC permutations",b,"/",B,"\n")
}
colnames(null)<-names(observed)
hits<-c(sum(abs(null[,1])>=abs(observed[1])-1e-12),sum(null[,2]>=observed[2]-1e-12),sum(null[,3]<=observed[3]+1e-12),sum(null[,4]>=observed[4]-1e-12),sum(null[,5]>=observed[5]-1e-12))
p<-(hits+1)/(B+1)
summary<-data.table(metric=names(observed),observed=unname(observed),p_perm=p,q_BH=p.adjust(p,"BH"),n_donors=35,n_genes=length(U),n_up=sum(us),n_down=sum(ds),B=B,seed=20261130,tail=c("two-sided","upper","lower","upper","upper"))
fwrite(summary,file.path(O,"mySC_donor_permutation_summary.csv"))
fwrite(data.table(iteration=seq_len(B),null),file.path(O,"mySC_donor_permutation_null.csv"))
fwrite(data.table(gene=U,compression_up=us,compression_down=ds),file.path(O,"mySC_permutation_gene_universe.csv"))
fwrite(dm[,.(sample,sex,pnp,center,age,mySC)],file.path(O,"mySC_permutation_donors.csv"))
print(summary)
# Nested score comparison: consume frozen scores, never reconstruct or refit them.
lr<-read("results/phase2_strengthening/Sensitivity_Check2_TGFB2_TGFBR2_unilateral_and_Essen.csv")
scores<-read("results/phase2_pillar1/GSE285983_donor_45gene_Schwann_scores.csv")
lr<-merge(lr,scores[,.(sample,sex,score_net45)],by="sample")
stopifnot(max(abs(lr$net45_score-lr$score_net45))<1e-10)
lr$sex<-factor(lr$sex);lr$pnp<-factor(lr$pnp,levels=c("CTRL","PNP"))
summaries<-list();coefs<-list();inputs<-list()
for(cohort in c("QC_PNP_n32","QC_all_n36")){
 d<-lr[pass_receiver_qc==TRUE & (if(cohort=="QC_PNP_n32")pnp=="PNP" else TRUE)]
 stopifnot(nrow(d)==if(cohort=="QC_PNP_n32")32 else 36)
 d$receptor_z<-as.numeric(scale(d$TGFBR2_schwann_logCPM));d$coupling_z<-as.numeric(scale(d$LR_TGFB2_TGFBR2))
 f0<-if(cohort=="QC_PNP_n32")score_net45~sex+receptor_z else score_net45~sex+pnp+receptor_z
 f1<-update(f0,.~.+coupling_z)
 a<-lm(f0,d);b<-lm(f1,d);an<-anova(a,b)
 stopifnot(b$rank==ncol(model.matrix(b)),an$Df[2]==1)
 s0<-summary(a);s1<-summary(b);ci<-confint(b)
 summaries[[cohort]]<-data.table(cohort=cohort,n=nrow(d),formula_base=paste(deparse(f0),collapse=""),formula_expanded=paste(deparse(f1),collapse=""),R2_base=s0$r.squared,R2_expanded=s1$r.squared,delta_R2=s1$r.squared-s0$r.squared,adj_R2_base=s0$adj.r.squared,adj_R2_expanded=s1$adj.r.squared,F_increment=an$F[2],df1=an$Df[2],df2=df.residual(b),p_increment=an$`Pr(>F)`[2],condition_number=kappa(model.matrix(b)),VIF_coupling=1/(1-summary(lm(update(f1,coupling_z~.-coupling_z),d))$r.squared),rho_receptor_score=cor(d$TGFBR2_schwann_logCPM,d$score_net45,method="spearman"),rho_coupling_score=cor(d$LR_TGFB2_TGFBR2,d$score_net45,method="spearman"))
 coefs[[cohort]]<-data.table(cohort=cohort,term=rownames(s1$coefficients),estimate=s1$coefficients[,1],SE=s1$coefficients[,2],CI_low=ci[,1],CI_high=ci[,2],p=s1$coefficients[,4])
 inputs[[cohort]]<-d[,.(cohort=cohort,sample,sex,pnp,n_receiver_nuclei,TGFB2_barrier_logCPM,TGFBR2_schwann_logCPM,LR_TGFB2_TGFBR2,score_net45)]
}
s<-rbindlist(summaries);s[,q_BH:=p.adjust(p_increment,"BH")]
fwrite(s,file.path(O,"TGFBR2_incremental_comparison.csv"));print(s)
fwrite(rbindlist(coefs),file.path(O,"TGFBR2_incremental_coefficients.csv"))
fwrite(rbindlist(inputs),file.path(O,"TGFBR2_incremental_donors.csv"))
writeLines(capture.output(sessionInfo()),file.path(O,"R_sessionInfo.txt"))
