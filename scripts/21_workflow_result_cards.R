#!/usr/bin/env Rscript
# Six distinct plot-only thumbnails, each mapped to its corresponding main figure.
suppressPackageStartupMessages({library(data.table);library(ggplot2);library(svglite)})
P <- "."
O <- file.path(P,"results/figures/workflow_cards")
dir.create(O,recursive=TRUE,showWarnings=FALSE)
read <- function(x) fread(file.path(P,x))
teal <- "#009E95";coral <- "#FF6663";purple <- "#A16DD1"
mini <- theme_void(base_family="Arial")+theme(plot.margin=margin(2,2,2,2),
  plot.background=element_rect(fill="transparent",color=NA),legend.position="none")
save_card <- function(p,i){
  p<-p+mini
  svglite(file.path(O,paste0("Fig",i,"_thumbnail.svg")),width=1.1,height=.72,bg="transparent");print(p);dev.off()
  ggsave(file.path(O,paste0("Fig",i,"_thumbnail.png")),p,width=1.1,height=.72,dpi=600,bg="transparent")
}
# Fig1: frozen compartment-wise rank correlations, not simulated UMAP clusters.
d1<-read("results/phase2_upgrade95/Compartment_Convergence_Summary.csv")
d1[,compartment:=factor(Compartment,levels=rev(Compartment))]
p1<-ggplot(d1,aes(rho_t,compartment,fill=rho_t>=0))+geom_col(width=.65)+
  geom_vline(xintercept=0,color="grey35",linewidth=.25)+
  scale_fill_manual(values=c(`TRUE`=teal,`FALSE`=coral))
save_card(p1,1)
# Fig2: each point is a program gene; identity line clarifies effect attenuation.
d2<-read("results/phase2_pillar1/Gate3C_45gene_composition_adjusted_audit.csv")
lim<-range(c(d2$lfc_unadj,d2$lfc_adj))
p2<-ggplot(d2,aes(lfc_unadj,lfc_adj,color=arm))+
  geom_abline(slope=1,intercept=0,color="grey65",linewidth=.25,linetype="dashed")+
  geom_hline(yintercept=0,color="grey80",linewidth=.2)+geom_vline(xintercept=0,color="grey80",linewidth=.2)+
  geom_point(size=.7,alpha=.9,stroke=0)+coord_fixed(xlim=lim,ylim=lim)+
  scale_color_manual(values=c(Up30=coral,Dn15=teal))
save_card(p2,2)
# Fig3: fixed shared program, one original compression coefficient per gene.
d3<-copy(d2);setorder(d3,lfc_unadj);d3[,index:=seq_len(.N)]
p3<-ggplot(d3,aes(index,lfc_unadj,fill=arm))+geom_col(width=.85)+
  geom_hline(yintercept=0,color="grey50",linewidth=.25)+
  scale_fill_manual(values=c(Up30=coral,Dn15=teal))
save_card(p3,3)
# Fig4: frozen symmetric physical-block sensitivity, both traits and all 24 clusters.
d4<-read("results/phase2_pillar2/Pillar2_24cluster_GWAS_enrichment_LD_BLOCK_SENSITIVITY.csv")
d4<-d4[model=="physical_1Mb_block_mean" & threshold=="p_adj_lt_0.005"]
d4[,trait:=factor(trait,levels=c("CTS","DPN"))]
stopifnot(nrow(d4)==48)
p4<-ggplot(d4,aes(trait,cluster,fill=z_score))+geom_tile(color="white",linewidth=.06)+
 scale_fill_gradient2(low=teal,mid="white",high=coral,midpoint=0)
save_card(p4,4)
# Fig5: all eleven frozen non-MHC eGene associations; bars are posterior probabilities.
d5<-read("results/phase2_pillar2/Pillar2_GTEx_TibialNerve_coloc.csv")
d5<-d5[PP_H4>=.7 & in_mhc==FALSE];setorder(d5,PP_H4)
stopifnot(nrow(d5)==11)
d5[,gene_order:=factor(gene,levels=gene)]
p5<-ggplot(d5,aes(PP_H4,gene_order))+geom_col(fill=purple,width=.65)+
 scale_x_continuous(limits=c(0,1),expand=expansion(mult=0))
save_card(p5,5)
# Fig6: observed complete paired-state donors; no new statistical test or fitted trajectory.
d6<-read("results/phase2_strengthening/Schwann_4state_paired_donors.csv")
stopifnot(nrow(d6)==21)
d6<-melt(d6,id.vars="sample",measure.vars=c("mySC","damageSC","repairSC"),variable.name="state",value.name="score")
p6<-ggplot(d6,aes(state,score,color=state))+
 geom_point(position=position_jitter(width=.12,height=0,seed=20261130),size=.6,alpha=.8,stroke=0)+
 scale_color_manual(values=c(mySC=teal,damageSC="#F0AF49",repairSC=coral))
save_card(p6,6)
source_map<-data.table(figure=1:6,
  caption=c("Compartment expression concordance","Composition-adjusted expression","Shared 45-gene program","Calibrated genetic enrichment","Tibial-nerve candidate eGenes","Paired Schwann states"),
  source=c("results/phase2_upgrade95/Compartment_Convergence_Summary.csv",
   "results/phase2_pillar1/Gate3C_45gene_composition_adjusted_audit.csv",
   "results/phase2_pillar1/Gate3C_45gene_composition_adjusted_audit.csv",
   "results/phase2_pillar2/Pillar2_24cluster_GWAS_enrichment_LD_BLOCK_SENSITIVITY.csv",
   "results/phase2_pillar2/Pillar2_GTEx_TibialNerve_coloc.csv",
   "results/phase2_strengthening/Schwann_4state_paired_donors.csv"))
fwrite(source_map,file.path(O,"card_sources.csv"))
cat("Six distinct thumbnails exported from frozen results; no statistical refits.\n")
