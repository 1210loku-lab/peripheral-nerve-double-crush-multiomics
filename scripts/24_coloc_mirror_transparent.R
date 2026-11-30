#!/usr/bin/env Rscript
# Plot-only export from the frozen CLOCK regional association table.
suppressPackageStartupMessages({library(data.table);library(ggplot2)})
P <- "."
O <- file.path(P,"results/figures/workflow_embeds")
d <- fread(file.path(P,"results/phase2_upgrade95/Mirror_CLOCK_CTS_GTEx.csv"))
a <- d[is.finite(gwas_p) & gwas_p>0,.(position=pos/1e6,value=-log10(gwas_p),association="GWAS")]
b <- d[is.finite(eqtl_p) & eqtl_p>0,.(position=pos/1e6,value=log10(eqtl_p),association="eQTL")]
pd <- rbind(a,b);pd[,association:=factor(association,levels=c("GWAS","eQTL"))]
lab <- c(GWAS='italic(CLOCK)~"· CTS GWAS"',eQTL='italic(CLOCK)~"· GTEx tibial-nerve eQTL"')
p <- ggplot(pd,aes(position,value,color=association))+
 geom_point(size=.75,alpha=.7,stroke=0)+
 facet_wrap(~association,ncol=1,scales="free_y",labeller=as_labeller(lab,label_parsed))+
 scale_color_manual(values=c(GWAS="#C0392B",eQTL="#2471A3"),guide="none")+
 scale_x_continuous(breaks=scales::breaks_pretty(n=4),expand=expansion(mult=c(.02,.02)))+
 scale_y_continuous(labels=function(x)abs(x),breaks=scales::breaks_pretty(n=3),expand=expansion(mult=c(.08,.08)))+
 labs(x="Chromosome 4 position (Mb, GRCh38)",y="−log₁₀(P)")+
 theme_classic(base_family="Arial",base_size=10)+
 theme(axis.text=element_text(color="black",size=9),axis.title=element_text(size=10),
  strip.background=element_blank(),strip.text=element_text(size=10,margin=margin(5,0,5,0)),
  panel.spacing=grid::unit(12,"pt"),plot.margin=margin(8,10,8,10),
  panel.background=element_rect(fill="transparent",color=NA),
  plot.background=element_rect(fill="transparent",color=NA))
stem <- file.path(O,"embed_coloc_mirror_transparent")
ggsave(paste0(stem,".png"),p,width=4.6,height=3.3,dpi=600,bg="transparent")
quartz(type="pdf",file=paste0(stem,".pdf"),width=4.6,height=3.3,family="Arial",bg="transparent");print(p);dev.off()
svglite::svglite(paste0(stem,".svg"),width=4.6,height=3.3,bg="transparent");print(p);dev.off()
writeLines(c("Frozen CLOCK–CTS/GTEx association mirror; observed associations only.",
 "Labels occupy separate strips above the two panels, outside the points.",
 "GWAS points extend upwards and eQTL points downwards; tick labels show positive -log10(P).",
 "No statistical refits or changes to the source p values. Missing eQTL observations remain absent.",
 "Transparent 600-DPI PNG, Arial vector PDF/SVG. Original embed_coloc_mirror.png is retained."),paste0(stem,"_README.txt"))
