#!/usr/bin/env Rscript
# Plot-only exports from original GWAS p values and the frozen CLOCK eQTL mirror.
suppressPackageStartupMessages({library(data.table);library(ggplot2)})
P <- "."
O <- file.path(P,"results/figures/workflow_examples")
dir.create(O,recursive=TRUE,showWarnings=FALSE)
teal <- "#009E95"; coral <- "#FF6663"
th <- theme_classic(base_size=11,base_family="Arial") +
  theme(axis.text=element_text(color="black",size=9),axis.title=element_text(size=10),
        plot.margin=margin(4,5,3,3),plot.background=element_rect(fill="transparent",color=NA),
        panel.background=element_rect(fill="transparent",color=NA))
save_example <- function(p,name){
 quartz(type="pdf",file=file.path(O,paste0(name,".pdf")),width=5.3,height=2.6,family="Arial",bg="transparent")
 print(p);dev.off()
 ggsave(file.path(O,paste0(name,".png")),p,width=5.3,height=2.6,dpi=600,bg="transparent")
}
g <- fread(file.path(O,"GWAS_CTS_plot_variants.tsv"))
g[,chromosome:=as.integer(chromosome)]
# GRCh38 autosome lengths; offsets are plotting geometry, not statistical results.
lengths <- c(248956422,242193529,198295559,190214555,181538259,170805979,159345973,145138636,138394717,133797422,135086622,133275309,114364328,107043718,101991189,90338345,83257441,80373285,58617616,64444167,46709983,50818468)
offset<-c(0,cumsum(lengths)[1:21]);g[,x:=(position+offset[chromosome])/1e6]
g[,y:=-log10(pmax(pval,1e-300))];g[,parity:=factor(chromosome%%2)]
pg<-ggplot(g,aes(x,y,color=parity))+geom_point(size=.5,alpha=.85,stroke=0)+
 scale_color_manual(values=c(teal,coral),guide="none")+
 scale_x_continuous(breaks=(offset+lengths/2)[seq(1,22,2)]/1e6,labels=seq(1,22,2),expand=expansion(mult=c(.005,.005)))+
 scale_y_continuous(expand=expansion(mult=c(0,.05)))+
 labs(x="Chromosome",y=expression(-log[10](italic(P))))+th
save_example(pg,"GWAS_CTS_Manhattan_example")
e<-fread(file.path(P,"results/phase2_upgrade95/Mirror_CLOCK_CTS_GTEx.csv"))
e<-e[is.finite(eqtl_p)&eqtl_p>0];e[,y:=-log10(eqtl_p)]
lead<-e[which.min(eqtl_p)];e[,highlight:=abs(pos-lead$pos)<=30000]
pe<-ggplot(e,aes(pos/1e6,y,color=highlight))+geom_point(size=.85,alpha=.8,stroke=0)+
 scale_color_manual(values=c(`FALSE`=teal,`TRUE`=coral),guide="none")+
 scale_y_continuous(expand=expansion(mult=c(0,.08)))+
 labs(x="Chromosome 4 position (Mb)",y=expression(-log[10](italic(P))))+th
save_example(pe,"eQTL_TibialNerve_CLOCK_example")
fwrite(e[,.(gene,pos,eqtl_p)],file.path(O,"eQTL_CLOCK_plot_source.csv"))
writeLines(c("Two plot-only inserts for the author-edited Workflow SVG; the SVG itself was not modified.",
 "GWAS: actual FinnGen R12 CTS SNP p values. For legibility, retain all p<1e-5 plus every 1000th input variant; no tests refitted. GRCh38 autosomes only.",
 "eQTL: measured GTEx tibial-nerve CLOCK associations from the frozen matched regional mirror. Missing nominal measurements are omitted. Coral highlights +/-30 kb around the strongest measured eQTL; colors do not encode LD.",
 "PNG: 3180x1560, 600 DPI, transparent background; PDF: vector points/text, Arial. No new biological or statistical claim."),file.path(O,"README.txt"))
cat("Exported two transparent PNGs and two vector PDFs.\n")
