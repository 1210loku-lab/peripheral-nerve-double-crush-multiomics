#!/usr/bin/env Rscript
# Plot-only GA insert: observed regional associations, no statistical refit.
suppressPackageStartupMessages({library(data.table);library(ggplot2);library(grid);library(jsonlite)})
P <- "."
O <- file.path(P,"results/figures/GA_GTEx_insert")
dir.create(O,recursive=TRUE,showWarnings=FALSE)
source_path <- file.path(P,"results/phase2_upgrade95/Mirror_LTBP3_CTS_GTEx.csv")
d <- fread(source_path)
stopifnot(all(d$gene=="LTBP3"),all(d$chr==11),!anyDuplicated(d$snp))
c <- fread(file.path(P,"results/phase2_pillar2/Pillar2_GTEx_TibialNerve_coloc.csv"))
c <- c[gene=="LTBP3" & trait=="CTS_x_TibialNerve"]
stopifnot(nrow(c)==1,abs(c$PP_H4-.970020977546427)<1e-12)
plot_data <- rbindlist(list(
 d[is.finite(gwas_p)&gwas_p>0,.(snp,pos,p=gwas_p,association="CTS GWAS")],
 d[is.finite(eqtl_p)&eqtl_p>0,.(snp,pos,p=eqtl_p,association="GTEx tibial-nerve eQTL")]
))
plot_data[,association:=factor(association,levels=c("CTS GWAS","GTEx tibial-nerve eQTL"))]
plot_data[,`:=`(position_Mb=pos/1e6,minus_log10_p=-log10(p))]
fwrite(plot_data,file.path(O,"LTBP3_CTS_GTEx_plot_source.csv"))
xlim <- range(d$pos)/1e6
p <- ggplot(plot_data,aes(position_Mb,minus_log10_p,color=association))+
 geom_point(size=.72,alpha=.72,stroke=0)+
 facet_wrap(~association,nrow=1,scales="free_y")+
 scale_color_manual(values=c("CTS GWAS"="#9943D8","GTEx tibial-nerve eQTL"="#2A91DC"),guide="none")+
 scale_x_continuous(limits=xlim,breaks=pretty(xlim,n=3),expand=expansion(mult=c(.015,.015)))+
 scale_y_continuous(breaks=scales::breaks_pretty(n=3),expand=expansion(mult=c(0,.08)))+
 labs(x="Chromosome 11 position (Mb)",y="−log₁₀(P)")+
 theme_classic(base_size=9,base_family="Arial")+
 theme(axis.text=element_text(size=8,color="black"),axis.title=element_text(size=9),
       axis.line=element_line(linewidth=.35),axis.ticks=element_line(linewidth=.3),
       strip.background=element_blank(),strip.text=element_text(size=9,face="bold",hjust=.5),
       panel.spacing=unit(10,"pt"),plot.margin=margin(3,5,3,3),
       panel.background=element_rect(fill="transparent",color=NA),
       plot.background=element_rect(fill="transparent",color=NA))
stem <- file.path(O,"GA_LTBP3_CTS_GTEx")
w <- 5.4; h <- 1.8
quartz(type="pdf",file=paste0(stem,".pdf"),width=w,height=h,family="Arial",bg="transparent")
print(p)
# Measure actual facet viewports after the final layout draw.
grid.force()
vps <- grid.ls(viewports=TRUE,grobs=FALSE,print=FALSE)$name
vp <- unique(vps[grepl("^panel-[0-9]+-[0-9]+\\.",vps)])
stopifnot(length(vp)==2)
panels <- lapply(seq_along(vp),function(i){
 seekViewport(vp[i]);a<-deviceLoc(unit(0,"npc"),unit(0,"npc"),valueOnly=TRUE)
 b<-deviceLoc(unit(1,"npc"),unit(1,"npc"),valueOnly=TRUE);upViewport(0)
 list(id=letters[i],bbox_pt=c(a$x,a$y,b$x,b$y)*72,grid_id="facets",row_start=0,row_stop=1,col_start=i-1,col_stop=i)
})
write_json(list(schema_version=1,backend="r-ggplot2",figure=list(width_pt=w*72,height_pt=h*72),
 panels=panels,row_groups=list(c("a","b")),exemptions=list()),paste0(stem,".alignment-layout.json"),auto_unbox=TRUE,pretty=TRUE)
dev.off()
ggsave(paste0(stem,".png"),p,width=w,height=h,dpi=600,bg="transparent")
svglite::svglite(paste0(stem,".svg"),width=w,height=h,bg="transparent");print(p);dev.off()
writeLines(c(
 "Code-generated replacement block for the upper-right association plots in the graphical abstract.",
 "Representative locus: LTBP3 / CTS; frozen PP.H4=0.970020977546427.",
 "Left: FinnGen R12 CTS regional GWAS. Right: measured GTEx tibial-nerve LTBP3 eQTL associations in the frozen mirror.",
 "Both plots use the same GRCh38 chromosome-11 window; separate y axes display -log10(P). Each dot is an observed variant association.",
 "All eligible regional GWAS variants are displayed; eQTL values absent from the mirror remain missing and are not imputed. Nominal eQTL mirror coverage=73.71%.",
 "No simulated peaks, interpolation, smoothing, LD coloring, p-value modification or statistical refitting. Regional similarity illustrates this candidate pair and does not establish causality.",
 "Purple denotes GWAS; blue denotes eQTL. PNG is transparent 3240x1080 at600DPI; PDF and SVG are vector exports. Font Arial.",
 "The author-edited graphical abstract was not modified; insert the supplied plot block manually."),file.path(O,"README.txt"))
write_json(list(source_csv=source_path,source_script=file.path(P,"scripts/20_ga_coloc_insert.R"),
 gene="LTBP3",trait="CTS",PP_H4=c$PP_H4,n_GWAS=sum(plot_data$association=="CTS GWAS"),
 n_eQTL=sum(plot_data$association=="GTEx tibial-nerve eQTL"),eQTL_missing=sum(is.na(d$eqtl_p)),
 graphics_only=TRUE,new_statistical_tests=FALSE),file.path(P,"records/GA_GTEx_insert_provenance.json"),auto_unbox=TRUE,pretty=TRUE)
cat("Saved GA LTBP3-CTS/GTEx insert; observed associations only.\n")
