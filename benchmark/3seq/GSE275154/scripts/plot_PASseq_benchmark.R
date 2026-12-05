#!/usr/bin/env Rscript
# APAURA v0.10.1 | GSE275154 | Control AMO vs U1 AMO
# Read existing results only; no differential analysis or input changes.
# Usage: Rscript plot_PASseq_benchmark.R [benchmark_results_directory]

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

args <- commandArgs(trailingOnly=TRUE)
ROOT <- if(length(args)) args[1] else "/Volumes/Extreme_SSD/APAURA_Benchmark/Results/3seq/GSE275154"
C <- file.path(ROOT,"Comparison")
F <- file.path(ROOT,"Figures","PASseq_benchmark_R")
dir.create(F,recursive=TRUE,showWarnings=FALSE)

read_tsv <- function(name) {
  f <- file.path(C,paste0(name,".tsv"))
  if(!file.exists(f)) stop("Missing input: ",f)
  read.delim(f,check.names=FALSE,stringsAsFactors=FALSE,na.strings=c("","NA","NaN"),quote="",comment.char="")
}
need <- function(x,cols) stopifnot(all(cols %in% names(x)))
fmt <- function(x) formatC(x,format="d",big.mark=",")
flag <- function(x) !is.na(x) & tolower(as.character(x)) %in% c("true","t","1")
num <- function(x) as.numeric(x)
METHODS <- c("APAURA","LAPA + DEXSeq")
COL <- setNames(c("#31688E","#209B89"),METHODS)
method <- function(x) factor(ifelse(x=="LAPA+DEXSeq",METHODS[2],x),levels=METHODS)

s <- read_tsv("tool_summary")
p <- read_tsv("PAS_coordinate_concordance")
g <- read_tsv("jointly_tested_genes")
i <- read_tsv("IPA_direction_summary")
a <- read_tsv("APAURA_gene_results")
ia <- read_tsv("APAURA_IPA_all_genes")
il <- read_tsv("LAPA_IPA_all_genes")
cg <- read_tsv("gene_concordance")

need(s,c("method","catalog_sites","catalog_genes","tested_genes","significant_genes","harmonized_candidates","runtime_seconds","peak_RSS_GiB"))
need(p,c("tolerance_bp","APAURA_matched_pct","LAPA_matched_pct"))
need(g,c("gene_id","harmonized_tvd_APAURA","harmonized_tvd_LAPA"))
need(i,c("threshold","direction","APAURA_native_IPA_label","LAPA_descriptive_IPA"))
need(a,c("gene_id","native_candidate","primary_mechanism","apa_architecture"))
need(ia,c("gene_id","gene_name","delta_ipa_usage","control_ipa_usage","case_ipa_usage"))
need(il,c("gene_id","delta_ipa_usage","control_ipa_usage","case_ipa_usage"))
need(cg,c("criterion","jointly_evaluable","APAURA","LAPA","intersection","union","Jaccard"))
stopifnot(nrow(s)==2, setequal(s$method,c("APAURA","LAPA+DEXSeq")),!anyDuplicated(g$gene_id),!anyDuplicated(a$gene_id),!anyDuplicated(ia$gene_id),!anyDuplicated(il$gene_id))
s$method <- method(s$method)
s <- s[order(s$method),]
stopifnot(!anyNA(s$method),all(s$runtime_seconds>0),all(s$peak_RSS_GiB>0))

# PDF text remains vector/editable; Cairo embeds fonts where available.
use_cairo <- FALSE
DEV <- if(use_cairo) grDevices::cairo_pdf else grDevices::pdf
if(!use_cairo) message("Cairo unavailable; using standard vector PDF with Helvetica.")

th <- theme_classic(base_size=14,base_family="sans") +
  theme(plot.title=element_text(face="bold",size=15,margin=margin(b=6)),
        plot.subtitle=element_text(size=10.5,colour="grey35",margin=margin(b=8)),
        axis.title=element_text(size=13,face="bold"),
        axis.text=element_text(size=11.5,colour="grey15"),
        legend.title=element_blank(),legend.position="top",
        legend.text=element_text(size=11),legend.key.height=grid::unit(0.35,"cm"),
        plot.caption=element_text(size=9,colour="grey35",hjust=0,margin=margin(t=8)),
        plot.margin=margin(12,16,10,12))
fill_method <- scale_fill_manual(values=COL,drop=FALSE)
colour_method <- scale_colour_manual(values=COL,drop=FALSE)
dodge <- position_dodge(width=.78)

# A. Gene coverage and differential candidate counts.
metrics <- c("catalog_genes","tested_genes","significant_genes","harmonized_candidates")
labels <- c("Detected","Tested","FDR <= 0.05","FDR + TVD")
d <- do.call(rbind,lapply(seq_along(metrics),function(j)
  data.frame(method=s$method,metric=labels[j],n=num(s[[metrics[j]]]))))
d$metric <- factor(d$metric,levels=labels)
P1 <- ggplot(d,aes(metric,n,fill=method)) +
  geom_col(position=dodge,width=.69) +
  geom_text(aes(label=fmt(n)),position=dodge,vjust=-.45,size=3.3) +
  fill_method + scale_y_continuous(labels=scales::label_comma(),expand=expansion(mult=c(0,.18))) +
  labs(x=NULL,y="Genes",title="Gene detection and differential APA",subtitle="TVD threshold = 0.10; nominal FDR <= 0.05") + th +
  theme(axis.text.x=element_text(angle=20,hjust=1))

# B. One-to-one PAS coordinate matches, relative to each catalog.
b <- rbind(data.frame(bp=p$tolerance_bp,matched=p$APAURA_matched_pct,method=METHODS[1]),
           data.frame(bp=p$tolerance_bp,matched=p$LAPA_matched_pct,method=METHODS[2]))
b$method <- factor(b$method,levels=METHODS)
P2 <- ggplot(b,aes(bp,matched,colour=method,shape=method,group=method)) +
  geom_line(linewidth=.9) + geom_point(size=3.2) +
  geom_text(aes(label=sprintf("%.1f%%",matched)),vjust=-1,size=3.4,show.legend=FALSE) +
  colour_method + scale_shape_manual(values=c(16,17)) +
  scale_x_continuous(breaks=c(10,20,50),expand=expansion(mult=c(.12,.12))) +
  scale_y_continuous(limits=c(0,100),breaks=seq(0,100,20),expand=expansion(mult=c(0,.02))) +
  labs(x="Matching tolerance (bp)",y="Catalog PAS matched (%)",title="PAS-coordinate concordance",subtitle="Same gene, chromosome and strand; one-to-one") + th

# C. Replicate-mean TVD agreement. A vector scatter, not a raster image.
z <- g[is.finite(g$harmonized_tvd_APAURA) & is.finite(g$harmonized_tvd_LAPA),]
stopifnot(nrow(z)>1,all(z$harmonized_tvd_APAURA>=0 & z$harmonized_tvd_APAURA<=1+1e-8),all(z$harmonized_tvd_LAPA>=0 & z$harmonized_tvd_LAPA<=1+1e-8))
rho <- cor(z$harmonized_tvd_APAURA,z$harmonized_tvd_LAPA,method="spearman")
P3 <- ggplot(z,aes(harmonized_tvd_APAURA,harmonized_tvd_LAPA)) +
  geom_point(colour=COL[1],alpha=.22,size=.75) +
  geom_abline(slope=1,intercept=0,linetype="dashed",colour="grey35",linewidth=.65) +
  annotate("label",x=.04,y=.96,label=sprintf("Spearman rho = %.3f\nn = %s",rho,fmt(nrow(z))),hjust=0,vjust=1,size=4,label.size=0,fill="white") +
  scale_x_continuous(breaks=seq(0,1,.25)) + scale_y_continuous(breaks=seq(0,1,.25)) +
  coord_equal(xlim=c(0,1),ylim=c(0,1)) +
  labs(x="APAURA TVD",y="LAPA TVD",title="Gene-level effect agreement",subtitle="Jointly tested and effect-evaluable genes") + th

# D. Primary mechanism, not gene architecture.
h <- a[flag(a$native_candidate),]
keys <- c("IPA","TUTR","internal_exon","ALE","none")
mlab <- c("IPA","TUTR","Internal exon","ALE","No mechanism")
stopifnot(all(h$primary_mechanism %in% keys))
mech <- data.frame(mechanism=factor(mlab,levels=rev(mlab)),n=as.integer(table(factor(h$primary_mechanism,levels=keys))))
P4 <- ggplot(mech,aes(n,mechanism,fill=mechanism)) +
  geom_col(width=.65,show.legend=FALSE) + geom_text(aes(label=fmt(n)),hjust=-.15,size=4) +
  scale_fill_manual(values=setNames(c("#209B89","#31688E","#9370B6","#CC9944","#AAAAAA"),mlab)) +
  scale_x_continuous(labels=scales::label_comma(),expand=expansion(mult=c(0,.20))) +
  labs(x="Candidate genes",y=NULL,title="APAURA primary changed mechanisms",subtitle=paste0(fmt(nrow(h))," native FDR + effect-filtered genes")) + th

# E. IPA gain/loss; label the different inference scopes explicitly.
stopifnot(all(i$direction %in% c("gain","loss")),all(i$threshold %in% c(.10,.15)))
order_ipa <- c("Gain\n10%","Loss\n10%","Gain\n15%","Loss\n15%")
i$label <- paste0(ifelse(i$direction=="gain","Gain","Loss"),"\n",round(100*i$threshold),"%")
e <- rbind(data.frame(label=i$label,n=i$APAURA_native_IPA_label,method=METHODS[1]),
           data.frame(label=i$label,n=i$LAPA_descriptive_IPA,method=METHODS[2]))
e$method <- factor(e$method,levels=METHODS)
e$label <- factor(e$label,levels=order_ipa)
P5 <- ggplot(e,aes(label,n,fill=method)) + geom_col(position=dodge,width=.69) +
  geom_text(aes(label=fmt(n)),position=dodge,vjust=-.45,size=3.6) + fill_method +
  scale_y_continuous(labels=scales::label_comma(),expand=expansion(mult=c(0,.18))) +
  labs(x="Direction and absolute IPA usage threshold",y="Genes",title="Direction of IPA changes",subtitle="Native APAURA labels vs descriptive LAPA intronic usage") + th

# F. Representative loci, including SFPQ as a discordant example.
GENES <- c("KPNB1","TARDBP","YBX1","DHX9","METTL13","NPM1","SFPQ")
u <- merge(ia[ia$gene_name %in% GENES,c("gene_id","gene_name","delta_ipa_usage")],
           il[,c("gene_id","delta_ipa_usage")],by="gene_id",suffixes=c("_A","_L"))
stopifnot(nrow(u)==length(GENES),setequal(u$gene_name,GENES))
write.table(u,file.path(F,"Representative_IPA_values.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
f <- rbind(data.frame(gene=u$gene_name,delta=100*u$delta_ipa_usage_A,method=METHODS[1]),
           data.frame(gene=u$gene_name,delta=100*u$delta_ipa_usage_L,method=METHODS[2]))
f$gene <- factor(f$gene,levels=rev(GENES))
f$method <- factor(f$method,levels=METHODS)
P6 <- ggplot(f,aes(delta,gene,fill=method)) + geom_vline(xintercept=0,colour="grey40",linewidth=.5) +
  geom_col(position=dodge,width=.7) + fill_method +
  scale_x_continuous(expand=expansion(mult=c(.08,.1))) +
  labs(x="IPA usage change (percentage points)",y=NULL,title="Representative IPA loci",subtitle="U1 AMO minus control AMO") + th

# G-H. Analysis runtime and max stage RSS, excluding shared preprocessing.
perf <- function(value,ylab,title,subtitle) {
  d <- data.frame(method=s$method,value=value)
  ggplot(d,aes(method,value,fill=method)) + geom_col(width=.58,show.legend=FALSE) +
    geom_text(aes(label=sprintf("%.2f",value)),vjust=-.45,size=4.3) + fill_method +
    scale_y_continuous(expand=expansion(mult=c(0,.18))) +
    labs(x=NULL,y=ylab,title=title,subtitle=subtitle) + th
}
P7 <- perf(s$runtime_seconds/60,"Runtime (minutes)","Computational runtime","Sum of successful analysis stages")
P8 <- perf(s$peak_RSS_GiB,"Peak RSS (GiB)","Memory consumption","Maximum individual stage RSS")

# Supplement 1. Call-set overlap with explicit joint universe.
co <- cg[cg$criterion=="Harmonized_TVD_10pct",]
stopifnot(nrow(co)==1,co$intersection<=min(co$APAURA,co$LAPA),co$union==co$APAURA+co$LAPA-co$intersection,co$jointly_evaluable>=co$union)
ov_names <- c("Shared","APAURA only","LAPA only","Neither")
ov <- data.frame(group=factor(ov_names,levels=rev(ov_names)),n=c(co$intersection,co$APAURA-co$intersection,co$LAPA-co$intersection,co$jointly_evaluable-co$union))
P9 <- ggplot(ov,aes(n,group,fill=group)) + geom_col(width=.65,show.legend=FALSE) +
  geom_text(aes(label=fmt(n)),hjust=-.15,size=4) +
  scale_fill_manual(values=setNames(c("#49566B",COL[1],COL[2],"#B0B0B0"),ov_names)) +
  scale_x_continuous(labels=scales::label_comma(),expand=expansion(mult=c(0,.20))) +
  labs(x="Genes",y=NULL,title="Differential APA call overlap",subtitle=sprintf("Joint n = %s; Jaccard = %.3f",fmt(co$jointly_evaluable),co$Jaccard)) + th

# Supplement 2. Gene architecture, with single PAS and unresolved shown separately.
arch_keys <- c("TUTR","MIXED","ALE","SINGLE_PAS","UNRESOLVED")
arch_labels <- c("TUTR","Mixed","ALE","Single PAS","Unresolved")
stopifnot(all(toupper(h$apa_architecture) %in% arch_keys))
arch <- data.frame(architecture=factor(arch_labels,levels=rev(arch_labels)),n=as.integer(table(factor(toupper(h$apa_architecture),levels=arch_keys))))
P10 <- ggplot(arch,aes(n,architecture,fill=architecture)) + geom_col(width=.65,show.legend=FALSE) +
  geom_text(aes(label=fmt(n)),hjust=-.15,size=4) +
  scale_fill_manual(values=setNames(c("#31688E","#9370B6","#CC9944","#A7AFB8","#717983"),arch_labels)) +
  scale_x_continuous(labels=scales::label_comma(),expand=expansion(mult=c(0,.2))) +
  labs(x="Candidate genes",y=NULL,title="APAURA gene architecture",subtitle="Native candidates; architecture is distinct from mechanism") + th

# Supplement 3. KPNB1, the published example. Group means, not error bars.
k <- merge(ia[ia$gene_name=="KPNB1",c("gene_id","control_ipa_usage","case_ipa_usage")],
           il[,c("gene_id","control_ipa_usage","case_ipa_usage")],by="gene_id",suffixes=c("_A","_L"))
stopifnot(nrow(k)==1)
k <- data.frame(method=factor(rep(METHODS,each=2),levels=METHODS),condition=factor(rep(c("Control AMO","U1 AMO"),2),levels=c("Control AMO","U1 AMO")),usage=100*c(k$control_ipa_usage_A,k$case_ipa_usage_A,k$control_ipa_usage_L,k$case_ipa_usage_L))
P11 <- ggplot(k,aes(method,usage,fill=condition)) + geom_col(position=dodge,width=.69) +
  geom_text(aes(label=sprintf("%.2f%%",usage)),position=dodge,vjust=-.45,size=4) +
  scale_fill_manual(values=c("Control AMO"="#7894B0","U1 AMO"="#209B89")) +
  scale_y_continuous(limits=c(0,100),expand=expansion(mult=c(0,.02))) +
  labs(x=NULL,y="IPA usage (%)",title="KPNB1 intronic polyadenylation",subtitle="Condition-level estimates from each workflow") + th

plots <- list(Gene_detection=P1,PAS_coordinate_concordance=P2,TVD_correlation=P3,Primary_mechanisms=P4,IPA_direction=P5,Representative_IPA_genes=P6,Runtime=P7,Memory=P8,Gene_overlap=P9,Gene_architecture=P10,KPNB1_IPA_usage=P11)

save_pdf <- function(plot,name,width=7.6,height=5.4) {
  path <- file.path(F,paste0(name,".pdf"))
  tmp <- tempfile(fileext=".pdf")
  on.exit(unlink(tmp),add=TRUE)
  ggsave(filename=tmp,plot=plot,device="pdf",width=width,height=height,units="in",bg="white",useDingbats=FALSE)
  stopifnot(file.exists(tmp),file.info(tmp)$size>1000)
  if(!file.copy(tmp,path,overwrite=TRUE)) stop("Cannot copy PDF to: ",path)
  stopifnot(file.exists(path),file.info(path)$size>1000)
  message("PASS: ",path)
}
for(n in names(plots)) save_pdf(plots[[n]],n)

main <- wrap_plots(plots[1:8],ncol=2,byrow=TRUE) +
  plot_annotation(title="APAURA PAS-seq benchmark | GSE275154",subtitle="HEK293T | Control AMO vs U1 AMO | 3 biological replicates per condition",tag_levels="A",caption="Nominal FDR; shared filtered BAMs; tool-specific PAS catalogs. LAPA IPA changes are descriptive.\nRuntime excludes shared preprocessing; memory is maximum stage RSS.",theme=theme(plot.title=element_text(face="bold",size=22),plot.subtitle=element_text(size=13,colour="grey30"),plot.caption=element_text(size=10,hjust=0)))
main <- main & theme(plot.tag=element_text(face="bold",size=18))
save_pdf(main,"APAURA_GSE275154_benchmark",width=15,height=19)

supp <- wrap_plots(plots[9:11],ncol=2) + plot_annotation(title="Supplementary PAS-seq comparisons",tag_levels="A")
supp <- supp & theme(plot.tag=element_text(face="bold",size=18))
save_pdf(supp,"APAURA_GSE275154_supplementary",width=15,height=10.5)

writeLines(capture.output(sessionInfo()),file.path(F,"R_sessionInfo.txt"))
writeLines(c("APAURA v0.10.1 | GSE275154",paste("Input:",ROOT),paste("Device:",if(use_cairo) "cairo_pdf" else "pdf"),"TVD uses replicate means on tool-specific PAS catalogs.","IPA labels: native APAURA vs descriptive LAPA with gene-wide significance.","All inference results are nominal FDR; no recalibration performed.","Single PAS and unresolved shown separately from resolved gene architectures.","No published IPA gene list overlap or sensitivity is claimed."),file.path(F,"Figure_notes.txt"))
message("FIGURES COMPLETE: ",F)
