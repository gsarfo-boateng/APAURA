suppressPackageStartupMessages({library(DEXSeq);library(data.table)})
out <- Sys.getenv("OUT")
samples <- c("CTRL_1","CTRL_2","CTRL_3","U1_1","U1_2","U1_3")
x <- fread(file.path(out,"LAPA/retained_clusters_counts.tsv"))
# Exclude ambiguous or overlapping cluster intervals within a strand from formal tests.
setorder(x,chrom,strand,start,end)
x[,overlap:= start < shift(cummax(end),fill=-1),by=.(chrom,strand)]
x[,overlap:=overlap | shift(overlap,type="lead",fill=FALSE),by=.(chrom,strand)]
x <- x[!gene_id %in% unique(x[overlap==TRUE]$gene_id)]
x <- x[rowSums(x[,..samples])>=5]
eligible <- x[,.(eligible=.N>=2 && all(colSums(.SD)>=5)),by=gene_id,.SDcols=samples]
x <- x[gene_id %in% eligible[eligible==TRUE]$gene_id]
stopifnot(nrow(x)>0,!anyDuplicated(x$site_id))
cts <- as.matrix(x[,..samples])
rownames(cts) <- x$site_id
storage.mode(cts) <- "integer"
md <- data.frame(condition=factor(rep(c("CTRL","U1"),each=3),levels=c("CTRL","U1")),row.names=samples)
dxd <- DEXSeqDataSet(cts,md,design=~sample+exon+condition:exon,featureID=x$site_id,groupID=x$gene_id)
dxd <- estimateSizeFactors(dxd)
dxd <- estimateDispersions(dxd)
dxd <- testForDEU(dxd)
r <- as.data.frame(DEXSeqResults(dxd))
stopifnot(!anyDuplicated(r$featureID))
ix <- match(x$site_id,r$featureID)
stopifnot(!anyNA(ix))
x[,pvalue:=r$pvalue[ix]]
x[,padj:=r$padj[ix]]
fwrite(x,file.path(out,"LAPA/DEXSeq_sites.tsv"),sep="\t")
# Conservative Bonferroni gene omnibus across planned retained/testable PAS hypotheses;
# genes with no finite component test remain NA. BH across eligible gene family.
g <- x[,.(n_sites=.N,pvalue=if(any(is.finite(pvalue))) min(1,.N*min(pvalue[is.finite(pvalue)])) else NA_real_),by=gene_id]
g[,fdr:=p.adjust(pvalue,method="BH")]
fwrite(g,file.path(out,"LAPA/DEXSeq_genes.tsv"),sep="\t")
writeLines(capture.output(sessionInfo()),file.path(out,"LAPA/DEXSeq_sessionInfo.txt"))
