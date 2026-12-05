suppressPackageStartupMessages(library(DEXSeq))

OUT <- "/Volumes/Extreme_SSD/APAURA_Benchmark/Results/single_cell/miR375/SCAPE"
DEST <- file.path(OUT,"Differential")

samples <- c("WT_set1","WT_set2","KO_set1","KO_set2")

design_data <- data.frame(
  condition=factor(c("WT","WT","KO","KO"),levels=c("WT","KO")),
  row.names=samples)

x <- read.delim(file.path(DEST,"pseudobulk_counts.tsv.gz"),
                check.names=FALSE,stringsAsFactors=FALSE)

stopifnot(all(samples %in% names(x)),
          all(is.finite(as.matrix(x[,samples]))),
          all(as.matrix(x[,samples])>=0))

groups <- c("ALL",sort(setdiff(unique(x$cell_type),"ALL")))

GENES <- list()
SITES <- list()
SUMMARY <- list()

run_group <- function(grp) {

  message("\n===== ",grp," =====")

  z <- x[x$cell_type==grp,]
  stopifnot(!anyDuplicated(z$site_id))

  m <- as.matrix(z[,samples])

  keep <- rowSums(m)>0
  z <- z[keep,,drop=FALSE]
  m <- m[keep,,drop=FALSE]

  totals <- rowsum(m,z$gene_id,reorder=FALSE)
  nsites <- table(z$gene_id)

  eligible <- rownames(totals)[
    nsites[rownames(totals)]>=2 &
    apply(totals,1,min)>=5 &
    rowSums(totals[,1:2,drop=FALSE])>=20 &
    rowSums(totals[,3:4,drop=FALSE])>=20]

  z <- z[z$gene_id %in% eligible,,drop=FALSE]
  m <- as.matrix(z[,samples])

  message("Eligible genes: ",length(eligible))
  message("Eligible PAS: ",nrow(z))

  if (!nrow(z)) {
    return(list(
      genes=NULL,sites=NULL,
      summary=data.frame(
        cell_type=grp,eligible=0,tested=0,
        significant=0,candidates=0,status="no_eligible_genes")))
  }

  stopifnot(all(m==floor(m)))
  storage.mode(m) <- "integer"

  feature_ids <- sprintf("PAS%07d",seq_len(nrow(z)))

  dxd <- DEXSeqDataSet(
    countData=m,
    sampleData=design_data,
    design=~sample+exon+condition:exon,
    featureID=feature_ids,
    groupID=z$gene_id)

  dxd <- estimateSizeFactors(dxd)
  dxd <- estimateDispersions(dxd,quiet=TRUE)
  dxd <- testForDEU(dxd,reducedModel=~sample+exon)

  res <- as.data.frame(
    DEXSeqResults(dxd,independentFiltering=FALSE))

  idx <- match(
    paste(z$gene_id,feature_ids,sep=":"),
    paste(res$groupID,res$featureID,sep=":"))

  stopifnot(!anyNA(idx),!anyDuplicated(idx))

  z$pvalue <- res$pvalue[idx]
  z$site_fdr <- res$padj[idx]

  # Replicate-specific polyadenylation usage
  totals <- rowsum(m,z$gene_id,reorder=FALSE)

  pau <- m/totals[
    match(z$gene_id,rownames(totals)),,drop=FALSE]

  for (j in seq_along(samples))
    z[[paste0("PAU_",samples[j])]] <- pau[,j]

  # Equal weighting of biological replicates
  z$PAU_WT <- rowMeans(pau[,1:2,drop=FALSE])
  z$PAU_KO <- rowMeans(pau[,3:4,drop=FALSE])
  z$delta_PAU <- z$PAU_KO-z$PAU_WT

  # Also retain pooled usage for harmonized comparisons
  pooled_wt <- rowSums(m[,1:2,drop=FALSE])
  pooled_ko <- rowSums(m[,3:4,drop=FALSE])

  z$PAU_WT_pooled <- pooled_wt/
    ave(pooled_wt,z$gene_id,FUN=sum)

  z$PAU_KO_pooled <- pooled_ko/
    ave(pooled_ko,z$gene_id,FUN=sum)

  z$delta_PAU_pooled <- z$PAU_KO_pooled-z$PAU_WT_pooled

  genes <- do.call(rbind,lapply(
    split(z,z$gene_id),function(a) {

      valid <- is.finite(a$pvalue)

      # Missing tests do not become significant calls
      p <- if(all(valid))
        min(1,nrow(a)*min(a$pvalue)) else 1

      data.frame(
        cell_type=grp,
        gene_id=a$gene_id[1],
        n_sites=nrow(a),
        n_tested_sites=sum(valid),
        WT_counts=sum(a$WT_set1+a$WT_set2),
        KO_counts=sum(a$KO_set1+a$KO_set2),
        TVD=0.5*sum(abs(a$delta_PAU)),
        TVD_pooled=0.5*sum(abs(a$delta_PAU_pooled)),
        min_site_p=if(any(valid)) min(a$pvalue[valid]) else NA_real_,
        pvalue=p,
        status=if(all(valid)) "ok" else "incomplete_test")
    }))

  rownames(genes) <- NULL

  genes$fdr <- p.adjust(genes$pvalue,method="BH")

  genes$apa_change <- ifelse(
    genes$status=="ok" &
    genes$fdr<=0.05 &
    genes$TVD>=0.10,"yes","no")

  genes <- genes[order(genes$fdr,-genes$TVD),]

  z$gene_fdr <- genes$fdr[match(z$gene_id,genes$gene_id)]

  summary <- data.frame(
    cell_type=grp,
    eligible=nrow(genes),
    tested=sum(genes$status=="ok"),
    significant=sum(genes$status=="ok" & genes$fdr<=0.05),
    candidates=sum(genes$apa_change=="yes"),
    status="completed")

  print(summary)

  list(genes=genes,sites=z,summary=summary)
}

for (grp in groups) {

  result <- run_group(grp)

  GENES[[grp]] <- result$genes
  SITES[[grp]] <- result$sites
  SUMMARY[[grp]] <- result$summary
}

genes <- do.call(rbind,GENES)
sites <- do.call(rbind,SITES)
summary <- do.call(rbind,SUMMARY)

write.table(genes,file.path(DEST,"SCAPE_gene_results.tsv"),
            sep="\t",quote=FALSE,row.names=FALSE)

write.table(sites,file.path(DEST,"SCAPE_site_results.tsv"),
            sep="\t",quote=FALSE,row.names=FALSE)

write.table(summary,file.path(DEST,"SCAPE_summary.tsv"),
            sep="\t",quote=FALSE,row.names=FALSE)

write.table(genes[genes$apa_change=="yes",],
            file.path(DEST,"SCAPE_significant_APA.tsv"),
            sep="\t",quote=FALSE,row.names=FALSE)

capture.output(sessionInfo(),
               file=file.path(DEST,"R_sessionInfo.txt"))

print(summary,row.names=FALSE)

message("\n===== SCAPE DIFFERENTIAL ANALYSIS COMPLETE =====")
