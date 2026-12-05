set.seed(20261206)

base <- "/Volumes/Extreme_SSD/APAURA_Benchmark"
out <- file.path(base,"Results/statistical_validation/DM_heterogeneous_final")

counts <- read.delim(file.path(base,
  "Results/direct_RNA/GSE158985/APAURA_StatReporting_Step2/details/pas_counts.tsv"),
  check.names=FALSE)

samples <- c("WT_1","WT_2","KO_1","KO_2")

pool <- split(counts[,samples],counts$gene_id)

pool <- Filter(function(x)
  nrow(x)>=2 && all(colSums(x)>=10),pool)

cat("Empirical genes available:",length(pool),"\n")

N_GENES <- 300
N_RUNS <- 100

design <- expand.grid(
  replicates=c(2,4),
  precision=20,
  scenario=c("null","mixed"),
  iteration=seq_len(N_RUNS),
  stringsAsFactors=FALSE)

design <- subset(design,scenario=="null" | iteration<=30)

input <- file.path(out,"simulation_counts.tsv")
truth <- file.path(out,"simulation_truth.tsv")

cat("batch\tgene_id\tgroup\tcounts\n",file=input)

truth_rows <- list()

for(b in seq_len(nrow(design))) {

  d <- design[b,]
  batch <- sprintf("B%03d",b)
  ids <- sample(names(pool),N_GENES)
  true_precision <- sample(rep(c(5,20,100),length.out=N_GENES))

  alternatives <- if(d$scenario=="mixed")
    sample(ids,round(N_GENES*0.20)) else character()

  rows <- vector("list",N_GENES)

  for(i in seq_along(ids)) {

    g <- ids[i]
    x <- as.matrix(pool[[g]])

    p0 <- rowSums(x)+0.5
    p0 <- p0/sum(p0)

    p1 <- p0
    alternative <- g %in% alternatives

    if(alternative) {
      target <- which.min(p0)
      shift <- 0.25/(1-p0[target])
      p1 <- (1-shift)*p0
      p1[target] <- p1[target]+shift
    }

    groups <- rep(c(0,1),each=d$replicates)

    depths <- sample(colSums(x),length(groups),
                     replace=TRUE)

    y <- t(vapply(seq_along(groups),function(s) {

      p <- if(groups[s]==0) p0 else p1

      z <- rgamma(length(p),shape=p*true_precision[i])
      z <- z/sum(z)

      as.integer(rmultinom(1,depths[s],z))

    },integer(length(p0))))

    proportions <- y/rowSums(y)

    observed_APD <- 0.5*sum(abs(
      colMeans(proportions[groups==1,,drop=FALSE])-
      colMeans(proportions[groups==0,,drop=FALSE])))

    rows[[i]] <- data.frame(
      batch=batch,
      gene_id=g,
      group=groups,
      counts=apply(y,1,paste,collapse=","))

    truth_rows[[length(truth_rows)+1]] <- data.frame(
      batch=batch,gene_id=g,
      replicates=d$replicates,
      precision=true_precision[i],
      scenario=d$scenario,
      iteration=d$iteration,
      alternative=alternative,
      n_sites=length(p0),
      true_APD=0.5*sum(abs(p1-p0)),
      observed_APD=observed_APD)
  }

  write.table(do.call(rbind,rows),input,
              sep="\t",quote=FALSE,row.names=FALSE,
              col.names=FALSE,append=TRUE)

  cat(batch,d$scenario,
      "replicates:",d$replicates,
      "precision:",d$precision,"\n")
}

write.table(do.call(rbind,truth_rows),truth,
            sep="\t",quote=FALSE,row.names=FALSE)

cat("Simulation generation complete\n")
