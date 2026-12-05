#!/usr/bin/env bash
set -euo pipefail
C="${CONDA_EXE:-conda}"
BASE=/Volumes/Extreme_SSD/APAURA_Benchmark
TOOLS="$BASE/tools"
mkdir -p "$TOOLS"
# LAPA 0.0.5 source requires numpy <=1.23. Retain an isolated older stack.
if ! "$C" run -n apaura_lapa python --version >/dev/null 2>&1; then
  "$C" create -y -n apaura_lapa -c conda-forge -c bioconda python=3.9 numpy=1.23.0 'pandas<2' 'scipy<1.12' pip setuptools wheel pysam pybigwig pyranges sorted-nearest
fi
if [[ ! -d "$TOOLS/LAPA/.git" ]]; then git clone https://github.com/mortazavilab/lapa.git "$TOOLS/LAPA"; fi
"$C" run -n apaura_lapa python -m pip install "$TOOLS/LAPA"
"$C" run -n apaura_lapa lapa --help
if ! "$C" run -n apaura_isoquant python --version >/dev/null 2>&1; then
  "$C" create -y -n apaura_isoquant -c conda-forge python=3.11 pip
fi
"$C" run -n apaura_isoquant python -m pip install 'isoquant==3.11.0'
"$C" run -n apaura_isoquant isoquant --version
if ! "$C" run -n apaura_compare python --version >/dev/null 2>&1; then
  "$C" create -y -n apaura_compare -c conda-forge python=3.11 numpy pandas scipy matplotlib
fi
if [[ ! -d "$TOOLS/APALORD/.git" ]]; then git clone https://github.com/markandtwin/APALORD.git "$TOOLS/APALORD"; fi
Rscript - "$TOOLS/APALORD" <<'RSCRIPT'
args <- commandArgs(TRUE)
options(repos=c(CRAN="https://cloud.r-project.org"))
if(!requireNamespace("BiocManager",quietly=TRUE)) install.packages("BiocManager")
if(!requireNamespace("remotes",quietly=TRUE)) install.packages("remotes")
options(repos=BiocManager::repositories())
BiocManager::install(c("DEXSeq","Rsamtools","GenomicRanges","GenomicAlignments","data.table"),ask=FALSE,update=FALSE)
remotes::install_local(args[1],dependencies=NA,upgrade="never",build_vignettes=FALSE)
library(APALORD)
library(DEXSeq)
print(packageVersion("APALORD"))
RSCRIPT
git -C "$TOOLS/LAPA" rev-parse HEAD
git -C "$TOOLS/APALORD" rev-parse HEAD
