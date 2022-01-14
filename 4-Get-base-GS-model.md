The GBLUP model is fit with BGLR.

```r
library(BGLR)
library(tidyverse)
library(parallel)

args = commandArgs(trailingOnly=TRUE)

setwd("/lustre/project/gbru/gbru_fy17_005/grant")

run_BGLR <- function(CV) {
  all_data <- read.table("./data/imputed.PD.final.traw", header = TRUE,
                         check.names = FALSE)[, -c(3)]

  names(all_data)[6:ncol(all_data)] <- substr(names(all_data[6:ncol(all_data)]),
                                              start = 4,
                                              stop = nchar(names(all_data[6:ncol(all_data)])))

  rownames(all_data) <- all_data$SNP

  all_data <- data.matrix(all_data[, 6:ncol(all_data)])
  # expand by all the potential phenotypes

  all_pheno <- read.table("./data/phenoMat.txt",
                          sep = "\t", header = TRUE,
                          na.strings = c("-9", NA),
                          check.names = FALSE)
  # rownames(all_pheno) <- all_pheno[, c(1), drop = TRUE]

  # all_pheno <- data.matrix(all_pheno[, -c(1)])
  all_pheno <- data.matrix(all_pheno)

  all_pheno[,] <- apply(all_pheno, MARGIN = 2,
                     scale)

  # make sure the rows match :P
  all_pheno <- all_pheno[colnames(all_data),]
  all(colnames(all_data) == rownames(all_pheno))

  CV_collector <- matrix(nrow = nrow(all_pheno), ncol = ncol(all_pheno))
  colnames(CV_collector) <- colnames(all_pheno)
  rownames(CV_collector) <- rownames(all_pheno)

  CV_collector[,] <- NA

  # load the genetic data
  this.SNPs <- read.table(paste0("./data/", CV, "/plink_", CV, ".traw"), header = TRUE,
                          check.names = FALSE)$SNP
  this.Indivs <- read.table(paste0("./data/", CV, "/plink_", CV, ".traw"), header = TRUE,
                                         check.names = FALSE)
  this.Indivs <- names(this.Indivs)[7:ncol(this.Indivs)]
  this.Indivs <- substr(this.Indivs,
                        start = 4,
                        stop = nchar(this.Indivs))

  this.geno <- all_data[this.SNPs, ]

  this.G <- scale(t(this.geno))
  this.G <- tcrossprod(this.G)/ncol(this.G)

  for (pheno in colnames(all_pheno)) {
    this.pheno <- scale(all_pheno[, pheno])[,1]
    this.pheno.train <- this.pheno
    this.pheno.train[] <- NA
    this.pheno.train[this.Indivs] <- this.pheno[this.Indivs]

    BGLR.res <- BGLR(this.pheno.train,
                     ETA = list("GBLUP" = list(K = this.G,
                                               model = "RKHS")),
                     verbose = FALSE,
                     saveAt = paste0("./trash/", CV, pheno, "_"))

    this.pheno.test <- this.pheno
    this.pheno.test[this.Indivs] <- NA

    CV_collector[names(BGLR.res$yHat), pheno] <- BGLR.res$yHat
  }
  write.table(CV_collector,
              paste0("./out/GBLUP_preds_CV_", CV, ".txt"),
              sep = "\t",
              col.names = NA,
              row.names = TRUE,
              quote = FALSE)
}

mclapply(X = args[1]:args[2],
         FUN = run_BGLR,
         m)
```

To make this process faster, the job is submitted to a compute cluster (this takes 1 min to run on CERES):

```bash
#!/bin/bash

#SBATCH --time=1:00:00   # walltime limit (HH:MM:SS)
#SBATCH --nodes=1   # number of nodes
#SBATCH --ntasks-per-node=8   # 2 processor core(s) per node X 2 threads per core
#SBATCH --mem=8G   # maximum memory per node
#SBATCH --partition=short    # standard node(s)
#SBATCH --job-name="BGLR_XXX"
#SBATCH --mail-user=gtbillin@ncsu.edu   # email address
#SBATCH --mail-type=BEGIN
#SBATCH --mail-type=END
#SBATCH --mail-type=FAIL
#SBATCH --output="slurm-%j.out" # job standard output file (%j replaced by job id)
#SBATCH --error="slurm-%j.out" # job standard error file (%j replaced by job id)

source /etc/profile.d/00-modulepath.sh

cd /lustre/project/gbru/gbru_fy17_005/grant/
date

# LOAD MODULES, INSERT CODE, AND RUN YOUR PROGRAMS HERE
module load r/4.0.3

Rscript runBGLR_HPC.R XXX > R.out
```

The jobs are generated with the following python script:

```python
# make jobs

import sys

with open("BGLRxTemplate.sh", "r") as infile:
    inf = infile.read()

names = ["1 8", "9 16", "17 24", "25 32", "33 40", "41 48", "49 56", "57 64", "65 72", "73 80", "81 88", "89 96", "97 100"
]


for n in names:
    txt = inf.replace("XXX", n)
    with open("./jobs/BGLR_"+n.replace(" ", "-")+".sh", "w", newline = "\n") as outfile:
        outfile.write(txt)
```