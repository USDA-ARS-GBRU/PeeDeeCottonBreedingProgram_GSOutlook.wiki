The process is largely the same as the regular GS model, with an additional matrix of fixed effects included. Separate scripts can be generated using the same process for the no fixed effects model.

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

    # skip if there are no significant SNPs
    if (length(readLines(paste0("./data/", CV, "/plink_", CV,".", pheno, ".assoc.linear.adjusted.filt")))<1) {next}
    # load the SNP GWAS results
    this.GWA <- read.table(paste0("./data/", CV, "/plink_", CV,
                                  ".", pheno, ".assoc.linear.adjusted.filt"),
                           sep = "", header = FALSE)$V1

    # grab the SNPs from this.SNPs
    this.SNPs.signif <- t(this.geno[this.GWA, , drop = FALSE])

    # remove duplicated SNPs
    this.SNPs.signif <- this.SNPs.signif[, !duplicated(this.SNPs.signif, MARGIN = 2), drop = FALSE]

    # scale the SNPs, so we don't need an intercept
    this.SNPs.signif <- scale(this.SNPs.signif)

    BGLR.res <- BGLR(this.pheno.train,
                     ETA = list("SNPs" = list(X = this.SNPs.signif,
                                              model = "FIXED"),
                                "GBLUP" = list(K = this.G,
                                               model = "RKHS")),
                     verbose = FALSE,
                     saveAt = paste0("./trash/", CV, pheno, "_"))

    this.pheno.test <- this.pheno
    this.pheno.test[this.Indivs] <- NA

    CV_collector[names(BGLR.res$yHat), pheno] <- BGLR.res$yHat
  }
  write.table(CV_collector,
              paste0("./out_GWA/GBLUP_preds_CV_", CV, ".txt"),
              sep = "\t",
              col.names = NA,
              row.names = TRUE,
              quote = FALSE)
}

mclapply(X = args[1]:args[2],
         FUN = run_BGLR,
         mc.cores = 8)
```