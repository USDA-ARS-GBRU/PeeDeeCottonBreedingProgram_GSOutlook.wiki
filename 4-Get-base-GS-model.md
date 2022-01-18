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

These basic results can be plotted in r:

```r
library(tidyverse)

setwd("I:/My Drive/Grant_Billings_SharedWorkingFolder/PD_Paper2/calcMeans_GS")


all_data <- read.table("../GWAS_repeat/data/imputed.PD.final.traw", header = TRUE,
                       check.names = FALSE)[, -c(3)]

names(all_data)[6:ncol(all_data)] <- substr(names(all_data[6:ncol(all_data)]),
                                            start = 4,
                                            stop = nchar(names(all_data[6:ncol(all_data)])))

rownames(all_data) <- all_data$SNP

all_data <- data.matrix(all_data[, 6:ncol(all_data)])
# expand by all the potential phenotypes
all_pheno <- read.table("../calcMeans/phenoMat.txt", 
                        sep = "\t", header = TRUE,
                        na.strings = c("-9", NA),
                        check.names = FALSE)

all_pheno <- data.matrix(all_pheno)

# rescale each phenotype
all_pheno[,] <- apply(all_pheno, MARGIN = 2, 
                      scale)

# make sure the rows match :P
all_pheno <- all_pheno[colnames(all_data),]
all(colnames(all_data) == rownames(all_pheno))

CV_test_list <- list()

# get the tested indiv
for (CV in 1:100) {
  this.Indivs <- read.table(paste0("../GWAS_repeat/indivs/", CV, ".txt"), header = FALSE,
                            check.names = FALSE)[, c(2), drop = TRUE]
  
  CV_test_list[[CV]] <- this.Indivs
}
rm(this.Indivs)

# read in the CV_pred_vals
CV_pred_vals <- list()

for (CV in 1:100) {
  this.preds <- read.table(paste0("G:/tmp/gs/out/GBLUP_preds_CV_", CV,".txt"),
                           sep = "\t", header = TRUE, check.names = FALSE)
  rownames(this.preds) <- this.preds[, c(1), drop = TRUE]
  this.preds <- data.matrix(this.preds[, -c(1)])
  CV_pred_vals[[CV]] <- this.preds
}


for (CV in 1:100) {
  # set all the training data points to NAs
  CV_censor <- CV_test_list[[CV]]
  
  CV_pred_vals[[CV]][CV_censor, ] <- NA
}


# store CORs
CV_corr <- list()
for (CV in 1:100) {
  print(CV)
  this.pred <- CV_pred_vals[[CV]]

  # CV yHat along rows; actual along columns
  this.mat <- matrix(data = NA, nrow = ncol(all_pheno), ncol = ncol(all_pheno),
                     dimnames = list(colnames(all_pheno), colnames(all_pheno)))
  for (obs in colnames(this.pred)) {
    for (exp in colnames(all_pheno)) {
      # skip if all values are NA
      if (all(is.na(this.pred[, obs]))) {next}
      this.mat[obs, exp] <- cor(this.pred[, obs],
                                all_pheno[, exp],
                                use = "complete.obs")
    }
  }
  CV_corr[[CV]] <- this.mat
}

# save the correlations for later use so we don't have to process all these
# files again
save(CV_corr, file = "corrs.RData")

# grab the tests where train and test location/trait are the same
diags <- lapply(CV_corr, diag) %>% do.call(rbind, .)

diags %>%
  data.frame(., check.names = FALSE) %>%
  add_column(., "CV" = 1:100, .before = 1) %>%
  pivot_longer(., cols = 2:ncol(.),
               names_to = c("YEARLOC_TRAIT"),
               values_to = "r") %>%
  separate(., YEARLOC_TRAIT, into = c("YEARLOC", "TRAIT"),
           extra = "merge") -> diag_long

write.table(diag_long, file = "all_r_self.txt",
            sep = "\t",
            col.names = TRUE,
            row.names = FALSE, quote = FALSE)

# read in the file to make sure we're working with a "fresh" copy
read.table("all_r_self.txt", 
           header = TRUE) -> diag_long

# convert to a large table, with the mean for each combination
diag_long %>%
  group_by(., TRAIT, YEARLOC) %>%
  summarize(mean = mean(r, na.rm = TRUE)) %>%
  as.data.frame %>% 
  pivot_wider(., names_from = YEARLOC, values_from = mean) %>% 
  relocate(., OVERALL, .after = TRAIT) %>%
  write.table(., "all_r_self_reformat.txt", sep =  "\t", row.names = FALSE,
              col.names = TRUE, quote = FALSE)

# divide by sqrt heritability here
herit.overall  <- read.table("../calcMeans/heret_overall.txt", sep = "\t",
                            header = TRUE)
herit.yearloc <- read.table("../calcMeans/heret_yearloc.txt", sep = "\t",
                             header = TRUE) %>%
  separate(., yearloc_trait, into = c("yearloc", "trait"),
           extra = "merge")

# set those with heret < 0.01 as NA
herit.yearloc[herit.yearloc < 0.01] <- NA

herits <- rbind(cbind(data.frame("yearloc" = rep("OVERALL", nrow(herit.overall))),
                      herit.overall),
                herit.yearloc)

colnames(herits)[1:2] <- c("YEARLOC", "TRAIT")

diag_long.rescaled <- left_join(diag_long, herits)
diag_long.rescaled$r_rescaled <- with(diag_long.rescaled, r / sqrt(H_family))

# fix values < 0 or > 1
diag_long.rescaled$r_rescaled[diag_long.rescaled$r_rescaled < 0] <- 0
diag_long.rescaled$r_rescaled[diag_long.rescaled$r_rescaled > 1] <- 1

# now save the rescaled file
write.table(diag_long.rescaled, file = "all_r_self_byheret.txt",
            sep = "\t",
            col.names = TRUE,
            row.names = FALSE, quote = FALSE)

# now make the reformat file
diag_long.rescaled %>%
  group_by(., TRAIT, YEARLOC) %>%
  summarize(mean = mean(r_rescaled, na.rm = TRUE)) %>%
  as.data.frame %>% 
  pivot_wider(., names_from = YEARLOC, values_from = mean) %>% 
  relocate(., OVERALL, .after = TRAIT) %>%
  write.table(., "all_r_self_reformat_byheret.txt", sep =  "\t", row.names = FALSE,
              col.names = TRUE, quote = FALSE)

# reload the trait_dict, for labelling the plot
read.table("../helpers/trait_dict.txt", sep = "\t", header = TRUE,
           comment.char = "$") -> trait_dict

# replace traits with readable names
diag_long.rescaled$TRAIT <- factor(trait_dict[match(diag_long.rescaled$TRAIT, 
                                                    trait_dict$old_name),
                                   "short_name"],
                        ordered = TRUE,
                        levels = trait_dict$short_name)

# set the YEARLOCs so theyre in some kind of order
YEARLOC.ord <- c("OVERALL",
                 sort(unique(diag_long.rescaled$YEARLOC)[unique(diag_long.rescaled$YEARLOC) != "OVERALL"]))
diag_long.rescaled$YEARLOC <- factor(diag_long.rescaled$YEARLOC,
                                     ordered = TRUE, 
                                     levels = YEARLOC.ord)

library(ggh4x)
# plot the results
p <- ggplot(diag_long.rescaled, 
       aes(x = YEARLOC, y = r_rescaled, fill = YEARLOC)) +
  geom_boxplot() +
  facet_wrap(~TRAIT, labeller = label_wrap_gen(10),
             nrow = 4) +
  scale_fill_manual(values = c("black",
                               "lightblue", "cadetblue", "cadetblue4",
                               "lightgreen", "green", "darkgreen",
                               "lightpink", "lightpink3",
                               "orange", "darkorange",
                               "orchid", "purple",
                               "peru", "saddlebrown")) +
  theme_bw() +
  theme(text = element_text(size = 15),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.title.x = element_blank()) +
  geom_hline(yintercept = 0, linetype = "solid", 
             color = "red") +
  geom_hline(yintercept = 0.5, linetype = "dashed",
             color = "black") +
  geom_hline(yintercept = 0.7, linetype = "twodash",
             color = "darkgreen")

g <- ggplot_gtable(ggplot_build(p))
strips <- which(grepl('strip-', g$layout$name))


# repair the colors so theyre taken correctly
# get the vector
color.vec <- rev(trait_dict$color)
color.vec <- c(color.vec[7:1],
               color.vec[14:8],
               color.vec[21:15],
               color.vec[28:22])

# # # to test what order the color should be in, try this palette
# color.vec <- apply(colorRamp(c("white", "black"))(1:28/28),
#                    MARGIN = 1,
#                    FUN = function(x) rgb(x[1], x[2], x[3], maxColorValue = 255))
ct = 0
for (i in seq_along(strips)) {
  k <- which(grepl('rect', g$grobs[[strips[i]]]$grobs[[1]]$childrenOrder))
  l <- which(grepl('titleGrob', g$grobs[[strips[i]]]$grobs[[1]]$childrenOrder))
  if (length(k) == 0) {next}
  ct = ct+1
  print(paste(ct, i, k, l))
  g$grobs[[strips[i]]]$grobs[[1]]$children[[k]]$gp$fill <- color.vec[i]
}

plot(g)
```