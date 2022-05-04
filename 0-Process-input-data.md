0 Process input data

# Arrange the phenotypic data for SAS

# Arrange the phenotypic data for PLINK
```r
library(tidyverse)

setwd("G:/My Drive/Grant_Billings_SharedWorkingFolder/PD_Paper2/calcMeans")

# read in all the files
byIndiv    <- read.csv("geno-yloc_lsmeans.csv", na.strings = ".") %>%
  select(., trait, UNIFORM_ID, YEARLOC, Estimate) 

byIndiv$YEARLOC[byIndiv$YEARLOC == ""] <- "OVERALL"

dat.combined <- byIndiv

dat.combined <- dat.combined[, c("UNIFORM_ID", "YEARLOC", 
                                 "trait", "Estimate")]
write.csv(dat.combined,
          "allMeansLong.csv",
          row.names = FALSE,
          quote = FALSE)

# turn into a matrix
dat.combined %>% 
  mutate(., "YEARLOC_TRAIT" = paste0(YEARLOC, "_", trait)) %>%
  select(., UNIFORM_ID, YEARLOC_TRAIT, Estimate) %>%
  pivot_wider(., names_from = YEARLOC_TRAIT, values_from = Estimate) -> dat.mat

n_ <- dat.mat$UNIFORM_ID

dat.mat <- data.matrix(dat.mat[, -c(1)])
rownames(dat.mat) <- n_

# figure out if need to reorder
indiv_ord <- read.table("../GWAS_repeat/data/imputed.PD.final.fam")[, 2, drop = TRUE]

write.table(dat.mat[indiv_ord,] , 
            "phenoMat.txt",
            row.names = TRUE,
            col.names = TRUE, sep = "\t",
            quote = FALSE)
```

# Generate random subsets for cross validation
```r
setwd("G:/My Drive/Grant_Billings_SharedWorkingFolder/PD_Paper2/GWAS_repeat")

library(tidyverse)

dat <- read.table("./data/imputed.PD.final.fam", sep = "")

for (i in 1:100) {
  sort(sample(dat$V2, size = 80*0.80, replace = FALSE)) -> this
  out_df <- data.frame("FID" = rep("PD", length(this)),
                       "IID" = this)
  write.table(out_df, 
              file = paste0("./indivs/", i, ".txt"),
              row.names = FALSE,
              col.names = FALSE,
              quote = FALSE,
              sep = "\t")
  
  }
```
