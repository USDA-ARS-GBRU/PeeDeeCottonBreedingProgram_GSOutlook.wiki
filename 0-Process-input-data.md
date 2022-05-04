0 Process input data

# Arrange the phenotypic data for SAS

# Arrange the genotypic data for PLINK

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
