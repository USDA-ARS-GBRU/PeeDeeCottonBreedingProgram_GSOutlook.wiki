# Figure 1
```r
setwd("I:/My Drive/Grant_Billings_SharedWorkingFolder/PD_Paper2/GWAS_repeat")
library(tidyverse)

dat <- read.table("./data/imputed.PD.final.traw", sep = "\t", header = TRUE,
                  check.names = FALSE)[, -c(1:6)] %>%
  data.matrix %>%
  # .[!duplicated(.),] %>%
  scale %>%
  t %>%
  {tcrossprod(.)/ncol(.)}

pheatmap::pheatmap(dat,
                   treeheight_row = 0, treeheight_col = 0, 
                   color = colorRampPalette(c("white", "beige", "orange",
                                              "red", "darkred"))(100),
                   clustering_method = "average",
                   fontsize = 20,
                   # labels_row = rep("", 80),
                   # labels_col = rep("", 80),
                   legend_breaks = c(0, 0.25, 0.5, .75, 1),
                   legend_labels = c("0.00", "0.25", "0.50", "0.75", "1.00"),
                   drop_levels = TRUE)
```