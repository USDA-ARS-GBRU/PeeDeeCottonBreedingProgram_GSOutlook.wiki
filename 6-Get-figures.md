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
# Figure 2
```r
library(tidyverse)

setwd("I:/My Drive/Grant_Billings_SharedWorkingFolder/PD_Paper2/calcMeans_GWAS")

# add on the classification of trait
read.table("../helpers/trait_dict.txt", header = TRUE, sep = "\t",
           comment.char = "$") -> trait_dict
names(trait_dict)[1] <- "TRAIT"

# grab all the phenotypes we need to look at
all_pheno <- read.table("../calcMeans/phenoMat.txt", 
                        sep = "\t", header = TRUE,
                        na.strings = "NA", check.names = FALSE)

# initialize an empty list to collect data into
new_list <- list()

# for each phenotype (YEARLOC_TRAIT)
for (pheno in colnames(all_pheno)) {
  # print progress
  print(pheno)
  for (CV in 1:100) { 
    fname <- paste0("G:/tmp/gwas/", CV, "/plink_", CV,".", pheno, ".assoc.linear.adjusted.filt")
    
    # skip if there are no SNPs in the file
    if (length(readLines(fname))<1) {
      new_list[[paste0(CV, "_", pheno)]] <- character(length = 0)
    } else {
      # otherwise add to out list
      new_list[[paste0(CV, "_", pheno)]] <- read.table(fname, 
                                                       header = FALSE) %>% 
        unlist %>% unname
    }
    }
}

# convert each item to a character vector
lapply(new_list, as.character) -> new_list_chr

# make sure they're all named correctly
paste0(rep(1:100, times = ncol(all_pheno)),
       "_", rep(colnames(all_pheno), each = 100)) -> names(new_list)

# unnest into a flat table
assoc_long <- enframe(new_list_chr) %>% unnest(., cols = c(value))

# name the columns
names(assoc_long) <- c("CV_LOC_TRAIT", "SNP")

# separate into multiple columns... this may take a few minutes so be patient
separate(assoc_long, 
         CV_LOC_TRAIT,
         remove = FALSE,
         into = c("CV", "YEARLOC", "TRAIT"),
         extra = "merge") -> assoc_long

# save the GWAS results; this is just a table that has the SNP name and the 
# CV round, YLOC/OVERALL, and TRAIT that the SNP was significant in
write.table(assoc_long,
            "assocres.long.txt",
            sep = "\t",
            row.names = FALSE,
            col.names = TRUE,
            quote = FALSE)

# read the table back in to fix formatting
read.table("assocres.long.txt", header = TRUE) -> assoc_long

# separate so we can group by trait if needed
assoc_long <- mutate(assoc_long, 
                         YEARLOC_TRAIT = paste0(YEARLOC, "_", TRAIT),
                     .before = SNP)

# grab the RMIP 5 and 25 SNPs
assoc_long %>% 
  group_by(YEARLOC_TRAIT, YEARLOC, TRAIT, SNP) %>%
  summarize(., RMIP = n()) %>% as.data.frame %>%
  filter(., RMIP >= 5) -> summarized_

assoc_long %>% 
  group_by(YEARLOC_TRAIT, YEARLOC, TRAIT, SNP) %>%
  summarize(., RMIP = n()) %>% as.data.frame %>%
  filter(., RMIP >= 25) -> summarized_25

# count the # of 14 env the SNP wa signfiicant at least 5 times
summarized_ %>%
  filter(., YEARLOC != "OVERALL") %>%
  group_by(., TRAIT, SNP) %>%
  summarize(., n_env = n())  %>% 
  as.data.frame -> summarized_countenv

write.table(summarized_countenv, 
            "countenv_RMIP5.txt",
            row.names = FALSE,
            col.names = TRUE,
            quote = FALSE, 
            sep = "\t")

summarized_25 %>% 
  filter(., YEARLOC != "OVERALL") %>%
  group_by(., TRAIT, SNP) %>%
  summarize(., n_env = n()) %>% 
  as.data.frame -> summarized_25_countenv

write.table(summarized_25_countenv, 
            "countenv_RMIP25.txt",
            row.names = FALSE,
            col.names = TRUE,
            quote = FALSE, 
            sep = "\t")

# read in the LABELS file
labs <- read.table("../helpers/trait_dict.txt", sep = "\t", header = TRUE, comment.char= "$")
labs_loc <- read.table("../helpers/loc_dict.txt", sep = "\t", header = TRUE)

# make the RMIP 5 and 25 # of loci table
summarized_ %>%
  select(., - RMIP) %>%
  group_by(., YEARLOC, TRAIT) %>%
  summarize(., count = n()) %>%
  as.data.frame %>%
  pivot_wider(., names_from=TRAIT, values_from = count) %>%
  as.data.frame %>% t %>%
  trimws -> RMIP_5_tab


write.table(RMIP_5_tab, "RMIP_5_table.txt", sep = "\t", 
            row.names =  TRUE, col.names = FALSE, na = "-", quote = FALSE) 

summarized_25  %>%
  select(., - RMIP) %>%
  group_by(., YEARLOC, TRAIT) %>%
  summarize(., count = n()) %>%
  as.data.frame %>%
  pivot_wider(., names_from=TRAIT, values_from = count) %>%
  as.data.frame %>% t %>%
  trimws -> RMIP_25_tab

write.table(RMIP_25_tab, "RMIP_25_table.txt", sep = "\t", 
            row.names =  TRUE, col.names = FALSE, na = "-", quote = FALSE) 

# make the histogram plot
# only include individual year_locs)
summarized_ %>%
  group_by(., TRAIT, SNP) %>%
  summarize(., n_env = n())  %>% 
  as.data.frame -> summarized_countenv_ylocs

summarized_countenv_ylocs$n_env <- factor(summarized_countenv_ylocs$n_env ,
                                             levels = 1:14)

# relabel traits 
summarized_countenv_ylocs$TRAIT <- trait_dict[match(summarized_countenv_ylocs$TRAIT,
                                                    trait_dict$TRAIT),
                                              "new_name"]

summarized_countenv_ylocs$TRAIT <- factor(summarized_countenv_ylocs$TRAIT,
                                          ordered = TRUE,
                                          levels = trait_dict$new_name)

summarized_countenv_ylocs %<>%
  group_by(., TRAIT, n_env) %>%
  summarize(., total = n()) %>% left_join(summarized_countenv_ylocs, .)

summarized_countenv_ylocs %>% left_join(trait_dict,
                                        by = c("TRAIT" = "new_name")) -> summarized_countenv_ylocs 
summarized_countenv_ylocs$short_name <- factor(summarized_countenv_ylocs$short_name,
                                             ordered = TRUE,
                                             levels = unique(trait_dict$short_name))

p <- ggplot(summarized_countenv_ylocs, aes(x = n_env)) +
  geom_histogram(stat = "count") +
  scale_y_continuous(trans=scales::pseudo_log_trans(base = 10),
                     limits = c(0, 6000),
                     breaks = c(1, 10, 100, 500, 1500)) +
  facet_wrap(~short_name, nrow = 4,
             labeller = label_wrap_gen(20)) +
  theme_bw() +
  scale_x_discrete(drop = FALSE, expand = c(0.1, 0)) +
  theme(text = element_text(size = 20),
        axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1,
                                   size = 12),
        axis.text.y = element_text(size = 12)) +
  xlab("Number of Environments a SNP is Significant") +
  ylab("Number of GWAS SNPs in Bin") +
  geom_text(data = distinct(summarized_countenv_ylocs, 
                                   short_name, n_env, total),
                   aes(x = n_env, group = short_name, label = total, 
                       y = (total + .5*total)*2),
            size = 4)

# add colors to traits
g <- ggplot_gtable(ggplot_build(p))
strips <- which(grepl('strip-', g$layout$name))

ct = 0
# repair the colors so theyre taken correctly
# get the vector
color.vec <- c(trait_dict$color[22:28],
               trait_dict$color[15:21],
               trait_dict$color[8:14],
               trait_dict$color[1:7])

for (i in seq_along(strips)) {
  k <- which(grepl('rect', g$grobs[[strips[i]]]$grobs[[1]]$childrenOrder))
  l <- which(grepl('titleGrob', g$grobs[[strips[i]]]$grobs[[1]]$childrenOrder))
  if (length(k) == 0) {next}
  ct = ct+1
  print(paste(ct, i))
  g$grobs[[strips[i]]]$grobs[[1]]$children[[k]]$gp$fill <- color.vec[i]
}

plot(g)

# only show the 20 critical traits to include in the main text
exclude <- read.table("../helpers/exclude.txt")$V1

summarized_countenv_ylocs.excl <- subset(summarized_countenv_ylocs,
                                         subset = ! TRAIT %in% exclude)

p <- ggplot(summarized_countenv_ylocs.excl, aes(x = n_env)) +
  geom_histogram(stat = "count") +
  scale_y_continuous(trans=scales::pseudo_log_trans(base = 10),
                     limits = c(0, 6000),
                     breaks = c(1, 10, 100, 500, 1500)) +
  facet_wrap(~short_name, nrow = 3,
             labeller = label_wrap_gen(20)) +
  theme_bw() +
  scale_x_discrete(drop = FALSE, expand = c(0.1, 0)) +
  theme(text = element_text(size = 20),
        axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1,
                                   size = 12),
        axis.text.y = element_text(size = 12)) +
  xlab("Number of Environments a SNP is Significant") +
  ylab("Number of GWAS SNPs in Bin") +
  geom_text(data = distinct(summarized_countenv_ylocs.excl, 
                            short_name, n_env, total),
            aes(x = n_env, group = short_name, label = total, 
                y = (total + .5*total)*1.5),
            size = 4)

# add colors to traits
g <- ggplot_gtable(ggplot_build(p))
strips <- which(grepl('strip-', g$layout$name))


# repair the colors so theyre taken correctly
# get the vector
color.vec <- subset(trait_dict, subset = ! new_name %in% exclude,
                    select = color, drop = TRUE)
color.vec <- rev(color.vec)

color.vec <- c(color.vec[6:1], "white",
               color.vec[13:7],
               color.vec[20:14])

ct = 0
for (i in seq_along(strips)) {
  k <- which(grepl('rect', g$grobs[[strips[i]]]$grobs[[1]]$childrenOrder))
  l <- which(grepl('titleGrob', g$grobs[[strips[i]]]$grobs[[1]]$childrenOrder))
  if (length(k) == 0) {next}
  ct = ct+1
  print(paste(ct, i))
  g$grobs[[strips[i]]]$grobs[[1]]$children[[k]]$gp$fill <- color.vec[i]
}

plot(g)
```