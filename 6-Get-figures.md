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
# Figure 3 & 4 (and some other visualizations to check BGLR output)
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

load("corrs.RData")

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
             color = "darkgreen") +
  ggtitle("Prediction Ability, Rescaled by Square Root of Heritability")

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

# now plot without rescaling
p <- ggplot(subset(diag_long.rescaled, subset = !is.na(H_family)), 
            aes(x = YEARLOC, y = r, fill = YEARLOC)) +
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
             color = "darkgreen") +
  ggtitle("Prediction Ability")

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

# make a bar chart that just uses the "overall" data, both byheret and not
diag_long.rescaled.overall <- subset(diag_long.rescaled,
                                     subset = YEARLOC == "OVERALL")

diag_long.rescaled.overall %<>%
  group_by(., TRAIT) %>%
  summarize(., r_mean = mean(r), r_error = sqrt(var(r))/sqrt(n()),
            r_rescaled_mean = mean(r_rescaled),
            r_rescaled_error = sqrt(var(r_rescaled))/sqrt(n()))

ggplot(diag_long.rescaled.overall,
       aes(x = TRAIT,
           y = r_mean)) +
  geom_bar(stat = "identity",
           width = 0.7) +
  theme_bw() +
  theme(text = element_text(size = 18),
        axis.text.x = element_text(angle = 90, hjust = 1,
                                   vjust = 0),
        axis.ticks.x = element_blank(),
        axis.title.x = element_blank()) +
  geom_errorbar(aes(x = TRAIT,
                    ymin = r_mean - r_error,
                    ymax = r_mean + r_error),
                width = 0.5) +
  ggtitle("Mean Prediction Ability for Overall Means, not rescaled") +
  ylim(0, 1)

ggplot(diag_long.rescaled.overall,
       aes(x = TRAIT,
           y = r_rescaled_mean)) +
  geom_bar(stat = "identity",
           width = 0.7) +
  theme_bw() +
  theme(text = element_text(size = 18),
        axis.text.x = element_text(angle = 90, hjust = 1,
                                   vjust = 0),
        axis.ticks.x = element_blank(),
        axis.title.x = element_blank()) +
  geom_errorbar(aes(x = TRAIT,
                    ymin = r_rescaled_mean - r_rescaled_error,
                    ymax = r_rescaled_mean + r_rescaled_error),
                width = 0.5) +
  ggtitle("Mean Prediction Ability for Overall Means, Rescaled by Square Root of Heritability")+
  ylim(0, 1)

### now replot, but exclude the eight traits that will only be in the supplm.
exclude <- read.table("../helpers/exclude.txt")$V1
diag_long.rescaled.excl <- subset(diag_long.rescaled,
      subset = ! TRAIT %in% trait_dict[match(exclude, trait_dict$new_name),
                                       "short_name"])


p <- ggplot(diag_long.rescaled.excl, 
            aes(x = YEARLOC, y = r_rescaled, fill = YEARLOC)) +
  geom_boxplot() +
  facet_wrap(~TRAIT, labeller = label_wrap_gen(20),
             nrow = 3) +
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
             color = "darkgreen") +
  ggtitle("Prediction Ability, Rescaled by Square Root of Heritability")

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

# now plot without rescaling
p <- ggplot(subset(diag_long.rescaled.excl, subset = !is.na(H_family)), 
            aes(x = YEARLOC, y = r, fill = YEARLOC)) +
  geom_boxplot() +
  facet_wrap(~TRAIT, labeller = label_wrap_gen(20),
             nrow = 3) +
  scale_fill_manual(values = c("black",
                               "lightblue", "cadetblue", "cadetblue4",
                               "lightgreen", "green", "darkgreen",
                               "lightpink", "lightpink3",
                               "orange", "darkorange",
                               "orchid", "purple",
                               "peru", "saddlebrown")) +
  theme_bw() +
  theme(text = element_text(size = 18),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.title.x = element_blank()) +
  geom_hline(yintercept = 0, linetype = "solid", 
             color = "red") +
  geom_hline(yintercept = 0.5, linetype = "dashed",
             color = "black") +
  geom_hline(yintercept = 0.7, linetype = "twodash",
             color = "darkgreen") +
  ggtitle("Prediction Ability for Environment and Overall Means") +
  xlab("Environment") +
  scale_y_continuous(labels = signs::signs_format(), name = "Prediction Ability")

g <- ggplot_gtable(ggplot_build(p))
strips <- which(grepl('strip-', g$layout$name))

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

# make a bar chart that just uses the "overall" data, both byheret and not
diag_long.rescaled.overall.excl <- subset(diag_long.rescaled.overall,
          subset = ! TRAIT %in% trait_dict[match(exclude, trait_dict$new_name),
                                           "short_name"])

# for plotting all
# diag_long.rescaled.overall.excl <- diag_long.rescaled.overall

# manually make this data longer
diag.1 <- cbind(data.frame(method = rep("unscaled", 
                                        nrow(diag_long.rescaled.overall.excl))),
                diag_long.rescaled.overall.excl[, 1:3])
diag.2 <- cbind(data.frame(method = rep("rescaled", 
                                        nrow(diag_long.rescaled.overall.excl))),
                diag_long.rescaled.overall.excl[, c(1,4:5)])
names(diag.1) <- c("method",
                   "TRAIT",
                   "r",
                   "r_error")
names(diag.2) <- c("method",
                   "TRAIT",
                   "r",
                   "r_error")
diag_long.rescaled.overall.excl <- rbind(diag.1, diag.2)

rm(diag.1)
rm(diag.2)

diag_long.rescaled.overall.excl$method <- factor(diag_long.rescaled.overall.excl$method ,
                                                 ordered = TRUE,
                                                 levels = c("rescaled", 
                                                            "unscaled"))

diag_long.rescaled.overall.excl$TRAIT <- factor(diag_long.rescaled.overall.excl$TRAIT,
                                                ordered = TRUE,
                                                levels = rev(levels(diag_long.rescaled.overall.excl$TRAIT)))

# group by trait type 
diag_long.rescaled.overall.excl$TYPE <- rep(c(rep("AFIS", 6),
                                          rep("HVI", 6),
                                          rep("Seed\nContent", 2),
                                          rep("Yield", 6)),2)

# FOR PLOTTING ALL
# diag_long.rescaled.overall.excl$TYPE <- rep(c(rep("AFIS", 9),
#                                               rep("HVI", 8),
#                                               "Height",
#                                               rep("Seed\nContent", 2),
#                                               rep("Yield", 8)),2)


# ggplot(diag_long.rescaled.overall.excl,
#        aes(x = TRAIT,
#            y = r,
#            fill = method, group = method)) +
#   geom_bar(stat = "identity",
#            width = 0.7,
#            position = position_dodge(.7)) +
#   # scale_fill_manual(values = c("#F98125", "#2C599D")) +
#   theme_bw() +
#   theme(text = element_text(size = 22),
#         axis.text.x = element_text(angle = 0, hjust = 0.5,
#                                    vjust = 0)) +
#   geom_errorbar(aes(x = TRAIT,
#                     ymin = r - r_error,
#                     ymax = r + r_error,
#                     group = method),
#                 width = 0.5,
#                 inherit.aes = TRUE,
#                 position = position_dodge(.7)) +
#   ggtitle("Prediction Ability for Overall Means") +
#   ylim(0, 1) + coord_flip() +
#   ylab("Prediction Ability") +
#   facet_wrap(~TYPE, scales = "free_y",nrow = 4,
#              strip.position = "right")

pivot_wider(diag_long.rescaled.overall.excl,
            names_from = method,
            values_from = c(r, r_error)) -> a

# attach the heritabilities
herit.overall %>% left_join(., trait_dict,
                            by = c("trait" = "old_name")) %>%
  select(., short_name, H_family) %>%
  mutate(., max_ = sqrt(H_family)) %>%
  right_join(., a, by = c("short_name" = "TRAIT")) -> a_temp

a$max_ <- a_temp[match(a$TRAIT, a_temp$short_name), "max_"]

p <- ggplot(a,
       aes(y = TRAIT,
           x = r_unscaled)) +
  geom_bar(stat = "identity",
           width = 0.7,
           position = position_dodge(.7)) +
  # scale_fill_manual(values = c("#F98125", "#2C599D")) +
  theme_bw() +
  theme(text = element_text(size = 22),
        strip.text.y = element_text(angle = 0)) +
  geom_errorbar(aes(y = TRAIT,
                    xmin = r_unscaled - r_error_unscaled,
                    xmax = r_unscaled + r_error_unscaled),
                width = 0.5,
                inherit.aes = TRUE,
                position = position_dodge(.7)) +
  ggtitle("Prediction Ability for Overall Means") +
  geom_point(aes(y = TRAIT,
                 x = max_),
             pch = 18,
             size = 5,
             col = "red") +
  xlim(0, 1) +
  xlab("Prediction Ability") +
  ylab("Trait") +
  facet_grid(TYPE ~ ., scales = "free_y", space = "free_y")

g <- ggplot_gtable(ggplot_build(p))
strips <- which(grepl('strip-', g$layout$name))

ct = 0

color.vec.new <- unique(trait_dict$color)[c(1:2, 4:5)]

# FOR PLOTTING ALL
# color.vec.new <- unique(trait_dict$color)[c(1,3,2,4,5)]

for (i in seq_along(strips)) {
  k <- which(grepl('rect', g$grobs[[strips[i]]]$grobs[[1]]$childrenOrder))
  l <- which(grepl('titleGrob', g$grobs[[strips[i]]]$grobs[[1]]$childrenOrder))
  if (length(k) == 0) {next}
  ct = ct+1
  print(paste(ct, i, k, l))
  g$grobs[[strips[i]]]$grobs[[1]]$children[[k]]$gp$fill <- color.vec.new[i]
}

plot(g)

# now color the boxes!

# make a table that has the heritabilities
herit.overall %>%
  left_join(., trait_dict, by = c("trait" = "old_name")) %>%
  filter(., ! new_name %in% exclude) %>%
  {.[, c("short_name", "H_family", "H_family_SE")]} %>%
  mutate(., H_family = round(H_family, 2),
         H_family_SE = round(H_family_SE, 2)) -> herit.overall.tab

rownames(herit.overall.tab) <- herit.overall.tab$short_name

# match consistent ordering
herit.overall.tab[trait_dict$short_name[trait_dict$short_name %in% herit.overall.tab$short_name],] -> herit.overall.tab

write.table(herit.overall.tab,
            "../calcMeans/herit_table.txt",
            sep = "\t",
            row.names = FALSE,
            col.names = TRUE,
            quote = FALSE)


# filter trait dict to just be our 20 traits; skip for ALL
trait_dict <- subset(trait_dict, subset = ! new_name %in% exclude)


# calculate variance for the cross validation accuracies
# use diag_long
subset(diag_long, subset = YEARLOC == "OVERALL" & TRAIT %in% trait_dict$old_name) %>%
  group_by(., TRAIT) %>%
  summarize(., mean = mean(r), std_dev = sqrt(var(r))) %>%
  mutate(., mean = round(mean, 3), std_dev = round(std_dev, 3)) %>%
  as.data.frame -> diag_long.overall

# reorder to match trait_dict
rownames(diag_long.overall) <- trait_dict[match(diag_long.overall$TRAIT,
                                                trait_dict$old_name),
                                          "new_name"]
diag_long.overall[trait_dict$new_name, ] -> diag_long.overall
diag_long.overall$TRAIT <- trait_dict$short_name

write.table(diag_long.overall, "overall_mean-and-stdev.txt",
              sep = "\t", row.names = FALSE,
              col.names = TRUE, quote = FALSE)

subset(diag_long, subset = YEARLOC != "OVERALL" & TRAIT %in% trait_dict$old_name) %>%
  group_by(., TRAIT) %>%
  summarize(., mean = mean(r), std_dev = sqrt(var(r))) %>%
  mutate(., mean = round(mean, 3), std_dev = round(std_dev, 3)) %>%
  as.data.frame -> diag_long.yearloc

rownames(diag_long.yearloc) <- trait_dict[match(diag_long.yearloc$TRAIT,
                                                trait_dict$old_name),
                                          "new_name"]
diag_long.yearloc[trait_dict$new_name, ] -> diag_long.yearloc
diag_long.yearloc$TRAIT <- trait_dict$short_name

write.table(diag_long.overall, "yearloc_mean-and-stdev.txt",
            sep = "\t", row.names = FALSE,
            col.names = TRUE, quote = FALSE)

# cbind these together to make a single table
colnames(diag_long.overall)[2:3] <- c("Overall_mean",
                                      "Overall_stdev")
colnames(diag_long.yearloc)[2:3] <- c("Yearloc_mean",
                                      "Yearloc_stdev")

diag_long.both <- left_join(diag_long.overall, diag_long.yearloc)
write.table(diag_long.both, "both_mean-and-stdev.txt",
            sep = "\t", row.names = FALSE,
            col.names = TRUE, quote = FALSE)
# now do the same for yearloc
# subset(diag_long, subset = YEARLOC != "OVERALL" & TRAIT %in% trait_dict$old_name) %>%
#   group_by(., TRAIT, YEARLOC) %>%
#   summarize(., mean = mean(r), std_dev = sqrt(var(r))) %>%
#   mutate(., mean = round(mean, 3), std_dev = round(std_dev, 3)) %>%
#   as.data.frame %>% pivot_wider(., names_from = YEARLOC,
#                                 values_from = c(mean, std_dev),
#                                 names_glue = "{YEARLOC}_{.value}",
#                                 names_sort = TRUE)-> diag_long.yearloc
# 
# rownames(diag_long.yearloc) <- trait_dict[match(diag_long.yearloc$TRAIT,
#                                                 trait_dict$old_name),
#                                           "new_name"]
# diag_long.yearloc[trait_dict$new_name, ] -> diag_long.overall
# diag_long.yearloc$TRAIT <- trait_dict$short_name
```
# Figure 5
```r
library(tidyverse)
library(data.table)

# get the fnames

traits <- list.files("G:/tmp/gsgwas/data_fdr20/1")
traits <- separate(data.frame(traits = traits), traits, sep = "\\.",
         into = c("plink", "trait"))[, 2, drop = TRUE] 

# # build a df 
# collector <- data.frame()
# 
# lvl <- "05"
# lvl.end <- "3"
# 
# # repeat for 20 "", 05 3, and 01 4
# 
# for (CV in 1:100) {
#   for (trait in traits) {
#     if (file.size(paste0("G:/tmp/gsgwas/data_fdr", lvl, "/", CV, "/plink_",
#                          CV, ".", trait, ".assoc.linear.adjusted.filt",
#                          lvl.end)) == 0) {next}
#     dat <- fread(file = paste0("G:/tmp/gsgwas/data_fdr", lvl, "/", CV, "/plink_",
#                                CV, ".", trait, ".assoc.linear.adjusted.filt",
#                                lvl.end),
#                  header = FALSE)$V1
#     if (length(dat) == 0) {next}
#     # build the entry
#     this.df <- data.frame(CV = rep(CV, length(dat)),
#                           trait = rep(trait, length(dat)),
#                           SNP = dat,
#                           level = rep(paste0(lvl, "% FDR"),
#                                       length(dat)))
#     collector <- rbind(collector, this.df)
#   }
# }
# 
# write.table(collector, "G:/tmp/gsgwas/FDR05.txt",
#             sep = "\t",
#             col.names = TRUE,
#             row.names = FALSE,
#             quote = FALSE)
setwd("G:/tmp/gsgwas/")

FDR.01 <- read.table("FDR01.txt", sep = "\t", header = TRUE)
FDR.05 <- read.table("FDR05.txt", sep = "\t", header = TRUE)
FDR.20 <- read.table("FDR20.txt", sep = "\t", header = TRUE)

rbind(FDR.01, FDR.05, FDR.20) %>%
  group_by(., trait, SNP, level) %>%
  summarize(., n_signif = n()) %>%
  filter(., n_signif >= 5) %>%
  as.data.frame -> a

rbind(FDR.01, FDR.05, FDR.20) %>%
  group_by(., trait, SNP, level) %>%
  summarize(., n_signif = n()) %>%
  filter(., n_signif >= 25) %>%
  as.data.frame -> b
# read in the benefits file
setwd("I:/My Drive/Grant_Billings_SharedWorkingFolder/PD_Paper2/calcMeans_GS-GWAS-byFDR/")

benefits <- read.table("../calcMeans_GS-GWAS4/benefits.txt", sep = "\t", header = TRUE)

joined.a <- left_join(a, benefits,
                    by = c("trait" = "YLOC_TRAIT",
                           "SNP" = "SNP")) %>%
  filter(., !is.na(benefit)) %>%
  add_column(., RMIP = "RMIP_5%")

joined.b <- left_join(b, benefits,
                    by = c("trait" = "YLOC_TRAIT",
                           "SNP" = "SNP")) %>%
  filter(., !is.na(benefit)) %>%
  add_column(., RMIP = "RMIP_25%")

joined <- rbind(joined.a, joined.b)

joined$RMIP <- factor(joined$RMIP,
                      ordered = TRUE,
                      levels = c("RMIP_25%",
                                 "RMIP_5%"))

ggplot(joined,
       aes(x = benefit)) +
  geom_histogram(bins = 100) +
  facet_wrap(level~RMIP, scales = "free_y", nrow = 3) +
  theme_bw() +
  scale_x_continuous(labels = signs::signs_format(), limits = c(-0.5, 0.5)) +
  theme(text = element_text(size = 18)) +
  ylab("Number of tests (SNP - Trait - Environment)\nwith benefit in this range") +
  xlab("Increase (or decrease) in prediction ability from including the SNP in the model") +
  geom_vline(xintercept=0, col = "red")
```
# Figure S2
```r
setwd("I:/My Drive/Grant_Billings_SharedWorkingFolder/PD_Paper2/calcMeans_GWAS")

library(tidyverse)
library(ggrepel)

# read in the exclude list
read.table("../helpers/exclude.txt")$V1 -> excl

read.table("../helpers/trait_dict.txt", comment.char = "$", header = TRUE,
           sep = "\t") %>%
  filter(., ! new_name %in% excl) -> trait_dict

read.table("countenv_RMIP5.txt", header = TRUE, sep = "\t") %>% 
  filter(., TRAIT %in% trait_dict$old_name) -> dat
dat %>%
  group_by(., TRAIT, n_env) %>%
  summarize(., n = n()) %>% filter(., n_env >= 3) %>%
  as.data.frame(.) %>%
  group_by(., TRAIT) %>%
  summarize(., sum = sum(n)) -> sums

# add in traits with zero findings
dat$TRAIT %>% unique -> trts
trts <- trts[!trts %in% sums$TRAIT]
trts <- data.frame("TRAIT" = trts,
                   "sum" = rep(0, length(trts)))
sums <- rbind(sums, trts)

# correlate to H2
heret <- read.table("../calcMeans/heret_overall.txt", header = TRUE) %>%
  filter(., trait %in% trait_dict$old_name)
names(heret)[1] <- "TRAIT"

med <- median(heret$H_family) - 0.01
sums <- left_join(sums, heret)
ggplot(sums,
       aes(x = sum,
           y = H_family)) +
  geom_point() +
  theme_bw() +
  scale_y_continuous(limits = c(0,1),
                     breaks = seq(0, 1, by = 0.2)) +
  geom_hline(yintercept = med, 
             color = "darkorange",
             lty = "dashed") + 
  geom_vline(xintercept = 1,
             color = "blue", 
             lty = "solid") +
  theme(text = element_text(size = 24)) +
  xlab("Number of Significant SNPs in >=3 Environments") +
  ylab("Trait Heritability") +
  geom_label_repel(aes(label = paste0(TRAIT, "(", sum, ")")))

# categorize as heret group and > 0 SNPs discovered
sums$heret_group <- "low"
sums$heret_group[sums$H_family >= med] <- "high"
sums$snps_group  <- "none"
sums$snps_group[sums$sum > 0]  <- "some"

with(sums, fisher.test(x = heret_group,
                       y = snps_group, alternative = "less",
                       simulate.p.value = TRUE)) ->fisher.out

fisher.out

# test for differences in mean # of times a SNP was discovered
read.table("countenv_RMIP5.txt", header = TRUE, sep = "\t") %>% 
  filter(., TRAIT %in% trait_dict$old_name) -> dat

# copy order from heritability
heret <- heret[order(heret$H_family) ,]

dat$TRAIT <- factor(dat$TRAIT,
                    ordered= TRUE,
                    levels = heret$TRAIT)

ggplot(dat, 
       aes(x = TRAIT,
           y = n_env)) +
  theme_bw() +
  scale_y_continuous(breaks = 1:14, limits = c(1,14)) +
  geom_violin(trim = TRUE, scale = "count", bw = 1) +
  geom_boxplot(width = 0.07)
```
# Figure S5
```
setwd("I:/My Drive/Grant_Billings_SharedWorkingFolder/PD_Paper2/GWAS_repeat")

library(tidyverse)

all_pheno <- read.table("../calcMeans/phenoMat.txt", 
                        sep = "\t", header = TRUE,
                        na.strings = c("-9", NA),
                        check.names = FALSE)
# rownames(all_pheno) <- all_pheno[, c(1), drop = TRUE]

# all_pheno <- data.matrix(all_pheno[, -c(1)])
all_pheno <- data.matrix(all_pheno) %>% scale
# all_pheno <- data.matrix(all_pheno)
# all_pheno <- data.matrix(all_pheno) %>% scale(., scale = FALSE)

#BVs
BVs <- all_pheno[, grepl("ALLYEAR_ALLLOC", colnames(all_pheno))] %>%
  as.data.frame %>%
  rownames_to_column(., "Line") %>%
  pivot_longer(., 2:ncol(.), names_to = "YEAR_LOC_TRAIT",
               values_to = "BV") %>%
  separate(., YEAR_LOC_TRAIT, 
           into = c("Overall_Year", "Overall_Loc", "TRAIT"), 
           extra = "merge")

# figure out the ones that are year means
which.trialmeans <- subset(colnames(all_pheno),
                           subset = ! grepl("ALLYEAR", colnames(all_pheno)) &
                             ! grepl("ALLLOC", colnames(all_pheno)))

TMs <-  all_pheno[, which.trialmeans] %>%
  as.data.frame %>%
  rownames_to_column(., "Line") %>%
  pivot_longer(., 2:ncol(.), names_to = "YEAR_LOC_TRAIT",
               values_to = "trial_means") %>%
  separate(., YEAR_LOC_TRAIT, 
           into = c("YEAR", "LOC", "TRAIT"), 
           extra = "merge")

# attach them together
TMs.BVs <- left_join(TMs, BVs, by = c("Line" = "Line", "TRAIT" = "TRAIT"))

# repair trait names
read.table("trait_dict.txt", header = TRUE, sep = "\t", comment.char = "$") -> trait_dict
names(trait_dict)[1] <- "TRAIT"

TMs.BVs$TRAIT <- factor(trait_dict[match(TMs.BVs$TRAIT,
                                               trait_dict$TRAIT),
                                         "short_name"],
                              ordered = TRUE, 
                              levels = trait_dict$short_name)

# get correlations
TMs.BVs %>% group_by(., TRAIT) %>%
  # summarize(., label = summary(lm(trial_means ~ 
  #                                   BV))$r.squared,
  #           pval = summary(lm(trial_means ~ 
  #                               BV))$coef[2,4],
  #           trial_means = max(trial_means, na.rm = TRUE) - 0.5,
  #           BV = min(BV, na.rm = TRUE)) %>%
  # mutate(., label = paste0("R²=", format(round(label,2), nsmall=2))) %>%
  summarize(., label = cor(trial_means, BV, use = "complete.obs"),
            trial_means = max(trial_means, na.rm = TRUE) - 0.5,
            BV = min(BV, na.rm = TRUE)) %>%
  mutate(., label = paste0("r=", format(round(label,2), nsmall=2))) %>%
  as.data.frame -> R.vals


p <- ggplot(TMs.BVs, aes(x = BV, y = trial_means, color = LOC, pch = YEAR)) +
  geom_point(size = 1) +
  facet_wrap(~TRAIT, nrow = 4, scale = "free",
             labeller = label_wrap_gen(16)) +
  theme_bw() +
  theme(text = element_text(size = 14))  +
  geom_smooth(aes(x = BV, y = trial_means),
              color = "black",
              inherit.aes = FALSE, se = FALSE, na.rm = TRUE,
              method = "lm") +
  geom_text(data = R.vals, aes(color = NULL, pch = NULL, label  = label),
            hjust = 0,
            size = 4,
            inherit.aes = TRUE, 
            show.legend = FALSE) +
  xlab("Breeding Value (Least Squares Mean Modelled from All Data)") +
  ylab("Trial Mean")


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

# grab het perc
het.perc <- read.table("../het_perc.txt", sep = "\t", header = TRUE)

# are they all there?
unique(TMs.BVs$Line)[!unique(TMs.BVs$Line) %in% het.perc$Line]

# calculate group-wise variance for each line-trait
TMs.BVs %>%
  left_join(het.perc) %>%
  group_by(., Line, TRAIT, BV, het) %>%
  summarize(., var = var(trial_means, na.rm = TRUE)) %>%
  data.frame -> TMs.BVs.var

ggplot(TMs.BVs.var, 
       aes(x = het, 
           y = var)) +
  geom_point() +
  facet_wrap(~TRAIT) +
  geom_smooth(aes(x = het, 
                  y = var),
              color = "black",
              inherit.aes = FALSE, se = FALSE, na.rm = TRUE,
              method = "lm")
```