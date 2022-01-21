Here, heritability is calculated using a modified version of Jim Holland's code.

# Calculate harmonic mean of environments and replicates
We need the number of replicates for single environment; and number of environments and total number of replicates; all per genotype. Harmonic means are used to get rid of issues caused by missing data.

```r
setwd("I:/My Drive/Grant_Billings_SharedWorkingFolder/PD_Paper2/calcMeans")

library(tidyverse)

# import data
dat <- read.csv("alldata_formatted_long.csv",
                na.strings = ".")

out_dat <- data.frame("trait" = unique(dat$trait),
                      "e" = numeric(length(unique(dat$trait))),
                      "r" = numeric(length(unique(dat$trait))),
                      "rm" = character(length(unique(dat$trait))))
rownames(out_dat) <- unique(dat$trait)

for (this.trait in unique(dat$trait)) {
  dat.sub <- subset(dat, trait == this.trait)
  
  # go through and figure out how max number of environments
  maxn <- dat.sub %>% filter(., !is.na(var)) %>%
    select(., UNIFORM_ID, YEARLOC) %>%
    distinct() %>%
    group_by(., UNIFORM_ID) %>%
    summarize(., n = n()) %>%
    {.$n} %>% max
  
  # now find if there are any genotypes with this n or less
  # need observations from every environment...
  # figure out if any lines occur in < n environments
  torm <- dat.sub %>% filter(., !is.na(var)) %>%
    select(., UNIFORM_ID, YEARLOC) %>%
    distinct() %>%
    group_by(., UNIFORM_ID) %>%
    summarize(., n = n()) %>%
    filter(., n < maxn) %>%
    {.$UNIFORM_ID}
  
  # also remove any that are ALL na
  allnas <- dat.sub %>% group_by(., UNIFORM_ID) %>%
    filter(., all(is.na(var))) %>%
    {.$UNIFORM_ID}
  
  torm <- unique(c(allnas, torm))
  
  torm <- paste0("('", paste(torm, collapse = "' '"), "')")
  
  # find e for this trait
  # this is e: harmonic mean of environments each line is tested in
  e <- dat.sub %>% filter(., !is.na(var)) %>%
    select(., UNIFORM_ID, YEARLOC) %>%
    distinct() %>% 
    group_by(., UNIFORM_ID) %>% 
    summarize(., n = n()) %>%
    {1/.$n} %>% {1/mean(.)}
  
  # this is r: harmonic mean of obs/line
  r <- dat.sub %>% filter(., !is.na(var)) %>%
    select(., UNIFORM_ID, YEARLOC) %>%
    group_by(., UNIFORM_ID) %>% 
    summarize(., n = n()) %>%
    {1/.$n} %>% {1/mean(.)}
  
  out_dat[this.trait, "rm"] <- torm
  out_dat[this.trait, "e"]  <- round(e, 2)
  out_dat[this.trait, "r"]  <- round(r, 2)
}

# now, the situation is slightly different for the individual traits
# want to calculate harmonic mean of replicates per line
# need to get all combinations of traits and environments
dat %>% filter(., !is.na(var)) %>%
  select(YEARLOC, trait) %>%
  distinct -> combns

# now attatch the two additional columns we need: 
combns$r  <- numeric(length(nrow(combns)))
combns$rm <- character(length(nrow(combns)))

# now iterate over each of these...
for (rown in 1:nrow(combns)) {
  this.trait <- combns[rown, "trait"]
  this.env   <- combns[rown, "YEARLOC"]
  
  dat.sub <- subset(dat, trait == this.trait & YEARLOC == this.env)
  
  # figure out average number of replicates
  # remove those lines with 0 replicates
  # also remove any that are ALL na
  allnas <- dat.sub %>% group_by(., UNIFORM_ID) %>%
    filter(., all(is.na(var))) %>%
    {.$UNIFORM_ID}
  
  torm <- paste0("('", paste(unique(allnas), collapse = "' '"), "')")
  
  r <- dat.sub %>% filter(., !is.na(var)) %>%
    select(., UNIFORM_ID, REP) %>%
    group_by(., UNIFORM_ID) %>% 
    summarize(., n = n()) %>%
    {1/.$n} %>% {1/mean(.)}
  
  combns[rown, "r"] <- round(r, 2)
  combns[rown, "rm"] <- torm
  
}

# write these results to a table
write.table(out_dat,
            "overall.info",
            col.names = FALSE,
            row.names = FALSE,
            sep = "\t", 
            quote = FALSE)

write.table(combns,
            "ylocs.info",
            col.names = FALSE,
            row.names = FALSE,
            sep = "\t", 
            quote = FALSE)
```

# Single Environment
See [Jim's GitHub](https://github.com/ncsumaize/Heritability_SAS/blob/master/OneEnvironLatticeHeritability.sas) for better documentation on this code.

I generated a SAS code file for each of the trait-environments. Here I provide the sample code to generate the individual SAS files. I then executed each of the .sas files with the following command:

```bash
for f in *YEARLOC_*.sas; do echo "$f";  /usr/local/SASHome/SASFoundation/9.4/bin/sas_en "$f"; done
```

SAS input template:
```sas
/* 
INSERTTRAIT_INSERTYLOC 
THISLINE
val_r
*/

proc import datafile = "/home/grant/heret/alldata_formatted_long.csv" out = part1 dbms = CSV REPLACE;
	guessingrows = 2000000;
run;

proc sort data=part1;
	by TRAIT;
run;

data part2; set part1; if THISLINE;

proc print; run;

proc mixed asycov; class REP IBLOC UNIFORM_ID; model var = ; 
random REP IBLOC(REP) UNIFORM_ID;
ods listing exclude AsyCov CovParm; ods output asycov = covmat covparms = estmat;

proc iml;
	start seh(V, C, LG, LP, H, SE);
	Vp = LP`*V;
	Vg = LG`*V;
	H = VG/Vp;
	d = (1/Vp)*(LG - (LP*H));
	VH = d`*C*d;
	SE = sqrt(VH);
	finish seh;

	use estmat; read all into v; use covmat; read all into c;
	* Note that SAS introduces an extra first column into the matrix which must be removed;
	C = C(|1:nrow(C), 2:ncol(C)|);
	*order of variance components in v and c matrices is V(R), V(B), V(G), V(error);
	LG = {0, 0, 1, 0};
	LP = {0, 0, 1, 1};
	call seh(V, C, LG, LP, H, SE);
	print "Heritability on a Plot Basis", H, SE;
quit;run;

ods output H  = plot_H;
ods output SE = plot_SE;
proc iml;
	start seh(V, C, LG, LP, H, SE);
	Vp = LP`*V;
	Vg = LG`*V;
	H = VG/Vp;
	d = (1/Vp)*(LG - (LP*H));
	VH = d`*C*d;
	SE = sqrt(VH);
	finish seh;

	use estmat; read all into v; use covmat; read all into c;
	* Note that SAS introduces an extra first column into the matrix which must be removed;
	C = C(|1:nrow(C), 2:ncol(C)|);
	*order of variance components in v and c matrices is V(R), V(B), V(G), V(error);
	LG = {0, 0, 1, 0};
	LP = {0, 0, 1, 1};
	call seh(V, C, LG, LP, H, SE);
	print "Heritability on a Plot Basis", H, SE;
run; quit;

ods output close;

ods output H  = fam_H;
ods output SE = fam_SE;

proc iml;
	start seh(V, C, LG, LP, H, SE);
	Vp = LP`*V;
	Vg = LG`*V;
	H = VG/Vp;
	d = (1/Vp)*(LG - (LP*H));
	VH = d`*C*d;
	SE = sqrt(VH);
	finish seh;

	use estmat; read all into v; use covmat; read all into c;
	* Note that SAS introduces an extra first column into the matrix which must be removed;
	C = C(|1:nrow(C), 2:ncol(C)|);
	*order of variance components in v and c matrices is V(R), V(B), V(G), V(error);
	LG = {0, 0, 1, 0};
	
	r = val_r;
	LP = 0//0//1//(1/r);
	call seh(V, C, LG, LP, H, SE);
	print "Heritability on a Family Mean Basis", H, SE;
quit; run;

ods output close;
proc export data = plot_H outfile = "/home/grant/heret/yearloc/INSERTTRAIT_INSERTYLOC_plot_H.csv" DBMS=CSV REPLACE;
run;

proc export data = plot_SE outfile = "/home/grant/heret/yearloc/INSERTTRAIT_INSERTYLOC_plot_SE.csv" DBMS=CSV REPLACE;
run;

proc export data = fam_H outfile = "/home/grant/heret/yearloc/INSERTTRAIT_INSERTYLOC_fam_H.csv" DBMS=CSV REPLACE;
run;

proc export data = fam_SE outfile = "/home/grant/heret/yearloc/INSERTTRAIT_INSERTYLOC_fam_SE.csv" DBMS=CSV REPLACE;
run;

quit;
```

Python code to generate SAS input files:
```python
# -*- coding: utf-8 -*-
"""
Created on Thu Jan 13 13:29:02 2022

@author: grant
"""

# read in the template file
with open("herit_YEARLOC-TEMPLATE_linux.sas", "r") as infile:
    inlines = infile.readlines()

# make a dictionary that has all of these values
data_dict = dict()

# now read in the data file
with open("ylocs.info", "r") as infile:
    for line in infile.readlines():
        line = line.rstrip().split("\t")
        yloc = line[0]
        trait = line[1]
        r = line[2]
        leavout = line[3]
        data_dict[yloc + "_" + trait] = tuple([trait, yloc, r, leavout])

# now go through the file and replace the values we want to
for trait_yloc in data_dict.keys():
    print(trait_yloc)
    with open("./YEARLOC/herit_YEARLOC_" + trait_yloc + ".sas", "w") as outfile:
        this_lines = inlines
        # find the values we want to replace
        # need to figure out what THISLINE should be
        if data_dict[trait_yloc][3] == "('')":
            filt_cond = '(trait = "' + data_dict[trait_yloc][0] + '") AND ' \
                + '(YEARLOC = "' + data_dict[trait_yloc][1] + '")'
        else:
            filt_cond = '(trait = "' +  data_dict[trait_yloc][0] + '") AND ' \
                + '(YEARLOC = "' + data_dict[trait_yloc][1]+ '")' \
                + " AND NOT (UNIFORM_ID in " \
                + data_dict[trait_yloc][3] + ")"
        for line in this_lines:
            line = line.replace("INSERTTRAIT_INSERTYLOC", trait_yloc)
            line = line.replace("THISLINE", filt_cond)
            line = line.replace("val_r", data_dict[trait_yloc][2])
            outfile.write(line)
```

# Multi-Environment
See [Jim's GitHub](https://github.com/ncsumaize/Heritability_SAS/blob/master/MultiEnvironLatticeHeritability.sas) for better documentation on this code.

Run all the SAS files:
```bash
for f in *OVERALL_*.sas; do echo "$f";  /usr/local/SASHome/SASFoundation/9.4/bin/sas_en "$f"; done
```

SAS code that has values filled in:
```sas
/*  INSERTTRAIT = the trait name
	THISLINE = everything after if trait = for data filtering
	Something like  "LYLG_KG" AND NOT (UNIFORM_ID in ('PD2165-242' 'PD5358'))
	"val-e" = the number of environments
	"val-r" = the number of total replicates
*/

proc import datafile = "/home/grant/heret/alldata_formatted_long.csv" out = part1 dbms = CSV REPLACE;
	guessingrows = 2000000;
run;

proc sort data=part1;
	by TRAIT;
run;

data part2; set part1; if THISLINE;

proc sort; by YEARLOC;
proc print; run;

proc mixed asycov; class YEARLOC REP IBLOC UNIFORM_ID; model var = ; 
random YEARLOC REP(YEARLOC) IBLOC(REP*YEARLOC) UNIFORM_ID UNIFORM_ID*YEARLOC;
ods listing exclude AsyCov CovParm; ods output asycov = covmat covparms = estmat;

/* run once to set the data... */
proc iml;
	start seh(V, C, LG, LP, H, SE);
	Vp = LP`*V;
	Vg = LG`*V;
	H = VG/Vp;
	d = (1/Vp)*(LG - (LP*H));
	VH = d`*C*d;
	SE = sqrt(VH);
	finish seh;

	use estmat; read all into v; use covmat; read all into c;
	* Note that SAS introduces an extra first column into the matrix which must be removed;
	C = C(|1:nrow(C), 2:ncol(C)|);
	*order of variance components in v and c matrices is V(E), V(R), V(B), V(G), V(GE), V(error);
	LG = {0, 0, 0, 1, 0, 0};
	LP = {0, 0, 0, 1, 1, 1};
	call seh(V, C, LG, LP, H, SE);
	print "Heritability on a Plot Basis", H, SE;
quit; 
run;

ODS trace on;

ods output H  = plot_H;
ods output SE = plot_SE;
proc iml;
	start seh(V, C, LG, LP, H, SE);
	Vp = LP`*V;
	Vg = LG`*V;
	H = VG/Vp;
	d = (1/Vp)*(LG - (LP*H));
	VH = d`*C*d;
	SE = sqrt(VH);
	finish seh;

	use estmat; read all into v; use covmat; read all into c;
	* Note that SAS introduces an extra first column into the matrix which must be removed;
	C = C(|1:nrow(C), 2:ncol(C)|);
	*order of variance components in v and c matrices is V(E), V(R), V(B), V(G), V(GE), V(error);
	LG = {0, 0, 0, 1, 0, 0};
	LP = {0, 0, 0, 1, 1, 1};
	call seh(V, C, LG, LP, H, SE);
	print "Heritability on a Plot Basis", H, SE;
quit; 
run;

ods output close;

ods output H  = fam_H;
ods output SE = fam_SE;

proc iml;
	start seh(V, C, LG, LP, H, SE);
	Vp = LP`*V;
	Vg = LG`*V;
	H = VG/Vp;
	d = (1/Vp)*(LG - (LP*H));
	VH = d`*C*d;
	SE = sqrt(VH);
	finish seh;

	use estmat; read all into v; use covmat; read all into c;
	* Note that SAS introduces an extra first column into the matrix which must be removed;
	C = C(|1:nrow(C), 2:ncol(C)|);
	*order of variance components in v and c matrices is V(E), V(R), V(B), V(G), V(GE), V(error);
	LG = {0, 0, 0, 1, 0, 0};

	*based on the data structure, we computed that the harmonic mean of environments in which
	lines were tested was 12.93, and the harmonic mean of total replications across all environments
	per line was 42.79;
	e = val_e;
	r = val_r;
	LP = 0//0//0//1//(1/e)//(1/r);
	call seh(V, C, LG, LP, H, SE);
	print "Heritability on a Family Mean Basis", H, SE;
quit; 
run;

ods output close;
ODS trace off;


proc export data = plot_H outfile = "/home/grant/heret/overall/INSERTTRAIT_plot_H.csv" DBMS=CSV REPLACE;
run;

proc export data = plot_SE outfile = "/home/grant/heret/overall/INSERTTRAIT_plot_SE.csv" DBMS=CSV REPLACE;
run;

proc export data = fam_H outfile = "/home/grant/heret/overall/INSERTTRAIT_fam_H.csv" DBMS=CSV REPLACE;
run;

proc export data = fam_SE outfile = "/home/grant/heret/overall/INSERTTRAIT_fam_SE.csv" DBMS=CSV REPLACE;
run;

quit;
```

Python code to generate the individual SAS inputs:
```python
# -*- coding: utf-8 -*-
"""
Created on Thu Jan 13 13:29:02 2022

@author: grant
"""

# read in the template file
with open("herit_OVERALL-TEMPLATE_linux.sas", "r") as infile:
    inlines = infile.readlines()

# make a dictionary that has all of these values
data_dict = dict()

# now read in the data file
with open("overall.info", "r") as infile:
    for line in infile.readlines():
        line = line.rstrip().split("\t")
        trait = line[0]
        e = line[1]
        r = line[2]
        leavout = line[3]
        data_dict[trait] = tuple([e, r, leavout])

# now go through the file and replace the values we want to
for trait in data_dict.keys():
    print(trait)
    with open("herit_OVERALL_" + trait + ".sas", "w") as outfile:
        this_lines = inlines
        # find the values we want to replace
        # need to figure out what THISLINE should be
        if data_dict[trait][2] == "('')":
            filt_cond = 'trait = "' + trait + '"'
        else:
            filt_cond = 'trait = "' + trait + '"' + " AND NOT (UNIFORM_ID in " \
                + data_dict[trait][2] + ")"
        for line in this_lines:
            line = line.replace("INSERTTRAIT", trait)
            line = line.replace("THISLINE", filt_cond)
            line = line.replace("val_e", data_dict[trait][0])
            line = line.replace("val_r", data_dict[trait][1])
            outfile.write(line)
```

# Pooling the output files
The output files can be combined in R:

```r
setwd("//wsl.localhost/Ubuntu2/home/grant/heret/")
library(tidyverse)

# read in the name of phenos
allPheno <- read.csv("alldata_formatted_long.csv", na.strings = ".") %>%
  filter(., !is.na(var))

names.overall <- unique(allPheno$trait)

names.yearloc <- allPheno %>% distinct(., YEARLOC, trait)

names.yearloc <- with(names.yearloc, paste0(YEARLOC, "_", trait))

# now find the appropriate files
overall.out <- data.frame("trait" = names.overall,
                          "H_family" = numeric(length = length(names.overall)),
                          "H_family_SE" = numeric(length = length(names.overall)),
                          "H_plot" = numeric(length = length(names.overall)),
                          "H_plot_SE" = numeric(length = length(names.overall)))

yearloc.out <- data.frame("yearloc_trait" = names.yearloc,
                          "H_family" = numeric(length = length(names.yearloc)),
                          "H_family_SE" = numeric(length = length(names.yearloc)),
                          "H_plot" = numeric(length = length(names.yearloc)),
                          "H_plot_SE" = numeric(length = length(names.yearloc)))

# grab the values by trait
for (rown in 1:nrow(overall.out)) {
  trait <- overall.out[rown, "trait"]
  H_family <- read.csv(paste0("./overall/", trait, "_fam_H.csv")) %>% unlist
  H_family_SE <- read.csv(paste0("./overall/", trait, "_fam_SE.csv")) %>% unlist
  
  H_plot <- read.csv(paste0("./overall/", trait, "_plot_H.csv")) %>% unlist
  H_plot_SE <- read.csv(paste0("./overall/", trait, "_plot_SE.csv")) %>% unlist
  
  overall.out[rown, "H_family"] <- H_family
  overall.out[rown, "H_family_SE"] <- H_family_SE
  overall.out[rown, "H_plot"] <- H_plot
  overall.out[rown, "H_plot_SE"] <- H_plot_SE
}

# grab the values by yearloc_trait
for (rown in 1:nrow(yearloc.out)) {
  yloc_trait <- yearloc.out[rown, "yearloc_trait"]
  
  # the heritability file is not created if the genotyping variance is too low
  if (!paste0(yloc_trait, "_fam_H.csv") %in% list.files("./yearloc")) {
    yearloc.out[rown, "H_family"] <- NA
    yearloc.out[rown, "H_family_SE"] <- NA
    yearloc.out[rown, "H_plot"] <- NA
    yearloc.out[rown, "H_plot_SE"] <- NA
    next
  }
  H_family <- read.csv(paste0("./yearloc/", yloc_trait, "_fam_H.csv")) %>% unlist
  H_family_SE <- read.csv(paste0("./yearloc/", yloc_trait, "_fam_SE.csv")) %>% unlist
  
  H_plot <- read.csv(paste0("./yearloc/", yloc_trait, "_plot_H.csv")) %>% unlist
  H_plot_SE <- read.csv(paste0("./yearloc/", yloc_trait, "_plot_SE.csv")) %>% unlist
  
  yearloc.out[rown, "H_family"] <- H_family
  yearloc.out[rown, "H_family_SE"] <- H_family_SE
  yearloc.out[rown, "H_plot"] <- H_plot
  yearloc.out[rown, "H_plot_SE"] <- H_plot_SE
}

# now save these two tables
setwd("I:/My Drive/Grant_Billings_SharedWorkingFolder/PD_Paper2/calcMeans")
write.table(overall.out,
            "heret_overall.txt",
            row.names = FALSE,
            col.names = TRUE,
            quote = FALSE,
            sep = "\t")

write.table(yearloc.out,
            "heret_yearloc.txt",
            row.names = FALSE,
            col.names = TRUE,
            quote = FALSE,
            sep = "\t")
```
# Alternative method in R
You can also just do this in R, using lme4/lmer. Just extract the variance components from summary.