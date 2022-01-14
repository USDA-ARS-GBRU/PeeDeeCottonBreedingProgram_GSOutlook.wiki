How to get means from SAS

`proc import datafile = "G:\My Drive\Grant_Billings_SharedWorkingFolder\PD_Paper2\calcMeans\alldata_formatted_long.csv" out = part1 dbms = CSV REPLACE;`
	`guessingrows = 2000000;`
`run;`

`proc sort data=part1;`
	`by TRAIT;`
`run;`

`proc template;`
	`define column Common.PValue;`
	`notes "Default p-value column";`
	`just = r;`
	`format = pvalue17.15;`
 	`end;`
`run;`

`ods output LSMeans   = out_est;`

`proc mixed data=part1 namelen=100 ;`
	`class YEARLOC REP IBLOC UNIFORM_ID;`
	`by trait;`
	`model var = UNIFORM_ID | YEARLOC;`
	`random REP(YEARLOC) IBLOC(REP*YEARLOC);`
	`lsmeans UNIFORM_ID;`
	`lsmeans UNIFORM_ID*YEARLOC;`
`run;`

`ods output close;`

`data out_est; set out_est;`
`run;`

`proc export data=out_est outfile="G:\My Drive\Grant_Billings_SharedWorkingFolder\PD_Paper2\calcMeans\geno-yloc_lsmeans.csv" DBMS=CSV REPLACE;`
`run;`

`quit;`
