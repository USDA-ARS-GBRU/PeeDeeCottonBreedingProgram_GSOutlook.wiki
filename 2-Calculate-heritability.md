Here, heritability is calculated using a modified version of Jim Holland's code.

# Single Environment
See [Jim's GitHub](https://github.com/ncsumaize/Heritability_SAS/blob/master/OneEnvironLatticeHeritability.sas) for better documentation on this code.

I generated a SAS code file for each of the trait-environments. Here I provide the sample code to generate the individual SAS files. I then executed each of the .sas files with the following command:

```bash
for f in *YEARLOC_*.sas; do echo "$f";  /usr/local/SASHome/SASFoundation/9.4/bin/sas_en "$f"; done
```

# Multi-Environment
See [Jim's GitHub](https://github.com/ncsumaize/Heritability_SAS/blob/master/MultiEnvironLatticeHeritability.sas) for better documentation on this code.

# Pooling the output files
