Using the 100 data subsets, run the following code to get GWAS hits:

```bash
for i in {1..100}; 
  do plink --bfile ./"$i"/plink_"$i" --out ./"$i"/plink_"$i" --allow-no-sex --chr-set 26 --pca 40; 
  plink --bfile ./"$i"/plink_"$i" \
        --out ./"$i"/plink_"$i" \
        --covar ./"$i"/plink_"$i".eigenvec \
        --covar-number 1-5 \
        --allow-no-sex \
        --chr-set 26 \
        --pheno phenoMat_plink.txt \
        --all-pheno \
        --linear hide-covar \
        --adjust > CV_"$i"_GWAS.out; 
done
```

Filter the GWAS hits with p-value < 20% FDR using AWK:
```bash
for i in {1..100}; 
    do for f in ./"$i"/*.assoc.linear.adjusted; 
        do awk '{ if ($9 < 0.20) {print $2}}' "$f"  > "$f".filt;
    done; 
done
```