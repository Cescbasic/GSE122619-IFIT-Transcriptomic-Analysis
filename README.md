# GSE122619 transcriptomic analysis 

Run from the repository directory:

```sh
Rscript install_packages.R
Rscript IFIT_RNAseq_analysis.R metadata.tsv counts.tsv results
```

Metadata columns: sample, group, race, sex, donor. 

Source dataset: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE122619
