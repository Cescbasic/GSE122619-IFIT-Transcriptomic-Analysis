# GSE122619 transcriptomic analysis — reconstructed QC component

Based on manuscript sections 2.5–2.6. This is not the recovered original code and has not been executed against the original data. It accepts an existing gene-count matrix rather than regenerating counts from BAM files. The remaining original differential expression, enrichment and network scripts are not included.

Run from the repository directory:

```sh
Rscript install_packages.R
Rscript IFIT_RNAseq_analysis.R metadata.tsv counts.tsv results
```

Metadata columns: sample, group, race, sex, donor. Counts: first column unique gene symbols, remaining columns named by sample ID. Use only metadata approved for public release. Each run creates a fresh output directory. HTML exports require their companion dependency folders. Plot export failures are logged separately. R 4.5.3 was reported in the manuscript; package versions were not supplied. Plot styling and output naming are reconstructed choices.

Source dataset: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE122619
