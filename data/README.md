# Data folder

The raw data is public, so it is not stored in this repository.
Download it and put it in this folder before running `analysis.R`.

## 1. GSE32863 (lung adenocarcinoma, microarray)
- Source: NCBI GEO, accession GSE32863
- File to download: `GSE32863_series_matrix.txt.gz`
- Save it here as: `data/GSE32863_series_matrix.txt.gz`

## 2. TCGA-LUAD (validation, RNA-seq)
- Source: GDC Data Portal, project TCGA-LUAD
- No manual download needed. `analysis.R` downloads it with the TCGAbiolinks package
  (about 541 MB) into a `GDCdata/` folder.
