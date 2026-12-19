# Which Genes Switch On in Cancer? Differential Gene Expression in Lung Adenocarcinoma (R)

Paired differential expression analysis of lung adenocarcinoma (LUAD) tumours versus matched normal lung,
with biological interpretation and validation in an independent cohort.

## Question
Which genes change their expression in lung adenocarcinoma compared with normal lung tissue, what do these genes do,
and do the findings hold in an independent dataset?

## Data
| Role | Dataset | Technology | Samples |
|---|---|---|---|
| Discovery | GEO [GSE32863](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE32863) | Illumina HumanWG-6 v3.0 microarray | 116 (57 matched pairs used) |
| Validation | TCGA-LUAD (via TCGAbiolinks, STAR counts) | RNA-seq | 58 matched pairs |

## Methods in short
- Paired model with patient as blocking factor (limma), Benjamini-Hochberg adjustment
- Differentially expressed: adjusted p < 0.05 and |log2 fold change| >= 1
- One probe per gene (highest average expression); gene symbols updated with org.Hs.eg.db
- GO Biological Process enrichment with clusterProfiler
- Validation: limma-voom on TCGA raw counts, genes matched by symbol

## Main results
- 25,440 genes tested: **561 up, 756 down** in tumours
- Up genes: cell division (chromosome segregation, spindle); down genes: blood vessels, immune cells, lung tissue structure
- Validation: **95.6%** of 1,220 significant genes tested in both datasets changed in the same direction (Spearman rho = 0.65 over 15,394 shared genes)

![Volcano plot](figures/volcano.png)
![Validation](figures/validation.png)

## Repository
```
analysis.R      full analysis, start to finish
results/        tables (all probes, genes, annotated genes, GO terms, validation)
figures/        all figures
```

## How to run
1. Install R 4.5 and the packages listed at the top of `analysis.R` (Bioconductor 3.22).
2. Download `GSE32863_series_matrix.txt.gz` from the GEO page above and put it in a folder named `data/`.
3. Run `analysis.R` from the project folder. The TCGA download needs internet (about 540 MB).

Note: with rvest 1.1.0, TCGAbiolinks failed to load; installing rvest 1.0.5 fixed it (see the script).

## Limitations
Bulk tissue mixes cell types, so part of the signal reflects tissue composition. This is an association study only.
Microarray and RNA-seq fold changes are on different scales.

## Author
Syeda Kisa Zahra - kisazahra7862@gmail.com - [LinkedIn](https://www.linkedin.com/in/kisa-zahra-a4417236b)
