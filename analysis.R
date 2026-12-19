# =====================================================================
# Which Genes Switch On in Cancer?
# Differential gene expression in lung adenocarcinoma (LUAD)
# Discovery:  GEO GSE32863 (Illumina microarray, 57 matched pairs)
# Validation: TCGA-LUAD (RNA-seq counts, 58 matched pairs)
# R 4.5.1, Bioconductor 3.22
# Run from the project folder. Put the GEO file in data/ (see README).
# =====================================================================

## 0. Packages (run once) ---------------------------------------------
# install.packages(c("BiocManager", "ggplot2", "ggrepel", "pheatmap"))
# BiocManager::install(c("GEOquery", "limma", "edgeR", "org.Hs.eg.db",
#                        "clusterProfiler", "TCGAbiolinks",
#                        "SummarizedExperiment"), update = FALSE, ask = FALSE)
# NOTE: in Dec 2026 TCGAbiolinks failed to load with rvest 1.1.0
#       ("object '%>%' is not exported by 'namespace:rvest'").
#       Fix used: install the older version
# install.packages("https://cran.r-project.org/src/contrib/Archive/rvest/rvest_1.0.5.tar.gz",
#                  repos = NULL, type = "source")

library(GEOquery); library(limma); library(edgeR)
library(ggplot2);  library(ggrepel); library(pheatmap)
library(org.Hs.eg.db); library(clusterProfiler)
library(TCGAbiolinks); library(SummarizedExperiment)

dir.create("figures", showWarnings = FALSE)
dir.create("results", showWarnings = FALSE)

## 1. Load GSE32863 and check the data ---------------------------------
gse  <- getGEO(filename = "data/GSE32863_series_matrix.txt.gz")
expr <- exprs(gse)      # expression (already log2, normalised)
info <- pData(gse)      # sample information
anno <- fData(gse)      # probe / gene information

dim(expr)               # 48803 probes x 116 samples
sum(is.na(expr))        # 0 missing values
range(expr)             # 6.34 - 16.05

group   <- factor(ifelse(grepl("_N ", info$title), "Normal", "Tumour"))
patient <- sub(".* (\\S+)_[NT] .*", "\\1", info$title)
table(group)                  # 58 normal, 58 tumour
sum(table(patient) == 2)      # 57 matched pairs

## 2. Quality control: boxplot and PCA ---------------------------------
png("figures/boxplot.png", width = 1600, height = 700)
boxplot(expr, outline = FALSE, xaxt = "n",
        col = ifelse(group == "Normal", "steelblue", "tomato"),
        main = "Expression per sample (blue = normal, red = tumour)",
        ylab = "log2 expression")
dev.off()

pca <- prcomp(t(expr))
pct <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 1)
png("figures/pca.png", width = 900, height = 800, res = 120)
plot(pca$x[, 1], pca$x[, 2], pch = 19,
     col = ifelse(group == "Normal", "steelblue", "tomato"),
     xlab = paste0("PC1 (", pct[1], "%)"),
     ylab = paste0("PC2 (", pct[2], "%)"),
     main = "PCA of GSE32863 samples")
legend("topright", c("Normal", "Tumour"),
       col = c("steelblue", "tomato"), pch = 19)
dev.off()

## 3. Paired differential expression (limma) ---------------------------
keep <- patient %in% names(which(table(patient) == 2))   # 57 pairs
g <- factor(group[keep], levels = c("Normal", "Tumour"))
p <- factor(patient[keep])

design <- model.matrix(~ p + g)
fit <- eBayes(lmFit(expr[, keep], design))
res <- topTable(fit, coef = "gTumour", number = Inf)
res$Symbol <- anno[rownames(res), "Symbol"]
write.csv(res, "results/limma_all_probes.csv")

sum(res$adj.P.Val < 0.05 & res$logFC >= 1)    # 652 probes up
sum(res$adj.P.Val < 0.05 & res$logFC <= -1)   # 935 probes down

## 4. One row per gene and classification ------------------------------
genes <- res[res$Symbol != "", ]
genes <- genes[order(-genes$AveExpr), ]
genes <- genes[!duplicated(genes$Symbol), ]   # keep highest-expressed probe

genes$status <- "Not significant"
genes$status[genes$adj.P.Val < 0.05 & genes$logFC >= 1]  <- "Up"
genes$status[genes$adj.P.Val < 0.05 & genes$logFC <= -1] <- "Down"
genes <- genes[order(genes$adj.P.Val), ]
table(genes$status)       # Down 756, Not significant 24123, Up 561
write.csv(genes, "results/gene_results.csv", row.names = FALSE)

## 5. Volcano plot ------------------------------------------------------
top <- rbind(head(genes[genes$status == "Up", ], 10),
             head(genes[genes$status == "Down", ], 10))
v <- ggplot(genes, aes(logFC, -log10(adj.P.Val), colour = status)) +
  geom_point(size = 0.8, alpha = 0.6) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  geom_text_repel(data = top, aes(label = Symbol),
                  colour = "black", size = 3, max.overlaps = Inf) +
  scale_colour_manual(values = c("Down" = "steelblue",
                                 "Not significant" = "grey70",
                                 "Up" = "tomato")) +
  labs(title = "Tumour vs normal lung (GSE32863, 57 pairs)",
       x = "log2 fold change", y = "-log10 adjusted p-value", colour = NULL) +
  theme_classic()
ggsave("figures/volcano.png", v, width = 8, height = 6, dpi = 300)

## 6. Heatmap of the top 50 genes ---------------------------------------
sel <- rbind(head(genes[genes$status == "Up", ], 25),
             head(genes[genes$status == "Down", ], 25))
mat <- expr[rownames(sel), keep]
rownames(mat) <- sel$Symbol
ann <- data.frame(Group = group[keep], row.names = colnames(mat))
pheatmap(mat, scale = "row", annotation_col = ann,
         annotation_colors = list(Group = c(Normal = "steelblue",
                                            Tumour = "tomato")),
         show_colnames = FALSE, fontsize_row = 8,
         main = "Top 50 differentially expressed genes",
         filename = "figures/heatmap.png", width = 10.5, height = 10)

## 7. Update gene symbols (Entrez -> current symbol) --------------------
ids <- as.character(anno[rownames(genes), "Entrez_Gene_ID"])
ok  <- ids %in% keys(org.Hs.eg.db)
genes$CurrentSymbol <- genes$Symbol
new <- mapIds(org.Hs.eg.db, keys = ids[ok], keytype = "ENTREZID",
              column = "SYMBOL")
genes$CurrentSymbol[ok] <- ifelse(is.na(new), genes$Symbol[ok], new)
genes$Entrez <- ids
sum(genes$Symbol != genes$CurrentSymbol)       # 6240 symbols updated
write.csv(genes, "results/gene_results_annotated.csv", row.names = FALSE)

## 8. GO Biological Process enrichment ----------------------------------
universe <- genes$Entrez[genes$Entrez %in% keys(org.Hs.eg.db)]
run_go <- function(direction) {
  enrichGO(gene = genes$Entrez[genes$status == direction],
           universe = universe, OrgDb = org.Hs.eg.db,
           keyType = "ENTREZID", ont = "BP",
           pAdjustMethod = "BH", readable = TRUE)
}
ego_up   <- run_go("Up")
ego_down <- run_go("Down")
write.csv(as.data.frame(ego_up),   "results/GO_up.csv",   row.names = FALSE)
write.csv(as.data.frame(ego_down), "results/GO_down.csv", row.names = FALSE)
ggsave("figures/GO_up.png", dotplot(ego_up, showCategory = 15) +
         ggtitle("Upregulated genes"), width = 9, height = 8, dpi = 300)
ggsave("figures/GO_down.png", dotplot(ego_down, showCategory = 15) +
         ggtitle("Downregulated genes"), width = 9, height = 8, dpi = 300)

## 9. Validation data: TCGA-LUAD paired samples (needs internet, ~540 MB)
q <- GDCquery(project = "TCGA-LUAD",
              data.category = "Transcriptome Profiling",
              data.type = "Gene Expression Quantification",
              workflow.type = "STAR - Counts",
              sample.type = c("Primary Tumor", "Solid Tissue Normal"))
r   <- getResults(q)
table(r$sample_type)                           # 540 tumour, 59 normal
pid <- substr(r$cases, 1, 12)
paired <- intersect(pid[r$sample_type == "Primary Tumor"],
                    pid[r$sample_type == "Solid Tissue Normal"])
length(paired)                                 # 58 patients with both

q2 <- GDCquery(project = "TCGA-LUAD",
               data.category = "Transcriptome Profiling",
               data.type = "Gene Expression Quantification",
               workflow.type = "STAR - Counts",
               sample.type = c("Primary Tumor", "Solid Tissue Normal"),
               barcode = r$cases[pid %in% paired])

# download in small chunks and retry broken files (128 files)
m <- getResults(q2)
f <- file.path("GDCdata", "TCGA-LUAD", "Transcriptome_Profiling",
               "Gene_Expression_Quantification", m$id, m$file_name)
good <- function() file.exists(f) & (tools::md5sum(f) %in% m$md5sum)
for (i in 1:5) {
  ok <- good()
  if (all(ok)) break
  unlink(f[!ok])
  try(GDCdownload(q2, files.per.chunk = 5))
}
table(good())                                  # all TRUE

tcga <- GDCprepare(q2)
saveRDS(tcga, "tcga_paired.rds")

## 10. TCGA paired analysis (limma-voom) --------------------------------
cd <- as.data.frame(colData(tcga))
cd$patient <- substr(cd$barcode, 1, 12)

tum <- cd[cd$sample_type == "Primary Tumor", ]
tum <- tum[!duplicated(tum$patient), ]         # one tumour per patient
nor <- cd[cd$sample_type == "Solid Tissue Normal", ]
nor <- nor[nor$patient %in% tum$patient, ]
tum <- tum[tum$patient %in% nor$patient, ]
tum <- tum[match(nor$patient, tum$patient), ]  # same patient order
use <- c(nor$barcode, tum$barcode)

counts <- assay(tcga, "unstranded")[, use]
pat <- factor(substr(use, 1, 12))
grp <- factor(rep(c("Normal", "Tumour"), c(nrow(nor), nrow(tum))),
              levels = c("Normal", "Tumour"))
table(grp); length(unique(pat))                # 58 / 58, 58 patients
summary(colSums(counts))                       # millions = raw counts

y <- DGEList(counts = counts,
             genes = data.frame(Symbol = rowData(tcga)$gene_name,
                                row.names = rownames(counts)))
y <- y[filterByExpr(y, group = grp), , keep.lib.sizes = FALSE]
y <- calcNormFactors(y)

design <- model.matrix(~ pat + grp)
v   <- voom(y, design)
fit <- eBayes(lmFit(v, design))
tt  <- topTable(fit, coef = "grpTumour", number = Inf)
tt  <- tt[order(-tt$AveExpr), ]
tt  <- tt[!duplicated(tt$Symbol), ]

## 11. Compare discovery and validation ---------------------------------
a <- genes[, c("CurrentSymbol", "logFC", "adj.P.Val", "status")]
names(a) <- c("Symbol", "logFC_GEO", "padj_GEO", "status_GEO")
b <- tt[, c("Symbol", "logFC", "adj.P.Val")]
names(b) <- c("Symbol", "logFC_TCGA", "padj_TCGA")
m <- merge(a, b, by = "Symbol")
write.csv(m, "results/validation_results.csv", row.names = FALSE)

nrow(m)                                              # 15394 shared genes
cor(m$logFC_GEO, m$logFC_TCGA, method = "spearman")  # 0.65
s <- m[m$status_GEO != "Not significant", ]
nrow(s)                                              # 1220
mean(sign(s$logFC_GEO) == sign(s$logFC_TCGA))        # 0.956 same direction
mean(sign(s$logFC_GEO) == sign(s$logFC_TCGA) & s$padj_TCGA < 0.05)  # 0.918
table(s$status_GEO, s$logFC_TCGA > 0)

p <- ggplot(m, aes(logFC_GEO, logFC_TCGA)) +
  geom_point(size = 0.5, alpha = 0.3) +
  geom_point(data = s, aes(colour = status_GEO), size = 0.8) +
  scale_colour_manual(values = c(Down = "steelblue", Up = "tomato")) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_vline(xintercept = 0, linetype = "dashed") +
  labs(x = "log2 fold change, GSE32863 (microarray)",
       y = "log2 fold change, TCGA-LUAD (RNA-seq)", colour = NULL) +
  theme_classic()
ggsave("figures/validation.png", p, width = 7, height = 6, dpi = 300)

sessionInfo()
