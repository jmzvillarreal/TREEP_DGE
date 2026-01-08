# Hands-on session Differential Gene Expression

1️⃣ Install conda environment:
```bash
conda env create -f DGE.yml
```
2️⃣ Activate and check hands-on session environment:
```bash
conda activate RNAseq
conda list
```
3️⃣ Open R console:
```bash
R
```
4️⃣ DeSEQ2 analysys


```r

## Load required libraries

library(DESeq2)
library(ggplot2)
library(ggrepel)

## DESeq2 DGE analysis

# We start from raw counts
countTable = read.csv("raw_counts.csv",header=TRUE,row.names = 1)
# Define the metadata
experiment_design=read.csv('metadata.csv', header=T, row.names= 1)
experiment_design$condition <- factor(c("2D","2D","2D","2D","2D","3D","3D","3D"))
experiment_design$condition <- relevel(experiment_design$condition, "2D")
# Build the DESeqData
cds <- DESeqDataSetFromMatrix(countData = countTable, colData=experiment_design, design= ~ condition)
# Normalize and variance adjustment 
cds_DESeqED <- DESeq(cds,parallel = TRUE)
# DGE analysis with Benjamini-Hochberg correction
res <- results(cds_DESeqED,parallel = TRUE,alpha = 0.05, pAdjustMethod = "BH")
write.csv(res,file = "3D_vs_2D_results.csv",row.names = TRUE)
# Extract significant DEGs
significant_genes <- res[res$padj < 0.05 & !is.na(res$padj), ]
write.csv(significant_genes,file = "3D_vs_2D_DEGs.csv",row.names = TRUE)
# Extract normalized counts
normalizedReadCounts = counts(cds_DESeqED,normalized=TRUE)
write.csv(normalizedReadCounts,file = "norm_counts.csv")

#### Volcano plot 

res$Type <- "NONE"
res$Type[res$padj < 0.05 & res$log2FoldChange < 0] <- "DOWN"
res$Type[res$padj < 0.05 & res$log2FoldChange > 0] <- "UP"
cols <- c("NONE" = "#474657", "DOWN" = "#157ded", "UP" = "#f2800f")

p <- ggplot (res, aes(x=log2FoldChange, y=-log10(padj), color=Type)) +
  scale_colour_manual(values = cols) +
  geom_point(size = 1, alpha = 0.75, na.rm = T) +
  theme_bw(base_size = 18) +
  theme(plot.background = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank()
  ) +
  theme(axis.line = element_line(color = "black")) +
  theme(legend.position="none") +
  xlab(expression(log[2]("Fold Change"))) + 
  ylab(expression(-log[10]("padj"))) +
  geom_hline(yintercept = 1.3, colour="red4", linetype="dashed") + 
  geom_vline(xintercept = 0.0, colour="#474657", linetype="dashed") +
  scale_y_continuous(trans = "log1p")+
  theme_bw() +
  theme(legend.position="none") +
  ggtitle("3D_vs_2D") +
  theme(plot.title = element_text(hjust = 0.5)) 

print(p)

#### Principal Component Analysis:

pca <- prcomp(t(scale(normalizedReadCounts)))

percentVar <- round(100 * pca$sdev^2 / sum(pca$sdev^2))

pca_data <- data.frame(PC1 = pca$x[,1], 
                       PC2 = pca$x[,2], 
                       condition = experiment_design$condition,
                       name = rownames(experiment_design))

p <- ggplot(pca_data, aes(PC1, PC2, color = condition, label = name)) +
  geom_point(size = 3) +
  geom_text_repel() +  # To label the samples
  xlab(paste0("PC1: ", percentVar[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar[2], "% variance")) +
  theme_minimal() +
  theme(legend.title = element_blank())

print(p)

```
