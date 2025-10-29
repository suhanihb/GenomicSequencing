library(DESeq2) 
library(EnhancedVolcano)
library(pheatmap)
library(ggplot2)
library(RColorBrewer)
library(dplyr)

counts_file <- "RNAseq_Outputs/counts.txt"
metadata_file <- "RNAseq_Outputs/SampleInfo.txt"
control <- "Control"
treatment <- "Treatment"
qval <- 0.05

countData <- read.csv(counts_file, header = TRUE, sep = "\t")
metaData <- read.csv(metadata_file, header = TRUE, sep = "\t")

dds <- DESeqDataSetFromMatrix(countData = countData, colData = metaData, design = ~Group, tidy = TRUE)
dds[["Group"]] <- relevel(dds[["Group"]], ref = "Control")
dds <- DESeq(dds)
res <- results(dds, contrast = c("Group", "Treatment", "Control"))
resSig <- res[which(res$padj < qval), ]
deg <- resSig[order(resSig$log2FoldChange, decreasing = TRUE), ]
deg <- cbind(rownames(deg), deg)
colnames(deg)[colnames(deg) == "rownames(deg)"] <- "geneID"
write.table(deg, "RNAseq_Outputs/DEGenes.txt", sep = "\t", quote = FALSE, row.names = FALSE)


# de_genes_upreg <- de_genes_nobatch[which(deg$log2FoldChange > 2), ]
# de_genes_downreg <- de_genes_nobatch[which(deg$log2FoldChange < -2), ]
# cat("Number of upregulated genes:", nrow(de_genes_upreg), "\n")
# cat("Number of downregulated genes:", nrow(de_genes_downreg), "\n")

pdf("RNAseq_Figures.pdf")

rld <- rlog(dds, blind = TRUE)
pca_rld <- plotPCA(rld, intgroup = "Group", returnData = TRUE)
percentVar <- round(100 * attr(pca_rld, "percentVar"))
ggplot(pca_rld, aes(x = PC1, y = PC2, color = !!sym("Group"))) +
    labs(fill = "Group") +
    geom_point(size = 3) +
    xlab(paste0("PC1: ", percentVar[1], "% variance")) +
    ylab(paste0("PC2: ", percentVar[2], "% variance")) +
    theme(text = element_text(family = "serif", size = 8)) +
    coord_fixed()
    
normalized_counts <- counts(dds, normalized = TRUE)
spearman_corr <- cor(normalized_counts, method = "spearman")
pheatmap(
    spearman_corr,
    color = colorRampPalette(brewer.pal(n = 7, name = "Reds"))(100),
    display_numbers = TRUE,
    number_color = "#000000",
    fontsize_number = 8,
    fontsize = 8
)

min_log2FC <- min(deg$log2FoldChange, na.rm = TRUE)
max_log2FC <- max(deg$log2FoldChange, na.rm = TRUE)
min_padj <- -log10(max(deg$padj, na.rm = TRUE))
max_padj <- -log10(min(deg$padj, na.rm = TRUE))
plotMA(
    res,
    alpha = 0.05,
    main = "Treatment vs Control",
    ylim = c(min_log2FC, max_log2FC),
    xaxt = "n",
    cex = 0.5,
    cex.lab = 1.2,
    colLine = "#000000",
    colNonSig = "#999999",
    colSig = "#000000"
)
MA_xlim <- c(1, 10, 100, 1000, 10000, 100000, 1000000)
axis(1, at = MA_xlim, labels = MA_xlim)

keyvals <- ifelse(between(deg$log2FoldChange, -1, 1), "#999999",
                  ifelse(deg$padj > 0.05, "#999999", "#000000"))
names(keyvals)[keyvals == "#000000"] <- "pass log2FC and p-value"
names(keyvals)[keyvals == "#999999"] <- "fail log2FC or p-value"
plot(EnhancedVolcano(
    deg,
    lab = "",
    title = "Treatment vs Control",
    caption = paste(nrow(deg), "variables, padj <= 0.05, Log2FC >= 1"),
    colCustom = keyvals,
    pointSize = 1,
    subtitle = NULL,
    captionLabSize = 8,
    legendLabSize = 8,
    legendIconSize = 1.5,
    x = "log2FoldChange",
    y = "padj",
    xlim = c(min_log2FC, max_log2FC),
    ylim = c(min_padj, max_padj),
    axisLabSize = 8,
    pCutoff = 0.05,
    FCcutoff = 2.0,
    colAlpha = 1,
    border = "partial",
    borderWidth = 1.5,
    borderColour = "#000000",
))

dev.off()
