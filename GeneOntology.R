# Load required packages
library(ChIPseeker)
library(GenomicFeatures)
library(dplyr)
library(ggplot2)
library(topGO)

base_dir <- "macs"
genome_dir <- "genome"

gff_file <- file.path(genome_dir, "PlasmoDB-68_Pfalciparum3D7.gff")
peak_file <- file.path(base_dir, "Sample01_callpeak_peaks.narrowPeak")
annotated_file <- file.path(base_dir, "Sample01_callpeak_peaks_annotated.csv")
go_output_file <- file.path(base_dir, "Sample01_GeneOntology.csv")
go_plot_file <- file.path(base_dir, "Sample01_GO_enrichment_barplot.pdf")

txdb <- makeTxDbFromGFF(file = gff_file, format = "gff")

peak <- readPeakFile(peak_file)
peakAnno <- annotatePeak(peak, tssRegion = c(-3000, 3000), TxDb = txdb, level = 'gene')
annotated_peaks <- as.data.frame(peakAnno)
write.csv(annotated_peaks, annotated_file, row.names = FALSE)

# GO Analysis
gene_data <- read.csv(annotated_file)
geneID2GO <- readMappings(file = file.path(genome_dir, "PlasmoDB-68_Pfalciparum3D7_GO.map"))
allGenes <- gene_data[, c(19, 10)]
colnames(allGenes) <- c("GeneID", "-LOG10(pvalue)")

geneList <- allGenes$`-LOG10(pvalue)`
names(geneList) <- allGenes$GeneID

geneSelectionFun <- function(geneList) geneList > 1  # Adjustable threshold

GOdata <- new("topGOdata",
              ontology = "BP",
              allGenes = geneList,
              geneSelectionFun = geneSelectionFun,
              annot = annFUN.gene2GO,
              gene2GO = geneID2GO)

resultFisher <- runTest(GOdata, algorithm = "classic", statistic = "fisher")
resultWeight01 <- runTest(GOdata, algorithm = "weight01", statistic = "fisher")
resultKS <- runTest(GOdata, algorithm = "classic", statistic = "ks")
resultKS.elim <- runTest(GOdata, algorithm = "elim", statistic = "ks")

allRes <- GenTable(GOdata,
                   classicFisher = resultFisher,
                   weight01fisher = resultWeight01,
                   classicKS = resultKS,
                   elimKS = resultKS.elim,
                   orderBy = "weight01fisher",
                   ranksOf = "weight01fisher",
                   topNodes = 100)
write.csv(allRes, go_output_file, row.names = FALSE)

go_results <- read.csv(go_output_file)
go_results$weight01fisher <- as.numeric(go_results$weight01fisher)
min_nonzero <- min(go_results$weight01fisher[go_results$weight01fisher > 0], na.rm = TRUE)
go_results$weight01fisher[is.na(go_results$weight01fisher) | go_results$weight01fisher == 0] <- min_nonzero / 10
go_results$logpval <- -log10(go_results$weight01fisher)

top_terms <- go_results[1:10, ]
pdf(go_plot_file, width = 8, height = 6)
ggplot(top_terms, aes(x = reorder(Term, logpval), y = logpval)) +
  geom_bar(stat = "identity", fill = "#F3766E", width = 0.7) +
  coord_flip() +
  labs(x = NULL, y = "-log10(p-value)", title = "GO Enrichment of Peak-Associated Genes") +
  theme_minimal(base_size = 12)
dev.off()
