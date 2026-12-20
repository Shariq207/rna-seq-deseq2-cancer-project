#Load feature count matrix
cnt <- read.delim("FCM.tsv", row.names = 1, check.names =  FALSE)
#Check structure of eature count matrix
str(cnt)

#Load metadata file
met <- read.csv("metadata.csv", row.names = 1)
#Check structure of metadata
str(met)

#Check whether all column names of feature count matrix are present as row names in metadata
all (colnames(cnt) %in% rownames(met))
#Check whether the order of column names in FCM and row names in metadata are same
all(colnames(cnt) == rownames(met))

#Load DESeq2 library
library(DESeq2)

#Set condition column of metadata as categorical (DMSO as baseline and TSA as treated)
met$condition <- factor(met$condition, levels = c("DMSO", "TSA"))

#Creating DESeq dataframe for DEG analysis
dds <- DESeqDataSetFromMatrix(countData = cnt, colData = met, design = ~ condition)
dds

#Removing low count genes
keep <- rowSums(counts(dds) >= 10) >=3
dds <- dds[keep,]
dim(dds)
sum(duplicated(rownames(dds)))
#Using DESeq function for DEG analysis
deg <- DESeq(dds)
res <- results(deg)

#Saving results in a csv file
write.csv(res, "DEG_results.csv")

#Summary of results
summary(res)


#Converting results to a dataframe
res_df <- as.data.frame(res)

#Loading Human Ensemble IDs and gene names database for annotation
library(org.Hs.eg.db)

#Mapping ENSEMBLE IDs to gene names
res_df$symbol <- mapIds(org.Hs.eg.db,
                        keys = rownames(res_df),
                        column = "SYMBOL",
                        keytype = "ENSEMBL",
                        multiVals = "first")

#Results with alpha = 0.05 and LFC > 2X
sig <- subset(res_df, padj < 0.05 & abs(log2FoldChange) > 1)
nrow(sig)
sum(sig$log2FoldChange > 0)  # up
sum(sig$log2FoldChange < 0)  # down

head(sig)

#Saving inificant results
write.csv(sig, "DEG_results_sig.csv")

#Builiding PCA plot for qulaity check
library(ggplot2)
library(ggrepel)
vsd <-vst(deg, blind = FALSE)
plotPCA(vsd, intgroup = "condition")
ggsave("PCA_plot.png", width = 8, height = 6, dpi = 300)

#Estimating Size factor
sizeFactors(deg)

#Building Dispersion Plots
plotDispEsts(deg)

#Building MA plot
plotMA(res, ylim = c(-5, 5))

#Top 30 genes
library(dplyr)
top_30_genes <- sig %>% 
  arrange(padj) %>% 
  head(30)
write.csv(top_30_genes, "Top_30_genes.csv")

#Top 15 genes
top_15_genes <- sig %>% 
  arrange(padj) %>% 
  head(15)
write.csv(top_15_genes, "Top_15_genes.csv")

#Building volcano plot
  #Filter out values having null P-adj
vol <- res_df %>% 
  filter(!is.na(padj))
  #Build the plot
ggplot(vol, aes(x=log2FoldChange, y= -log10(padj), color =  case_when(
  padj < 0.05 & log2FoldChange > 1 ~ "Up",
  padj < 0.05 & log2FoldChange < -1 ~ "Down",
  TRUE ~ "NS"
)))+ 
  labs(color= "") +
  scale_color_manual(values = c("Up" = "red", "Down" = "blue", "NS" = "grey")) +
  geom_point(alpha = 0.5) + 
  geom_text_repel(data = top_15_genes, aes(label = symbol), hjust = -0.2, vjust = 0.5, show.legend = FALSE)


#Building Heat map
library(ComplexHeatmap)
  #Normalizing DEG data
mat <- counts(deg, normalized = T)[rownames(top_15_genes), ]
  # Get Z-values
mat.z <- t(apply(mat,1,scale))
colnames(mat.z) <- c("TSA_1","TSA_2","TSA_3","DMSO_1","DMSO_2","DMSO_3")
  #Build Heat Map
Heatmap(mat.z, cluster_rows = TRUE, cluster_columns = TRUE, column_labels = colnames(mat.z), row_labels =  (top_15_genes$symbol), name = "z-score")


#GO enrichement
library(clusterProfiler)
up_genes <- sig %>% filter(log2FoldChange > 0) %>% rownames()
down_genes <- sig %>% filter(log2FoldChange < 0) %>% rownames()
universe <- rownames(res_df)

ego_up <- enrichGO(gene = up_genes,
                   universe = universe,
                   OrgDb = org.Hs.eg.db,
                   keyType = "ENSEMBL",
                   ont = "BP",
                   pAdjustMethod = "BH",
                   pvalueCutoff = 0.05,
                   qvalueCutoff = 0.05,
                   readable = TRUE)

head(ego_up, 15)

ego_down <- enrichGO(gene = down_genes,
                     universe = universe,
                     OrgDb = org.Hs.eg.db,
                     keyType = "ENSEMBL",
                     ont = "BP",
                     pAdjustMethod = "BH",
                     pvalueCutoff = 0.05,
                     qvalueCutoff = 0.05,
                     readable = TRUE)

head(ego_down$Description, 15)

nrow(ego_down)
nrow(ego_up)
ego_down$Description

write.csv(as.data.frame(ego_up), "GO_up_BP.csv", row.names = FALSE)
write.csv(as.data.frame(ego_down), "GO_down_BP.csv", row.names = FALSE)

p_go_up <- dotplot(ego_up, showCategory = 10, font.size = 9) +
  ggtitle("GO BP - Up in TSA")

p_go_down <- dotplot(ego_down, showCategory = 5, font.size = 9) +
  ggtitle("GO BP - Down in TSA")


ggsave("GO_up_dotplot.png", p_go_up, width = 10, height = 7, dpi = 300)
ggsave("GO_down_dotplot.png", p_go_down, width = 10, height = 5, dpi = 300)

#Compare with original edgeR results (Liu et al. 2017)
download.file("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE82nnn/GSE82204/suppl/GSE82204_150923_TSA_edgeR_gene_table.txt.gz",
              destfile = "original_edgeR.txt.gz")

orig <- read.delim(gzfile("original_edgeR.txt.gz"))
head(orig)
dim(orig)
colnames(orig)

colnames(orig)[1] <- "symbol"
orig$padj <- p.adjust(orig$PValue, method = "BH")

merged <- merge(res_df, orig, by = "symbol", suffixes = c("_deseq2", "_edger"))

dim(merged)
head(merged[, c("symbol","log2FoldChange","logFC","padj_deseq2","padj_edger")])
cor(merged$log2FoldChange, merged$logFC, use = "complete.obs")


ggplot(merged, aes(x = logFC, y = log2FoldChange)) +
  geom_point(alpha = 0.3, size = 0.8) +
  geom_abline(slope = 1, intercept = 0, color = "red", linetype = "dashed") +
  labs(x = "Original edgeR logFC (Liu et al. 2017)",
       y = "Our DESeq2 log2FoldChange",
       title = "Reproducibility: r = 0.97") +
  theme_minimal()

# Sig overlap
orig_sig <- subset(orig, padj < 0.05 & abs(logFC) > 1)
nrow(orig_sig)
sum(orig_sig$symbol %in% sig$symbol)