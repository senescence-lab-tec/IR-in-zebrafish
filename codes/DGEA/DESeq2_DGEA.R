#DESeq2 DGEA, zebrafish data

library(DESeq2)
library(pheatmap)
library(tidyverse)
library(ggsci)
library(ashr)


# load data ---------------------------------------------------------------

raw_gene_counts <- read.delim("D:/PhD thesis/My data/Zebrafish/geneCounts/zebrafish_counts.txt", 
                              header = T, 
                              sep = "\t", 
                              skip = 1)

#extract gene lengths
gene_lengths <- raw_gene_counts[, c(1, 6)]

#rearrange table and rename columns
raw_gene_counts <- raw_gene_counts[, c(1, 13:15, 7:12, 16:18)]

names(raw_gene_counts) <- c("Geneid", 
                            "ZC41", 
                            "ZC42", 
                            "ZC43", 
                            "ZC101", 
                            "ZC102", 
                            "ZC103", 
                            "ZC151", 
                            "ZC152", 
                            "ZC153", 
                            "ZHF101", 
                            "ZHF102", 
                            "ZHF103")

rownames(raw_gene_counts) <- raw_gene_counts$Geneid
raw_gene_counts[1] <- NULL

#check the library size per sample
colSums(raw_gene_counts)

#ZC41      ZC42      ZC43     ZC101     ZC102     ZC103     ZC151     ZC152     ZC153    ZHF101    ZHF102    ZHF103 
#93888801 102898824 114120933 153649041 150129301  85255995 121446464 140955985 111726241 121000375  92899235 121627985


# define meta data --------------------------------------------------------

experiment <- data.frame(grp = c(rep("4dpf_CTRL", 3), 
                                 rep("10dpf_CTRL", 3), 
                                 rep("15dpf_CTRL", 3), 
                                 rep("10dpf_HFD", 3)))

rownames(experiment) <- colnames(raw_gene_counts)

experiment$grp <- factor(experiment$grp, levels = c("4dpf_CTRL", 
                                                    "10dpf_CTRL", 
                                                    "15dpf_CTRL", 
                                                    "10dpf_HFD"))


# generate the DESeq2 object ----------------------------------------------

dds <- DESeqDataSetFromMatrix(countData = raw_gene_counts, 
                              colData = experiment, 
                              design = ~ grp)

#estimate size factors for normalization
dds <- estimateSizeFactors(dds)

#calculate FPKM values for each gene
mcols(dds)$basepairs <- gene_lengths$Length

fpkm_values <- fpkm(dds, robust = F)

#write.table(data.frame("Geneid" = rownames(fpkm_values), fpkm_values), file = "D:/PhD thesis/My data/Zebrafish/Analyses/DESeq2/FPKM/Zebrafish-FPKM-values-all-genes.txt", quote = F, sep = "\t", row.names = F)


# quality control ---------------------------------------------------------

#apply log transformation
vsd_counts <- vst(dds, 
                  blind = F)

#extract the matrix of log transformed counts
vsd_mat_counts <- assay(vsd_counts)

#compute the correlation values between samples
vsd_cor_counts <- cor(vsd_mat_counts)

#generate correlation heatmap
pheatmap(vsd_cor_counts, 
         annotation = select(experiment, c("grp")), 
         border_color = NA, 
         fontsize = 11)

#extract PCA data
pcaData <- plotPCA(vsd_counts, 
                   intgroup = c("grp"), 
                   returnData = TRUE)

percentVar <- round(100 * attr(pcaData, "percentVar"))

pcaData$group <- factor(pcaData$group, levels = c("4dpf_CTRL", 
                                                  "10dpf_CTRL", 
                                                  "15dpf_CTRL", 
                                                  "10dpf_HFD"))

#plot PCA
pca_plot <- ggplot(pcaData, aes(PC1, PC2, color = group, pch = group)) + 
  geom_point(size = 3) + 
  xlab(paste0("PC1: ",percentVar[1],"% variance")) + 
  ylab(paste0("PC2: ",percentVar[2],"% variance")) + 
  theme_classic() +
  theme(axis.title = element_text(size = rel(1.25)), 
        axis.text.x = element_text(size = rel(1.5)),
        axis.text.y = element_text(size = rel(1.5)), 
        legend.title = element_blank(), 
        legend.key.size = unit(0.5, "cm"), 
        legend.text = element_text(size = rel(1))) + 
  scale_color_d3()

#ggsave("D:/PhD thesis/My data/Zebrafish/Analyses/DESeq2/Figures/Zebrafish-PCA.pdf", pca_plot, width = 5.44, height = 3.20, units = "in")


# conduct DGEA ------------------------------------------------------------

#run DESeq2
dds <- DESeq(dds)

#plot dispersion estimates
plotDispEsts(dds)


# extract the results of the DGEA -----------------------------------------

#changes between ages
res_10vs4dpf <- results(dds, contrast = c("grp", "10dpf_CTRL", "4dpf_CTRL"), alpha = 0.05)
res_15vs4dpf <- results(dds, contrast = c("grp", "15dpf_CTRL", "4dpf_CTRL"), alpha = 0.05)
res_15vs10dpf <- results(dds, contrast = c("grp", "15dpf_CTRL", "10dpf_CTRL"), alpha = 0.05)

#changes between diets
res_10hfvs10ctrl <- results(dds, contrast = c("grp", "10dpf_HFD", "10dpf_CTRL"), alpha = 0.05)

#log2FC shrinkage
res_10vs4dpf <- lfcShrink(dds, type = "ashr", res = res_10vs4dpf)
res_15vs4dpf <- lfcShrink(dds, type = "ashr", res = res_15vs4dpf)
res_15vs10dpf <- lfcShrink(dds, type = "ashr", res = res_15vs10dpf)
res_10hfvs10ctrl <- lfcShrink(dds, type = "ashr", res = res_10hfvs10ctrl)

#save results as a data frame and generate logical column
res_10vs4dpf <- data.frame(res_10vs4dpf) %>% 
  mutate(threshold = (abs(log2FoldChange) > 1 & padj < 0.05))

res_15vs4dpf <- data.frame(res_15vs4dpf) %>% 
  mutate(threshold = (abs(log2FoldChange) > 1 & padj < 0.05))

res_15vs10dpf <- data.frame(res_15vs10dpf) %>% 
  mutate(threshold = (abs(log2FoldChange) > 1 & padj < 0.05))

res_10hfvs10ctrl <- data.frame(res_10hfvs10ctrl) %>% 
  mutate(threshold = (abs(log2FoldChange) > 1 & padj < 0.05))


# annotate the results tables ---------------------------------------------

res_10vs4dpf$Geneid <- rownames(res_10vs4dpf)
res_15vs4dpf$Geneid <- rownames(res_15vs4dpf)
res_15vs10dpf$Geneid <- rownames(res_15vs10dpf)
res_10hfvs10ctrl$Geneid <- rownames(res_10hfvs10ctrl)

#set ENSEMBL version
biomaRt::listEnsembl(version = 102)

ensembl <- biomaRt::useEnsembl(biomart = "genes")

biomaRt::searchDatasets(mart = ensembl, pattern = "drerio") #drerio_gene_ensembl

ensembl102 <- biomaRt::useEnsembl(biomart = "genes", 
                                  dataset = "drerio_gene_ensembl",
                                  version = 102)

#set the filter type and values
filterType <- "ensembl_gene_id"
filterValues <- unique(res_10vs4dpf$Geneid)

#set the list of attributes
attributeNames <- c("ensembl_gene_id", "external_gene_name", "description")

#run the query
annotation <- biomaRt::getBM(attributes = attributeNames, 
                             filters = filterType, 
                             values = filterValues, 
                             mart = ensembl102)

names(annotation) <- c("Geneid", 
                       "GeneName", 
                       "Description")

#annotate final tables
res_10vs4dpf <- res_10vs4dpf %>% 
  left_join(annotation, by = "Geneid")

res_15vs4dpf <- res_15vs4dpf %>% 
  left_join(annotation, by = "Geneid")

res_15vs10dpf <- res_15vs10dpf %>% 
  left_join(annotation, by = "Geneid")

res_10hfvs10ctrl <- res_10hfvs10ctrl %>% 
  left_join(annotation, by = "Geneid")

#rearrange tables
res_10vs4dpf <- res_10vs4dpf[, c(7:9, 1:6)]
res_15vs4dpf <- res_15vs4dpf[, c(7:9, 1:6)]
res_15vs10dpf <- res_15vs10dpf[, c(7:9, 1:6)]
res_10hfvs10ctrl <- res_10hfvs10ctrl[, c(7:9, 1:6)]

#save tables
#write.table(res_10vs4dpf, file = "D:/PhD thesis/My data/Zebrafish/Analyses/DESeq2/DGEA/Zebrafish DESeq2 DGEA 10 dpf vs 4 dpf.txt", quote = F, sep = "\t", row.names = F)
#write.table(res_15vs4dpf, file = "D:/PhD thesis/My data/Zebrafish/Analyses/DESeq2/DGEA/Zebrafish DESeq2 DGEA 15 dpf vs 4 dpf.txt", quote = F, sep = "\t", row.names = F)
#write.table(res_15vs10dpf, file = "D:/PhD thesis/My data/Zebrafish/Analyses/DESeq2/DGEA/Zebrafish DESeq2 DGEA 15 dpf vs 10 dpf.txt", quote = F, sep = "\t", row.names = F)
#write.table(res_10hfvs10ctrl, file = "D:/PhD thesis/My data/Zebrafish/Analyses/DESeq2/DGEA/Zebrafish DESeq2 DGEA HF 10 dpf vs CTRL 10 dpf.txt", quote = F, sep = "\t", row.names = F)


# identify DEGs -----------------------------------------------------------

#subset DEGs
res_10vs4dpf_sig <- subset(res_10vs4dpf, threshold == "TRUE") #5930
res_15vs4dpf_sig <- subset(res_15vs4dpf, threshold == "TRUE") #8047
res_15vs10dpf_sig <- subset(res_15vs10dpf, threshold == "TRUE") #2371
res_10hfvs10ctrl_sig <- subset(res_10hfvs10ctrl, threshold == "TRUE") #686

#generate heatmap of development-associated DEGs
sig_genes_dev <- unique(c(res_10vs4dpf_sig$Geneid, res_15vs4dpf_sig$Geneid, res_15vs10dpf_sig$Geneid)) #9809

sig_genes_dev_expr <- fpkm_values[rownames(fpkm_values) %in% sig_genes_dev, c(1:9)]

sig_genes_dev_expr <- as.data.frame(sig_genes_dev_expr)

sig_genes_dev_expr$ZC4 <- rowMeans(sig_genes_dev_expr[, c(1:3)])
sig_genes_dev_expr$ZC10 <- rowMeans(sig_genes_dev_expr[, c(4:6)])
sig_genes_dev_expr$ZC15 <- rowMeans(sig_genes_dev_expr[, c(7:9)])

sig_genes_dev_expr <- sig_genes_dev_expr[, c(10:12)]

#plot heatmap
pheatmap(sig_genes_dev_expr, 
         cluster_rows = T, 
         cluster_cols = F, 
         treeheight_row = F, 
         show_rownames = F, 
         scale = "row", 
         border_color = NA, 
         color = colorRampPalette(c("navy", "white", "red"))(50), 
         labels_col = c("4 dpf", "10 dpf", "15 dpf"), 
         clustering_method = "centroid", 
         angle_col = 0)

#generate volcano plots

#join tables
res_10vs4dpf$contrast <- "10 dpf vs 4 dpf"
res_15vs4dpf$contrast <- "15 dpf vs 4 dpf"
res_15vs10dpf$contrast <- "15 dpf vs 10 dpf"

res_dev_all <- do.call("rbind", list(res_10vs4dpf, res_15vs4dpf, res_15vs10dpf))

#age contrasts
deg_dev_vp <- ggplot(data = res_dev_all %>% arrange(threshold), aes(x = log2FoldChange, y = -log10(padj), color = threshold)) + 
  xlab("Log2FC") + 
  ylab("-Log10(padj)") + 
  geom_point(alpha = 0.7, size = 2) +
  scale_color_manual(values = c("grey75", "firebrick3")) + 
  facet_wrap(~factor(contrast, levels = c("10 dpf vs 4 dpf", "15 dpf vs 4 dpf", "15 dpf vs 10 dpf")), strip.position = "top", nrow = 1, ncol = 3) + 
  theme_bw() + 
  theme(panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(), 
        panel.background = element_blank(), 
        axis.line = element_blank(), 
        axis.title = element_text(size = rel(1.2), face = "bold"), 
        axis.text = element_text(size = rel(1.2)), 
        strip.background = element_blank(), 
        strip.placement = "outside", 
        strip.text.x = element_text(size = rel(1.5)), 
        panel.spacing.x = unit(10, "mm"))

#ggsave("D:/PhD thesis/My data/Zebrafish/Analyses/DESeq2/Figures/Zebrafish-age-contrasts-volcano-plots.pdf", deg_dev_vp, width = 11.5, height = 3.3, units = "in")

#diet contrast
deg_diet_vp <- ggplot(data = res_10hfvs10ctrl %>% arrange(threshold), aes(x = log2FoldChange, y = -log10(padj), color = threshold)) + 
  xlab("Log2FC") + 
  ylab("-Log10(padj)") + 
  geom_point(alpha = 0.7, size = 2) +
  scale_color_manual(values = c("grey75", "firebrick3")) + 
  theme_bw() + 
  theme(panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(), 
        panel.background = element_blank(), 
        axis.line = element_blank(), 
        axis.title = element_text(size = rel(1.2), face = "bold"), 
        axis.text = element_text(size = rel(1.2)))

#ggsave("D:/PhD thesis/My data/Zebrafish/Analyses/DESeq2/Figures/Zebrafish-diet-HFDvsCTRL-10dpf-volcano-plot.pdf", deg_diet_vp, width = 4.72, height = 3, units = "in")


# does HFD impairs developmental gene expression patterns? ----------------

Reduce(intersect, list(res_10vs4dpf_sig$Geneid, res_10hfvs10ctrl_sig$Geneid))
#539/686 (79%) DEGs associated with HFD exposure are genes that change during development

#extract the results for the contrast 10 dpf HFD vs 4 dpf CTRL
res_10hfvs4ctrl <- results(dds, contrast = c("grp", "10dpf_HFD", "4dpf_CTRL"), alpha = 0.05)

#log2FC shrinkage
res_10hfvs4ctrl <- lfcShrink(dds, type = "ashr", res = res_10hfvs4ctrl)

#save results as a data frame and generate logical column
res_10hfvs4ctrl <- data.frame(res_10hfvs4ctrl) %>% 
  mutate(threshold = (abs(log2FoldChange) > 1 & padj < 0.05))

#annotate the table
res_10hfvs4ctrl$Geneid <- rownames(res_10hfvs4ctrl)

res_10hfvs4ctrl <- res_10hfvs4ctrl %>% 
  left_join(annotation, by = "Geneid")

#rearrange table
res_10hfvs4ctrl <- res_10hfvs4ctrl[, c(7:9, 1:6)]

#write.table(res_10hfvs4ctrl, file = "D:/PhD thesis/My data/Zebrafish/Analyses/DESeq2/DGEA/Zebrafish DESeq2 DGEA HF 10 dpf vs 4 dpf.txt", quote = F, sep = "\t", row.names = F)

#identify DEGs
res_10hfvs4ctrl_sig <- subset(res_10hfvs4ctrl, threshold == "TRUE") #3884 DEGs

shared_dev_diet <- Reduce(intersect, list(res_10vs4dpf_sig$Geneid, res_10hfvs4ctrl_sig$Geneid)) #3321 DEGs shared

#generate scatteplot of gene expression changes during normal development and during exposure to HFD
comp_dev_diet <- annotation[, c(1, 2)]

comp_dev_diet$log2FC_ctrl <- res_10vs4dpf$log2FoldChange[match(comp_dev_diet$Geneid, res_10vs4dpf$Geneid)]
comp_dev_diet$log2FC_hfd <- res_10hfvs4ctrl$log2FoldChange[match(comp_dev_diet$Geneid, res_10hfvs4ctrl$Geneid)]

comp_dev_diet <- comp_dev_diet %>% 
  mutate(DEG = ifelse(Geneid %in% res_10vs4dpf_sig$Geneid, "1_CTRL only", "4_NS")) %>% 
  mutate(DEG = ifelse(Geneid %in% res_10hfvs4ctrl_sig$Geneid, "2_HFD only", DEG)) %>% 
  mutate(DEG = ifelse(Geneid %in% shared_dev_diet, "3_Common", DEG))

#write.table(comp_dev_diet, file = "D:/PhD thesis/My data/Zebrafish/Analyses/DESeq2/DGEA/Zebrafish comparison DEGs 10 dpf vs 4 dpf HFD exposure vs normal development.txt", quote = F, sep = "\t", row.names = F)

#plot
sp_hfdvsctrl_dev <- ggplot(data = comp_dev_diet %>% arrange(desc(DEG)), aes(x = log2FC_hfd, y = log2FC_ctrl, color = DEG)) + 
  xlab(expression(bold(atop("Log2FC", paste("Exposure to HFD"))))) + 
  ylab(expression(bold(atop("Log2FC", paste("Normal development"))))) + 
  geom_point(alpha = 0.5, size = 2) +
  scale_color_manual(values = c("darkorange3", "goldenrod2", "darkred", "grey75")) + 
  ylim(-10, 10) + 
  xlim(-10, 10) + 
  theme_bw() + 
  theme(panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(), 
        panel.background = element_blank(), 
        axis.line = element_blank(), 
        plot.title = element_text(size = rel(1.2), hjust = 0.5), 
        axis.title = element_text(size = rel(1.2), face = "bold"), 
        axis.text = element_text(size = rel(1.2)), 
        legend.key.size = unit(0.5, "cm"), 
        legend.text = element_text(size = rel(1))) + 
  geom_vline(xintercept = 0, linetype = "dashed") + 
  geom_hline(yintercept = 0, linetype = "dashed") + 
  ggtitle("10 dpf vs 4 dpf")

#ggsave("D:/PhD thesis/My data/Zebrafish/Analyses/DESeq2/Figures/Zebrafish-development-10dpfvs4dpf-HFDvsCTRL-scatterplot.pdf", sp_hfdvsctrl_dev, width = 5, height = 3.25, units = "in")

