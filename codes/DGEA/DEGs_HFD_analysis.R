#analysis of DEGs
#zebrafish HFD data


library(tidyverse)
library(pheatmap)
library(RColorBrewer)
library(VennDiagram)


#load DGEA
deg_ZC10vsZC4 <- read.delim("D:/PhD thesis/My data/Zebrafish/Analyses/DESeq2/DGEA/Zebrafish DESeq2 DGEA 10 dpf vs 4 dpf.txt", header = TRUE, sep = "\t")
deg_ZHF10vsZC4 <- read.delim("D:/PhD thesis/My data/Zebrafish/Analyses/DESeq2/DGEA/Zebrafish DESeq2 DGEA HF 10 dpf vs 4 dpf.txt", header = TRUE, sep = "\t")
deg_ZHF10vsZC10 <- read.delim("D:/PhD thesis/My data/Zebrafish/Analyses/DESeq2/DGEA/Zebrafish DESeq2 DGEA HF 10 dpf vs CTRL 10 dpf.txt", header = TRUE, sep = "\t")


#generate heatmap of DEGs

#load FPKM values
fpkm <- read.delim("D:/PhD thesis/My data/Zebrafish/Analyses/DESeq2/FPKM/Zebrafish-FPKM-values-all-genes.txt", header = TRUE, sep = "\t")

#calculate mean FPKM values per group

#ZC4
fpkm$ZC4 <- rowMeans(fpkm[, c(2:4)])

#ZC10
fpkm$ZC10 <- rowMeans(fpkm[, c(5:7)])

#ZHF10
fpkm$ZHF10 <- rowMeans(fpkm[, c(11:13)])


#subset differentially expressed genes
deg_ZC10vsZC4 <- subset(deg_ZC10vsZC4, abs(log2FoldChange) > 1 & padj < 0.05) #5930 DEGs
deg_ZHF10vsZC4 <- subset(deg_ZHF10vsZC4, abs(log2FoldChange) > 1 & padj < 0.05) #3884 DEGs
deg_ZHF10vsZC10 <- subset(deg_ZHF10vsZC10, abs(log2FoldChange) > 1 & padj < 0.05) #686 DEGs


#final table for heatmap
deg_all <- data.frame(Geneid = unique(c(deg_ZC10vsZC4$Geneid, 
                                        deg_ZHF10vsZC4$Geneid, 
                                        deg_ZHF10vsZC10$Geneid))) #6562 DEGs


#add FPKM values
deg_all$ZC4 <- fpkm$ZC4[match(deg_all$Geneid, fpkm$Geneid)]
deg_all$ZC10 <- fpkm$ZC10[match(deg_all$Geneid, fpkm$Geneid)]
deg_all$ZHF10 <- fpkm$ZHF10[match(deg_all$Geneid, fpkm$Geneid)]


#generate heatmap
my_colors <- rev(colorRampPalette(brewer.pal(9, "RdBu"))(50))

pheatmap(deg_all[, c(2:4)], 
         cluster_rows = T, 
         cluster_cols = F, 
         treeheight_row = F, 
         show_rownames = F, 
         scale = "row", 
         border_color = NA, 
         color = my_colors, 
         clustering_method = "centroid", 
         angle_col = 0)


#venn diagram

#list for venn diagram
degs <- list(ZC10vsZC4 = deg_ZC10vsZC4$Geneid, 
             ZHF10vsZC4 = deg_ZHF10vsZC4$Geneid, 
             ZHF10vsZC10 = deg_ZHF10vsZC10$Geneid)


#generate diagram

#png
#venn.diagram(x = degs, 
#             filename = "D:/PhD thesis/My data/Zebrafish/Paper/DGEA/Figures/Venn diagram HF DEGs/Zebrafish-Venn-diagram-HF-DEGs.png", 
#             output = T)


#draw venn diagram to export it in pdf
venn <- venn.diagram(x = degs, 
                     filename = NULL)

grid.draw(venn)


#retrieve intersections
overlap <- calculate.overlap(x = degs)

only_ZC10vsZC4 <- overlap$a1
only_ZHF10vsZC4 <- overlap$a3
only_ZHF10vsZC10 <- overlap$a7

intersection_ZHF10vsZC4.ZC10vsZC4 <- overlap$a2
intersection_ZHF10vsZC4.ZHF10vsZC10 <- overlap$a6
intersection_ZHF10vsZC10.ZC10vsZC4 <- overlap$a4

all <- overlap$a5


#final table
max_length <- 3018 #maximum value in the Venn diagram

overlap_df <- data.frame(only.ZC10vsZC4 = c(only_ZC10vsZC4, rep(NA, max_length - length(only_ZC10vsZC4))), 
                         only.ZHF10vsZC4 = c(only_ZHF10vsZC4, rep(NA, max_length - length(only_ZHF10vsZC4))), 
                         only.ZFH10vsZC10 = c(only_ZHF10vsZC10, rep(NA, max_length - length(only_ZHF10vsZC10))), 
                         ZHF10vsZC4.ZC10vsZC4 = c(intersection_ZHF10vsZC4.ZC10vsZC4, rep(NA, max_length - length(intersection_ZHF10vsZC4.ZC10vsZC4))), 
                         ZHF10vsZC4.ZHF10vsZC10 = c(intersection_ZHF10vsZC4.ZHF10vsZC10, rep(NA, max_length - length(intersection_ZHF10vsZC4.ZHF10vsZC10))), 
                         ZHF10vsZC10.ZC10vsZC4 = c(intersection_ZHF10vsZC10.ZC10vsZC4, rep(NA, max_length - length(intersection_ZHF10vsZC10.ZC10vsZC4))), 
                         all = c(all, rep(NA, max_length - length(all))))

names(overlap_df) <- c("only.10CTRLvs4", 
                       "only.10HFvs4", 
                       "only.10HFvs10CTRL", 
                       "10HFvs4-10CTRLvs4", 
                       "10HFvs4-10HFvs10CTRL", 
                       "10HFvs10CTRL-10CTRLvs4", 
                       "intersection.all")


#save table
#write.table(overlap_df, file = "D:/PhD thesis/My data/Zebrafish/Paper/DGEA/Figures/Venn diagram HF DEGs/Zebrafish-HF-DEGs-Venn-diagram-intersections.txt", quote = F, sep = "\t", row.names = F, na = "")











