#generate heatmap of the DEGs identified during zebrafish development
#Fig S2A


library(tidyverse)
library(pheatmap)
library(RColorBrewer)
library(KEGGREST)


#load DGEA
deg_ZC10vsZC4 <- read.delim("D:/PhD thesis/My data/Zebrafish/Analyses/DESeq2/DGEA/Zebrafish DESeq2 DGEA 10 dpf vs 4 dpf.txt", header = TRUE, sep = "\t")
deg_ZC15vsZC4 <- read.delim("D:/PhD thesis/My data/Zebrafish/Analyses/DESeq2/DGEA/Zebrafish DESeq2 DGEA 15 dpf vs 4 dpf.txt", header = TRUE, sep = "\t")
deg_ZC15vsZC10 <- read.delim("D:/PhD thesis/My data/Zebrafish/Analyses/DESeq2/DGEA/Zebrafish DESeq2 DGEA 15 dpf vs 10 dpf.txt", header = TRUE, sep = "\t")


#generate heatmap of DEGs

#load FPKM values
fpkm <- read.delim("D:/PhD thesis/My data/Zebrafish/Analyses/DESeq2/FPKM/Zebrafish-FPKM-values-all-genes.txt", header = TRUE, sep = "\t")

#calculate mean FPKM values per group

#ZC4
fpkm$ZC4 <- rowMeans(fpkm[, c(2:4)])

#ZC10
fpkm$ZC10 <- rowMeans(fpkm[, c(5:7)])

#ZC15
fpkm$ZC15 <- rowMeans(fpkm[, c(8:10)])


#subset differentially expressed genes
deg_ZC10vsZC4 <- subset(deg_ZC10vsZC4, abs(log2FoldChange) > 1 & padj < 0.05) #5930 DEGs
deg_ZC15vsZC4 <- subset(deg_ZC15vsZC4, abs(log2FoldChange) > 1 & padj < 0.05) #8047 DEGs
deg_ZC15vsZC10 <- subset(deg_ZC15vsZC10, abs(log2FoldChange) > 1 & padj < 0.05) #2371 DEGs


#final table for heatmap
deg_all <- data.frame(Geneid = unique(c(deg_ZC10vsZC4$Geneid, 
                                        deg_ZC15vsZC4$Geneid, 
                                        deg_ZC15vsZC10$Geneid))) #9809 DEGs


#add FPKM values
deg_all$ZC4 <- fpkm$ZC4[match(deg_all$Geneid, fpkm$Geneid)]
deg_all$ZC10 <- fpkm$ZC10[match(deg_all$Geneid, fpkm$Geneid)]
deg_all$ZC15 <- fpkm$ZC15[match(deg_all$Geneid, fpkm$Geneid)]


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


#generate heatmaps of genes involved in developmental pathways
#Fig S2E


#get a list of all the KEGG pathways for zebrafish
keggAll <- keggList("pathway", "dre") %>% 
  as.data.frame()

#Hedgehog signaling pathway - Danio rerio (zebrafish), dre04340
#Notch signaling pathway - Danio rerio (zebrafish), dre04330
#Wnt signaling pathway - Danio rerio (zebrafish), dre04310
#TGF-beta signaling pathway - Danio rerio (zebrafish), dre04350


#retrieve all the genes associated with each KEGG pathway
pathway <- keggLink("pathway", "dre") %>% 
  data.frame(ID = ., gene = sub("dre:", "", names(.)))


#obtain ENTREZ IDs

#set ENSEMBL version
biomaRt::listEnsembl(version = 102)

ensembl <- biomaRt::useEnsembl(biomart = "genes")

biomaRt::searchDatasets(mart = ensembl, pattern = "drerio") #drerio_gene_ensembl

ensembl102 <- biomaRt::useEnsembl(biomart = "genes", 
                                  dataset = "drerio_gene_ensembl",
                                  version = 102)

#set the filter type and values
filterType <- "ensembl_gene_id"
filterValues <- unique(deg_all$Geneid)

#set the list of attributes
attributeNames <- c("ensembl_gene_id", "external_gene_name", "entrezgene_id")

#run the query
annotation <- biomaRt::getBM(attributes = attributeNames, 
                             filters = filterType, 
                             values = filterValues, 
                             mart = ensembl102)


#remove NAs
annotation <- annotation[!is.na(annotation$entrezgene_id), ]


#check for duplicates
sum(duplicated(annotation$entrezgene_id)) #15 duplicates


#remove duplicates
annotation <- annotation[!duplicated(annotation$entrezgene_id), ]


#add gene names and entrez ids to the main heatmap table
deg_all$GeneName <- annotation$external_gene_name[match(deg_all$Geneid, annotation$ensembl_gene_id)]

deg_all$Entrezid <- annotation$entrezgene_id[match(deg_all$Geneid, annotation$ensembl_gene_id)]


#generate heatmaps for developmental pathways

#Hedgehog signaling pathway - Danio rerio (zebrafish), dre04340
shh <- pathway[pathway$ID == "path:dre04340", ] #69 genes

deg_shh <- deg_all[deg_all$Entrezid %in% shh$gene, ] #24 DEGs

plot_shh <- pheatmap(deg_shh[, c(2:4)], 
                     cluster_rows = T, 
                     cluster_cols = F, 
                     treeheight_row = F, 
                     show_rownames = T, 
                     scale = "row", 
                     border_color = NA, 
                     color = my_colors, 
                     clustering_method = "centroid", 
                     angle_col = 0, 
                     labels_row = deg_shh$GeneName)


#Notch signaling pathway - Danio rerio (zebrafish), dre04330
notch <- pathway[pathway$ID == "path:dre04330", ] #83 genes

deg_notch <- deg_all[deg_all$Entrezid %in% notch$gene, ] #23 DEGs

plot_notch <- pheatmap(deg_notch[, c(2:4)], 
                       cluster_rows = T, 
                       cluster_cols = F, 
                       treeheight_row = F, 
                       show_rownames = T, 
                       scale = "row", 
                       border_color = NA, 
                       color = my_colors, 
                       clustering_method = "centroid", 
                       angle_col = 0, 
                       labels_row = deg_notch$GeneName)


#Wnt signaling pathway - Danio rerio (zebrafish), dre04310
wnt <- pathway[pathway$ID == "path:dre04310", ] #230 genes

deg_wnt <- deg_all[deg_all$Entrezid %in% wnt$gene, ] #70 DEGs

plot_wnt <- pheatmap(deg_wnt[, c(2:4)], 
                     cluster_rows = T, 
                     cluster_cols = F, 
                     treeheight_row = F, 
                     show_rownames = T, 
                     scale = "row", 
                     border_color = NA, 
                     color = my_colors, 
                     clustering_method = "centroid", 
                     angle_col = 0, 
                     labels_row = deg_wnt$GeneName)


#TGF-beta signaling pathway - Danio rerio (zebrafish), dre04350
tgf <- pathway[pathway$ID == "path:dre04350", ] #153 genes

deg_tgf <- deg_all[deg_all$Entrezid %in% tgf$gene, ] #48 DEGs

plot_tgf <- pheatmap(deg_tgf[, c(2:4)], 
                     cluster_rows = T, 
                     cluster_cols = F, 
                     treeheight_row = F, 
                     show_rownames = T, 
                     scale = "row", 
                     border_color = NA, 
                     color = my_colors, 
                     clustering_method = "centroid", 
                     angle_col = 0, 
                     labels_row = deg_tgf$GeneName)


#generate heatmap of all development-associated DEGs

#vector for ordering
order_shh <- plot_shh$gtable$grobs[[3]]$label

order_notch <- plot_notch$gtable$grobs[[3]]$label

order_wnt <- plot_wnt$gtable$grobs[[3]]$label

order_tgf <- plot_tgf$gtable$grobs[[3]]$label


#order DEGs
deg_shh <- deg_shh[match(order_shh, deg_shh$GeneName), ]

deg_notch <- deg_notch[match(order_notch, deg_notch$GeneName), ]

deg_wnt <- deg_wnt[match(order_wnt, deg_wnt$GeneName), ]

deg_tgf <- deg_tgf[match(order_tgf, deg_tgf$GeneName), ]


#final list of DEGs for heatmap
deg_development <- do.call("rbind", list(deg_shh, 
                                         deg_notch, 
                                         deg_wnt, 
                                         deg_tgf))


#final heatmap
pheatmap(deg_development[, c(2:4)], 
         cluster_rows = F, 
         cluster_cols = F, 
         treeheight_row = F, 
         show_rownames = T, 
         scale = "row", 
         border_color = NA, 
         color = my_colors, 
         angle_col = 0, 
         labels_row = deg_development$GeneName)

