#generate heatmaps for DEGs involved in developmental pathways


library(tidyverse)
library(pheatmap)
library(RColorBrewer)
library(KEGGREST)


#load DGEA
dgea_ZC10vsZC4 <- read.delim("D:/PhD thesis/My data/Zebrafish/Analyses/DESeq2/DGEA/Zebrafish DESeq2 DGEA 10 dpf vs 4 dpf.txt", header = TRUE, sep = "\t")
dgea_ZC15vsZC4 <- read.delim("D:/PhD thesis/My data/Zebrafish/Analyses/DESeq2/DGEA/Zebrafish DESeq2 DGEA 15 dpf vs 4 dpf.txt", header = TRUE, sep = "\t")


#subset differentially expressed genes
deg_ZC10vsZC4 <- subset(dgea_ZC10vsZC4, abs(log2FoldChange) > 1 & padj < 0.05) #5930 DEGs
deg_ZC15vsZC4 <- subset(dgea_ZC15vsZC4, abs(log2FoldChange) > 1 & padj < 0.05) #8047 DEGs


#table containing all DEGs
deg_all <- data.frame(Geneid = unique(c(deg_ZC10vsZC4$Geneid, 
                                        deg_ZC15vsZC4$Geneid))) #9485 DEGs


#add LogFC values
deg_all$ZC10vsZC4 <- dgea_ZC10vsZC4$log2FoldChange[match(deg_all$Geneid, dgea_ZC10vsZC4$Geneid)]
deg_all$ZC15vsZC4 <- dgea_ZC15vsZC4$log2FoldChange[match(deg_all$Geneid, dgea_ZC15vsZC4$Geneid)]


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

deg_shh <- deg_all[deg_all$Entrezid %in% shh$gene, ] #23 DEGs

plot_shh <- pheatmap(deg_shh[, c(2, 3)], 
                     cluster_rows = T, 
                     cluster_cols = F, 
                     treeheight_row = F, 
                     show_rownames = T, 
                     scale = "none", 
                     border_color = NA, 
                     clustering_method = "centroid", 
                     angle_col = 0, 
                     labels_row = deg_shh$Geneid)


#Notch signaling pathway - Danio rerio (zebrafish), dre04330
notch <- pathway[pathway$ID == "path:dre04330", ] #83 genes

deg_notch <- deg_all[deg_all$Entrezid %in% notch$gene, ] #22 DEGs

plot_notch <- pheatmap(deg_notch[, c(2, 3)], 
                       cluster_rows = T, 
                       cluster_cols = F, 
                       treeheight_row = F, 
                       show_rownames = T, 
                       scale = "none", 
                       border_color = NA, 
                       clustering_method = "centroid", 
                       angle_col = 0, 
                       labels_row = deg_notch$Geneid)


#Wnt signaling pathway - Danio rerio (zebrafish), dre04310
wnt <- pathway[pathway$ID == "path:dre04310", ] #230 genes

deg_wnt <- deg_all[deg_all$Entrezid %in% wnt$gene, ] #69 DEGs

plot_wnt <- pheatmap(deg_wnt[, c(2, 3)], 
                     cluster_rows = T, 
                     cluster_cols = F, 
                     treeheight_row = F, 
                     show_rownames = T, 
                     scale = "none", 
                     border_color = NA, 
                     clustering_method = "centroid", 
                     angle_col = 0, 
                     labels_row = deg_wnt$Geneid)


#TGF-beta signaling pathway - Danio rerio (zebrafish), dre04350
tgf <- pathway[pathway$ID == "path:dre04350", ] #153 genes

deg_tgf <- deg_all[deg_all$Entrezid %in% tgf$gene, ] #47 DEGs

plot_tgf <- pheatmap(deg_tgf[, c(2, 3)], 
                     cluster_rows = T, 
                     cluster_cols = F, 
                     treeheight_row = F, 
                     show_rownames = T, 
                     scale = "none", 
                     border_color = NA, 
                     clustering_method = "centroid", 
                     angle_col = 0, 
                     labels_row = deg_tgf$Geneid)


#generate heatmap of all development-associated DEGs

#vector for ordering
order_shh <- plot_shh$gtable$grobs[[3]]$label

order_notch <- plot_notch$gtable$grobs[[3]]$label

order_wnt <- plot_wnt$gtable$grobs[[3]]$label

order_tgf <- plot_tgf$gtable$grobs[[3]]$label


#order DEGs
deg_shh <- deg_shh[match(order_shh, deg_shh$Geneid), ]

deg_notch <- deg_notch[match(order_notch, deg_notch$Geneid), ]

deg_wnt <- deg_wnt[match(order_wnt, deg_wnt$Geneid), ]

deg_tgf <- deg_tgf[match(order_tgf, deg_tgf$Geneid), ]


#final list of DEGs for heatmap
deg_development <- do.call("rbind", list(deg_shh, 
                                         deg_notch, 
                                         deg_wnt, 
                                         deg_tgf))


#define color palette
paletteLength <- 50
my_colors <- rev(colorRampPalette(brewer.pal(9, "RdBu"))(paletteLength))


#define breaks
my_breaks <- c(seq(min(deg_development[, c(2, 3)]), 0, length.out=ceiling(paletteLength/2) + 1), 
               seq(max(deg_development[, c(2, 3)])/paletteLength, max(deg_development[, c(2, 3)]), length.out=floor(paletteLength/2)))


#final heatmap
pheatmap(deg_development[, c(2, 3)], 
         cluster_rows = F, 
         cluster_cols = F, 
         treeheight_row = F, 
         show_rownames = T, 
         scale = "none", 
         border_color = NA, 
         color = my_colors, 
         angle_col = 0, 
         labels_row = deg_development$GeneName, 
         breaks = my_breaks)

