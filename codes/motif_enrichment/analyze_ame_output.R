#analyze AME output
#100 bp around splice sites and full intron length


library(tidyverse)
library(pheatmap)
library(RColorBrewer)
library(data.table)


#load data


#AME output

ame_ZC10vsZC4_full <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/motif_enrichment/ame_myData_zebrafish_RNA_alphabet/full intron length/ame/full_intron_length/output/ZC10vsZC4_DiffIR_fullIntronLength/ame.tsv", 
                                 header = T, 
                                 sep = "\t")


ame_ZC10vsZC4_5SS <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/motif_enrichment/ame_myData_zebrafish_RNA_alphabet/100bp around SS/ame/splice_sites/output/ZC10vsZC4_DiffIR_5SS/ame.tsv", 
                                header = T, 
                                sep = "\t")


ame_ZC10vsZC4_3SS <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/motif_enrichment/ame_myData_zebrafish_RNA_alphabet/100bp around SS/ame/splice_sites/output/ZC10vsZC4_DiffIR_3SS/ame.tsv", 
                                header = T, 
                                sep = "\t")


ame_ZC15vsZC4_full <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/motif_enrichment/ame_myData_zebrafish_RNA_alphabet/full intron length/ame/full_intron_length/output/ZC15vsZC4_DiffIR_fullIntronLength/ame.tsv", 
                                 header = T, 
                                 sep = "\t")


ame_ZC15vsZC4_5SS <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/motif_enrichment/ame_myData_zebrafish_RNA_alphabet/100bp around SS/ame/splice_sites/output/ZC15vsZC4_DiffIR_5SS/ame.tsv", 
                                header = T, 
                                sep = "\t")


ame_ZC15vsZC4_3SS <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/motif_enrichment/ame_myData_zebrafish_RNA_alphabet/100bp around SS/ame/splice_sites/output/ZC15vsZC4_DiffIR_3SS/ame.tsv", 
                                header = T, 
                                sep = "\t")


ame_ZHF10vsZC4_full <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/motif_enrichment/ame_myData_zebrafish_RNA_alphabet/full intron length/ame/full_intron_length/output/ZHF10vsZC4_DiffIR_fullIntronLength/ame.tsv", 
                                  header = T, 
                                  sep = "\t")


ame_ZHF10vsZC4_5SS <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/motif_enrichment/ame_myData_zebrafish_RNA_alphabet/100bp around SS/ame/splice_sites/output/ZHF10vsZC4_DiffIR_5SS/ame.tsv", 
                                 header = T, 
                                 sep = "\t")


ame_ZHF10vsZC4_3SS <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/motif_enrichment/ame_myData_zebrafish_RNA_alphabet/100bp around SS/ame/splice_sites/output/ZHF10vsZC4_DiffIR_3SS/ame.tsv", 
                                 header = T, 
                                 sep = "\t")


ame_ZHF10vsZC10_full <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/motif_enrichment/ame_myData_zebrafish_RNA_alphabet/full intron length/ame/full_intron_length/output/ZHF10vsZC10_DiffIR_fullIntronLength/ame.tsv", 
                                   header = T, 
                                   sep = "\t")


ame_ZHF10vsZC10_5SS <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/motif_enrichment/ame_myData_zebrafish_RNA_alphabet/100bp around SS/ame/splice_sites/output/ZHF10vsZC10_DiffIR_5SS/ame.tsv", 
                                  header = T, 
                                  sep = "\t")


ame_ZHF10vsZC10_3SS <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/motif_enrichment/ame_myData_zebrafish_RNA_alphabet/100bp around SS/ame/splice_sites/output/ZHF10vsZC10_DiffIR_3SS/ame.tsv", 
                                  header = T, 
                                  sep = "\t")


#DGEA data

dgea_ZC10vsZC4 <- read.delim("D:/PhD thesis/My data/Zebrafish/Analyses/DESeq2/DGEA/Zebrafish DESeq2 DGEA 10 dpf vs 4 dpf.txt", 
                             header = T, 
                             sep = "\t")


dgea_ZC15vsZC4 <- read.delim("D:/PhD thesis/My data/Zebrafish/Analyses/DESeq2/DGEA/Zebrafish DESeq2 DGEA 15 dpf vs 4 dpf.txt", 
                             header = T, 
                             sep = "\t")

dgea_ZHF10vsZC4 <- read.delim("D:/PhD thesis/My data/Zebrafish/Analyses/DESeq2/DGEA/Zebrafish DESeq2 DGEA HF 10 dpf vs 4 dpf.txt", 
                              header = T, 
                              sep = "\t")


dgea_ZHF10vsZC10 <- read.delim("D:/PhD thesis/My data/Zebrafish/Analyses/DESeq2/DGEA/Zebrafish DESeq2 DGEA HF 10 dpf vs CTRL 10 dpf.txt", 
                               header = T, 
                               sep = "\t")


#remove rows containing information about the tool and keep only significantly enriched RBMs

ame_objs <- ls(pattern = "^ame_")


for (obj in ame_objs) {
  
  tmp <- get(obj)
  
  tmp <- tmp[tmp$motif_ID != "", ]
  
  assign(obj, tmp)
  
  tmp_sig <- tmp[tmp$adj_p.value < 0.05, ]
  assign(paste0(obj, "_sig"), tmp_sig)

}


#create enrichment matrix for heatmap

motifs_sig <- do.call("rbind", list(ame_ZC10vsZC4_5SS_sig[, c(3:5)], 
                                    ame_ZC15vsZC4_5SS_sig[, c(3:5)], 
                                    ame_ZHF10vsZC4_5SS_sig[, c(3:5)], 
                                    ame_ZHF10vsZC10_5SS_sig[, c(3:5)], 
                                    ame_ZC10vsZC4_full_sig[, c(3:5)], 
                                    ame_ZC15vsZC4_full_sig[, c(3:5)], 
                                    ame_ZHF10vsZC4_full_sig[, c(3:5)], 
                                    ame_ZHF10vsZC10_full_sig[, c(3:5)], 
                                    ame_ZC10vsZC4_3SS_sig[, c(3:5)], 
                                    ame_ZC15vsZC4_3SS_sig[, c(3:5)], 
                                    ame_ZHF10vsZC4_3SS_sig[, c(3:5)], 
                                    ame_ZHF10vsZC10_3SS_sig[, c(3:5)])) %>% 
  distinct() %>% 
  left_join(ame_ZC10vsZC4_5SS_sig[, c(3:5, 7)], by = c("motif_ID", 
                                                       "motif_alt_ID", 
                                                       "consensus")) %>% 
  rename(ZC10vsZC4_5SS = adj_p.value) %>% 
  left_join(ame_ZC15vsZC4_5SS_sig[, c(3:5, 7)], by = c("motif_ID", 
                                                       "motif_alt_ID", 
                                                       "consensus")) %>% 
  rename(ZC15vsZC4_5SS = adj_p.value) %>% 
  left_join(ame_ZHF10vsZC4_5SS_sig[, c(3:5, 7)], by = c("motif_ID", 
                                                        "motif_alt_ID", 
                                                        "consensus")) %>% 
  rename(ZHF10vsZC4_5SS = adj_p.value) %>% 
  left_join(ame_ZHF10vsZC10_5SS_sig[, c(3:5, 7)], by = c("motif_ID", 
                                                         "motif_alt_ID", 
                                                         "consensus")) %>% 
  rename(ZHF10vsZC10_5SS = adj_p.value) %>% 
  left_join(ame_ZC10vsZC4_full_sig[, c(3:5, 7)], by = c("motif_ID", 
                                                        "motif_alt_ID", 
                                                        "consensus")) %>% 
  rename(ZC10vsZC4_full = adj_p.value) %>% 
  left_join(ame_ZC15vsZC4_full_sig[, c(3:5, 7)], by = c("motif_ID", 
                                                        "motif_alt_ID", 
                                                        "consensus")) %>% 
  rename(ZC15vsZC4_full = adj_p.value) %>% 
  left_join(ame_ZHF10vsZC4_full_sig[, c(3:5, 7)], by = c("motif_ID", 
                                                         "motif_alt_ID", 
                                                         "consensus")) %>% 
  rename(ZHF10vsZC4_full = adj_p.value) %>% 
  left_join(ame_ZHF10vsZC10_full_sig[, c(3:5, 7)], by = c("motif_ID", 
                                                          "motif_alt_ID", 
                                                          "consensus")) %>% 
  rename(ZHF10vsZC10_full = adj_p.value) %>% 
  left_join(ame_ZC10vsZC4_3SS_sig[, c(3:5, 7)], by = c("motif_ID", 
                                                       "motif_alt_ID", 
                                                       "consensus")) %>% 
  rename(ZC10vsZC4_3SS = adj_p.value) %>% 
  left_join(ame_ZC15vsZC4_3SS_sig[, c(3:5, 7)], by = c("motif_ID", 
                                                       "motif_alt_ID", 
                                                       "consensus")) %>% 
  rename(ZC15vsZC4_3SS = adj_p.value) %>% 
  left_join(ame_ZHF10vsZC4_3SS_sig[, c(3:5, 7)], by = c("motif_ID", 
                                                        "motif_alt_ID", 
                                                        "consensus")) %>% 
  rename(ZHF10vsZC4_3SS = adj_p.value) %>% 
  left_join(ame_ZHF10vsZC10_3SS_sig[, c(3:5, 7)], by = c("motif_ID", 
                                                         "motif_alt_ID", 
                                                         "consensus")) %>% 
  rename(ZHF10vsZC10_3SS = adj_p.value)


#replace all NAs with 1

motifs_sig[is.na(motifs_sig)] <- 1


#create a column containing gene symbols

motifs_sig <- motifs_sig %>%
  mutate(gene_name = ifelse(grepl("^\\(", motif_alt_ID),
                            sub("^\\(([^)]*)\\).*$", "\\1", motif_alt_ID),
                            motif_alt_ID))


#add suffixes to duplicated genes (multiple RBMs)

motifs_sig <- motifs_sig %>%
  group_by(gene_name) %>%
  mutate(gene_name_heatmap = if (n() == 1) gene_name else paste0(gene_name, "_", row_number())) %>%
  ungroup()


#apply -log10 to the enrichment values

motifs_sig <- motifs_sig %>% 
  mutate(across(where(is.numeric), ~ -log10(.)))


#work with DGEA data


#base for DGEA matrix

dgea_final <- motifs_sig[, c(1:3, 16, 17)]


#add Log2FC values

#the following code will add the Log2FC values based on the RBP name in the AME output
#RBPs without assigned Log2FC values will be converted to lowercase
#RBPs without Log2FC values after the aforementioned steps will be manually checked


#adding Log2FC values based on the names in the AME output

dgea_final <- dgea_final %>% 
  left_join(dgea_ZC10vsZC4 %>% 
              select(GeneName, log2FoldChange), 
            by = c("gene_name" = "GeneName")) %>% 
  rename(ZC10vsZC4 = log2FoldChange) %>% 
  left_join(dgea_ZC15vsZC4 %>% 
              select(GeneName, log2FoldChange), 
            by = c("gene_name" = "GeneName")) %>% 
  rename(ZC15vsZC4 = log2FoldChange) %>% 
  left_join(dgea_ZHF10vsZC4 %>% 
              select(GeneName, log2FoldChange), 
            by = c("gene_name" = "GeneName")) %>% 
  rename(ZHF10vsZC4 = log2FoldChange) %>% 
  left_join(dgea_ZHF10vsZC10 %>% 
              select(GeneName, log2FoldChange), 
            by = c("gene_name" = "GeneName")) %>% 
  rename(ZHF10vsZC10 = log2FoldChange)


#checking for lowercase coincidence

dgea_final <- dgea_final %>% 
  mutate(gene_name_lower = tolower(gene_name)) %>% 
  left_join(dgea_ZC10vsZC4 %>% 
              select(GeneName, log2FoldChange), 
            by = c("gene_name_lower" = "GeneName")) %>% 
  mutate(ZC10vsZC4 = coalesce(ZC10vsZC4, log2FoldChange)) %>% 
  select(-log2FoldChange) %>% 
  left_join(dgea_ZC15vsZC4 %>% 
              select(GeneName, log2FoldChange), 
            by = c("gene_name_lower" = "GeneName")) %>% 
  mutate(ZC15vsZC4 = coalesce(ZC15vsZC4, log2FoldChange)) %>% 
  select(-log2FoldChange) %>% 
  left_join(dgea_ZHF10vsZC4 %>% 
              select(GeneName, log2FoldChange), 
            by = c("gene_name_lower" = "GeneName")) %>% 
  mutate(ZHF10vsZC4 = coalesce(ZHF10vsZC4, log2FoldChange)) %>% 
  select(-log2FoldChange) %>% 
  left_join(dgea_ZHF10vsZC10 %>% 
              select(GeneName, log2FoldChange), 
            by = c("gene_name_lower" = "GeneName")) %>% 
  mutate(ZHF10vsZC10 = coalesce(ZHF10vsZC10, log2FoldChange)) %>% 
  select(-log2FoldChange, -gene_name_lower)


#check genes with no Log2FC assigned

dgea_noLog2FC <- dgea_final[is.na(dgea_final$ZC10vsZC4), ]

#SRSF2 has two paralogs
#ENSDARG00000058818 is rbm38
#celf5 has two paralogs
#ENSDARG00000076682, deprecated
#CPEB4 has two paralogs
#ENSDARG00000075681, deprecated
#ROD1 is ptbp3
#RBMS2 has two paralogs
#zgc:63566 is cnot4b
#hnrpl is hnrnpl
#ENSDARG00000078082 is deprecated
#ENSDARG00000075681 is deprecated
#ENSDARG00000011704 is deprecated


#add missing Log2FC values


#remove deprecated genes, keep ENSDARG00000058818 and rename it for rbm38
#rename zgc:63566 for cnot4b
#rename hnrpl for hnrnpl
#rename ROD1 for ptbp3


#removing deprecated genes and renaming RBPs to ENSEMBL gene symbols

dgea_final <- dgea_final %>% 
  filter(!grepl("^ENSDAR", gene_name) | gene_name == "ENSDARG00000058818") %>% 
  mutate(gene_name = ifelse(gene_name == "ENSDARG00000058818", "rbm38", gene_name), 
         gene_name_heatmap = ifelse(gene_name_heatmap == "ENSDARG00000058818", "rbm38", gene_name_heatmap), 
         gene_name = ifelse(gene_name == "zgc:63566", "cnot4b", gene_name), 
         gene_name_heatmap = ifelse(gene_name_heatmap == "zgc:63566", "cnot4b", gene_name_heatmap), 
         gene_name = ifelse(gene_name == "hnrpl", "hnrnpl", gene_name), 
         gene_name_heatmap = ifelse(gene_name_heatmap == "hnrpl", "hnrnpl", gene_name_heatmap), 
         gene_name = ifelse(gene_name == "ROD1", "ptbp3", gene_name))


#add Log2FC values

dgea_final <- dgea_final %>% 
  left_join(dgea_ZC10vsZC4 %>% 
              select(GeneName, log2FoldChange), 
            by = c("gene_name" = "GeneName")) %>% 
  mutate(ZC10vsZC4 = coalesce(ZC10vsZC4, log2FoldChange)) %>% 
  select(-log2FoldChange) %>% 
  left_join(dgea_ZC15vsZC4 %>% 
              select(GeneName, log2FoldChange), 
            by = c("gene_name" = "GeneName")) %>% 
  mutate(ZC15vsZC4 = coalesce(ZC15vsZC4, log2FoldChange)) %>% 
  select(-log2FoldChange) %>% 
  left_join(dgea_ZHF10vsZC4 %>% 
              select(GeneName, log2FoldChange), 
            by = c("gene_name" = "GeneName")) %>% 
  mutate(ZHF10vsZC4 = coalesce(ZHF10vsZC4, log2FoldChange)) %>% 
  select(-log2FoldChange) %>% 
  left_join(dgea_ZHF10vsZC10 %>% 
              select(GeneName, log2FoldChange), 
            by = c("gene_name" = "GeneName")) %>% 
  mutate(ZHF10vsZC10 = coalesce(ZHF10vsZC10, log2FoldChange)) %>% 
  select(-log2FoldChange)


#work with paralogs


#table containing paralogs for each RBP

paralogs <- data.frame(RBP = c(rep("celf5", 2), 
                               rep("CPEB4", 2), 
                               rep("SRSF2", 2), 
                               rep("RBMS2", 2)), 
                       zebrafish_paralogs = c("celf5a", "celf5b", 
                                              "cpeb4a", "cpeb4b", 
                                              "srsf2a", "srsf2b", 
                                              "rbms2a", "rbms2b"))


#add Log2FC values only for the 10vs4 dpf contrast

paralogs <- paralogs %>% 
  left_join(dgea_ZC10vsZC4 %>% 
              select(GeneName, log2FoldChange), 
            by = c("zebrafish_paralogs" = "GeneName")) %>% 
  rename(ZC10vsZC4 = log2FoldChange)


#frow wide to long

paralogs <- melt(setDT(paralogs), id.vars = c("RBP", "zebrafish_paralogs"), variable.name = "contrast")


#keep only the paralog with the greatest absolute expression change

paralogs <- paralogs %>% 
  group_by(contrast, RBP) %>% 
  summarise(paralog = zebrafish_paralogs[which.max(abs(value))], 
            Log2FC = value[which.max(abs(value))], 
            .groups = "drop")


#from long to wide

paralogs <- dcast(paralogs, RBP + paralog ~ contrast, value.var = "Log2FC")


#add Log2FC values

paralogs <- paralogs %>% 
  left_join(dgea_ZC15vsZC4 %>% 
              select(GeneName, log2FoldChange), 
            by = c("paralog" = "GeneName")) %>% 
  rename(ZC15vsZC4 = log2FoldChange) %>% 
  left_join(dgea_ZHF10vsZC4 %>% 
              select(GeneName, log2FoldChange), 
            by = c("paralog" = "GeneName")) %>% 
  rename(ZHF10vsZC4 = log2FoldChange) %>% 
  left_join(dgea_ZHF10vsZC10 %>% 
              select(GeneName, log2FoldChange), 
            by = c("paralog" = "GeneName")) %>% 
  rename(ZHF10vsZC10 = log2FoldChange)


#final DGEA table

dgea_final <- dgea_final %>% 
  left_join(paralogs %>% 
              select(RBP, ZC10vsZC4), 
            by = c("gene_name" = "RBP")) %>% 
  mutate(ZC10vsZC4 = coalesce(ZC10vsZC4.x, ZC10vsZC4.y)) %>% 
  select(-ZC10vsZC4.x, -ZC10vsZC4.y) %>% 
  left_join(paralogs %>% 
              select(RBP, ZC15vsZC4), 
            by = c("gene_name" = "RBP")) %>% 
  mutate(ZC15vsZC4 = coalesce(ZC15vsZC4.x, ZC15vsZC4.y)) %>% 
  select(-ZC15vsZC4.x, -ZC15vsZC4.y) %>% 
  left_join(paralogs %>% 
              select(RBP, ZHF10vsZC4), 
            by = c("gene_name" = "RBP")) %>% 
  mutate(ZHF10vsZC4 = coalesce(ZHF10vsZC4.x, ZHF10vsZC4.y)) %>% 
  select(-ZHF10vsZC4.x, -ZHF10vsZC4.y) %>% 
  left_join(paralogs %>% 
              select(RBP, ZHF10vsZC10), 
            by = c("gene_name" = "RBP")) %>% 
  mutate(ZHF10vsZC10 = coalesce(ZHF10vsZC10.x, ZHF10vsZC10.y)) %>% 
  select(-ZHF10vsZC10.x, -ZHF10vsZC10.y)


#back to the motifs table


#work only with the RBPs for which a Log2FC value was assigned

motifs_sig_final <- dgea_final[, c(1:5)] %>% 
  left_join(motifs_sig[, c(1:15)], by = c("motif_ID", "motif_alt_ID", "consensus"))


#define breaks for the heatmap

breaks_thr <- c(0, -log10(0.05))

break_max <- seq(1.30104, max(motifs_sig_final[, c(6:17)]), by = 0.64)

my_breaks_motifs <- c(breaks_thr, break_max)


#generate RBM enrichment heatmap

my_colors_motifs <- c("white", rev(viridisLite::cividis(49)))

plot_enrichment <- pheatmap(motifs_sig_final[, c(6:17)], 
                            cluster_rows = T, 
                            cluster_cols = F, 
                            treeheight_row = F, 
                            show_rownames = T, 
                            scale = "none", 
                            border_color = "black", 
                            color = my_colors_motifs, 
                            angle_col = 45, 
                            labels_row = motifs_sig_final$gene_name_heatmap, 
                            breaks = my_breaks_motifs)


#vector for ordering
order_enrichment <- plot_enrichment$gtable$grobs[[3]]$label


#back to the DGEA data


#order table for heatmap

dgea_final <- dgea_final[match(order_enrichment, dgea_final$gene_name_heatmap), ]


#generate heatmap

paletteLength <- 50

my_breaks_dgea <- c(seq(min(dgea_final[, c(6:9)]), 0, length.out=ceiling(paletteLength/2) + 1), 
                    seq(max(dgea_final[, c(6:9)])/paletteLength, max(dgea_final[, c(6:9)]), length.out=floor(paletteLength/2)))


my_colors_dgea <- rev(colorRampPalette(brewer.pal(9, "RdBu"))(paletteLength))


pheatmap(dgea_final[, c(6:9)], 
         cluster_rows = F, 
         cluster_cols = F, 
         treeheight_row = F, 
         show_rownames = T, 
         scale = "none", 
         border_color = "black", 
         color = my_colors_dgea, 
         angle_col = 45, 
         labels_row = dgea_final$gene_name_heatmap, 
         breaks = my_breaks_dgea)

