#GO analysis for DEGs identified during zebrafish development
#only the top 1000 up and down DEGs will be used


library(tidyverse)
library(viridis)
library(RColorBrewer)


#generate lists of gene IDs for GO analysis

#load DGEA
DEG_ZC10vsZC4 <- read.delim("D:/PhD thesis/My data/Zebrafish/Analyses/DESeq2/DGEA/Zebrafish DESeq2 DGEA 10 dpf vs 4 dpf.txt", header = TRUE, sep = "\t")

DEG_ZC15vsZC4 <- read.delim("D:/PhD thesis/My data/Zebrafish/Analyses/DESeq2/DGEA/Zebrafish DESeq2 DGEA 15 dpf vs 4 dpf.txt", header = TRUE, sep = "\t")

DEG_ZC15vsZC10 <- read.delim("D:/PhD thesis/My data/Zebrafish/Analyses/DESeq2/DGEA/Zebrafish DESeq2 DGEA 15 dpf vs 10 dpf.txt", header = TRUE, sep = "\t")


#subset DEGs
DEG_ZC10vsZC4 <- subset(DEG_ZC10vsZC4, abs(log2FoldChange) > 1 & padj < 0.05) %>% #5930
  arrange(desc(log2FoldChange))

DEG_ZC15vsZC4 <- subset(DEG_ZC15vsZC4, abs(log2FoldChange) > 1 & padj < 0.05) %>% #8047
  arrange(desc(log2FoldChange))

DEG_ZC15vsZC10 <- subset(DEG_ZC15vsZC10, abs(log2FoldChange) > 1 & padj < 0.05) %>% #2371
  arrange(desc(log2FoldChange))


#subset the top 1000 up and down DEGs

#ZC10 vs ZC4
topUp_ZC10vsZC4 <- DEG_ZC10vsZC4 %>% 
  top_n(1000, log2FoldChange)

topDown_ZC10vsZC4 <- DEG_ZC10vsZC4 %>% 
  top_n(-1000, log2FoldChange)

top_ZC10vsZC4 <- rbind(topUp_ZC10vsZC4, topDown_ZC10vsZC4) %>% 
  select(Geneid)

sum(duplicated(top_ZC10vsZC4$Geneid)) #0


#ZC15 vs ZC4
topUp_ZC15vsZC4 <- DEG_ZC15vsZC4 %>% 
  top_n(1000, log2FoldChange)

topDown_ZC15vsZC4 <- DEG_ZC15vsZC4 %>% 
  top_n(-1000, log2FoldChange)

top_ZC15vsZC4 <- rbind(topUp_ZC15vsZC4, topDown_ZC15vsZC4) %>% 
  select(Geneid)

sum(duplicated(top_ZC15vsZC4$Geneid)) #0


#ZC15 vs ZC10
topUp_ZC15vsZC10 <- DEG_ZC15vsZC10 %>% 
  top_n(1000, log2FoldChange)

topDown_ZC15vsZC10 <- DEG_ZC15vsZC10 %>% 
  top_n(-1000, log2FoldChange)

top_ZC15vsZC10 <- rbind(topUp_ZC15vsZC10, topDown_ZC15vsZC10) %>% 
  select(Geneid)

sum(duplicated(top_ZC15vsZC10$Geneid)) #0


#save tables
#write.table(top_ZC10vsZC4, file = "D:/PhD thesis/My data/Zebrafish/Paper/DGEA/GO top 1000 up and down/Top_DEGs_ZC10vsZC4.txt", quote = F, sep = "\t", row.names = F)
#write.table(top_ZC15vsZC4, file = "D:/PhD thesis/My data/Zebrafish/Paper/DGEA/GO top 1000 up and down/Top_DEGs_ZC15vsZC4.txt", quote = F, sep = "\t", row.names = F)
#write.table(top_ZC15vsZC10, file = "D:/PhD thesis/My data/Zebrafish/Paper/DGEA/GO top 1000 up and down/Top_DEGs_ZC15vsZC10.txt", quote = F, sep = "\t", row.names = F)


#load GO analysis

#ZC10 vs ZC4
DAVID_ZC10vsZC4 <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/DGEA/GO top 1000 up and down/GO_BP_Top_DEGs_ZC10vsZC4.txt", header = TRUE, sep = "\t")
REVIGO_ZC10vsZC4 <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/DGEA/GO top 1000 up and down/GO_BP_Top_DEGs_ZC10vsZC4 Revigo.tsv", header = TRUE, sep = "\t")

#ZC15 vs ZC4
DAVID_ZC15vsZC4 <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/DGEA/GO top 1000 up and down/GO_BP_Top_DEGs_ZC15vsZC4.txt", header = TRUE, sep = "\t")
REVIGO_ZC15vsZC4 <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/DGEA/GO top 1000 up and down/GO_BP_Top_DEGs_ZC15vsZC4 Revigo.tsv", header = TRUE, sep = "\t")

#ZC15 vs ZC10
DAVID_ZC15vsZC10 <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/DGEA/GO top 1000 up and down/GO_BP_Top_DEGs_ZC15vsZC10.txt", header = TRUE, sep = "\t")
REVIGO_ZC15vsZC10 <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/DGEA/GO top 1000 up and down/GO_BP_Top_DEGs_ZC15vsZC10 Revigo.tsv", header = TRUE, sep = "\t")


#integrate DAVID and REVIGO analyses

#keep only representative terms
REVIGO_ZC10vsZC4 <- subset(REVIGO_ZC10vsZC4, Representative == "null")

REVIGO_ZC15vsZC4 <- subset(REVIGO_ZC15vsZC4, Representative == "null")

REVIGO_ZC15vsZC10 <- subset(REVIGO_ZC15vsZC10, Representative == "null")


#join the GO term ID and name
REVIGO_ZC10vsZC4$Term <- paste(REVIGO_ZC10vsZC4$TermID, REVIGO_ZC10vsZC4$Name, sep = "~")

REVIGO_ZC15vsZC4$Term <- paste(REVIGO_ZC15vsZC4$TermID, REVIGO_ZC15vsZC4$Name, sep = "~")

REVIGO_ZC15vsZC10$Term <- paste(REVIGO_ZC15vsZC10$TermID, REVIGO_ZC15vsZC10$Name, sep = "~")


#subset the GO BP DAVID analysis
REVIGO_ZC10vsZC4 <- DAVID_ZC10vsZC4[DAVID_ZC10vsZC4$Term %in% REVIGO_ZC10vsZC4$Term, ]

REVIGO_ZC15vsZC4 <- DAVID_ZC15vsZC4[DAVID_ZC15vsZC4$Term %in% REVIGO_ZC15vsZC4$Term, ]

REVIGO_ZC15vsZC10 <- DAVID_ZC15vsZC10[DAVID_ZC15vsZC10$Term %in% REVIGO_ZC15vsZC10$Term, ]


#subset the significant terms (padj < 0.05)
REVIGO_ZC10vsZC4_sig <- REVIGO_ZC10vsZC4 %>% 
  subset(Benjamini < 0.05) %>% 
  arrange(desc(X.))

REVIGO_ZC15vsZC4_sig <- REVIGO_ZC15vsZC4 %>% 
  subset(Benjamini < 0.05) %>% 
  arrange(desc(X.))

REVIGO_ZC15vsZC10_sig <- REVIGO_ZC15vsZC10 %>% 
  subset(Benjamini < 0.05) %>% 
  arrange(desc(X.))


#work with all contrasts

#subset the top 10 terms per contrast and add contrast column
REVIGO_ZC10vsZC4_sig <- REVIGO_ZC10vsZC4_sig[c(1:10), ] %>% 
  mutate(contrast = "10vs4 dpf")

REVIGO_ZC15vsZC4_sig <- REVIGO_ZC15vsZC4_sig[c(1:10), ] %>% 
  mutate(contrast = "15vs4 dpf")

REVIGO_ZC15vsZC10_sig <- REVIGO_ZC15vsZC10_sig[c(1:10), ] %>% 
  mutate(contrast = "15vs10 dpf")


#join tables
REVIGO_all <- rbind(REVIGO_ZC10vsZC4_sig, REVIGO_ZC15vsZC4_sig, REVIGO_ZC15vsZC10_sig)

#add a number (from 1 to 20)
REVIGO_all$Order <- c(1:30)

#create a column containing the GO term name
REVIGO_all$Term <- gsub(".*~", "", REVIGO_all$Term)

#factor for ordering
REVIGO_all$Term <- paste(REVIGO_all$Order, REVIGO_all$Term, sep = "-")
REVIGO_all$Term <- factor(REVIGO_all$Term, levels = rev(unique(REVIGO_all$Term)))

#convert % to proportion
REVIGO_all$X. <- REVIGO_all$X. / 100


#generate plot
GO_DEGs_plot <- ggplot(REVIGO_all, aes(x = X., y = Term, color = Benjamini, size = Count)) + 
  geom_point() + 
  scale_color_viridis(direction = 1, option = "magma", begin = 0.2, end = 0.8) + 
  facet_wrap(~factor(contrast, levels = c("10vs4 dpf", "15vs4 dpf", "15vs10 dpf")), strip.position = "top", nrow = 3, scales = "free") + 
  theme_bw() + 
  theme(axis.title = element_text(size = rel(1), face = "bold"), 
        axis.text = element_text(size = rel(0.8)), 
        axis.title.y = element_blank(), 
        strip.background = element_blank(), 
        strip.placement = "outside", 
        strip.text.x.top = element_text(size = rel(1.2)), 
        panel.spacing.x = unit(5, "mm")) + 
  xlab("Gene Ratio")


#save plots
ggsave("D:/PhD thesis/My data/Zebrafish/Paper/DGEA/Figures/Zebrafish-GO-top-1000-DEGs.pdf", GO_DEGs_plot, width = 6.75, height = 7.6, units = "in")
ggsave("D:/PhD thesis/My data/Zebrafish/Paper/DGEA/Figures/Zebrafish-GO-top-1000-DEGs.png", GO_DEGs_plot, width = 6.75, height = 7.6, units = "in", dpi = 600)











