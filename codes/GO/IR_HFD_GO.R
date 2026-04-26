#GO analysis, diff IR zebrafish HFD


library(tidyverse)
library(viridis)


#load data

#ZC10vsZC4
DAVID_only_ZC10vsZC4 <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Figures/Venn diagram HF diffIR/GO_Venn_intersections/GO_BP_diffIR_only_ZC10vsZC4.txt", header = TRUE, sep = "\t")
REVIGO_only_ZC10vsZC4 <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Figures/Venn diagram HF diffIR/GO_Venn_intersections/GO_BP_diffIR_only_ZC10vsZC4 Revigo.tsv", header = TRUE, sep = "\t")

#ZHF10vsZC4
DAVID_only_ZHF10vsZC4 <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Figures/Venn diagram HF diffIR/GO_Venn_intersections/GO_BP_diffIR_only_ZHF10vsZC4.txt", header = TRUE, sep = "\t")
REVIGO_only_ZHF10vsZC4 <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Figures/Venn diagram HF diffIR/GO_Venn_intersections/GO_BP_diffIR_only_ZHF10vsZC4 Revigo.tsv", header = TRUE, sep = "\t")

#ZHF10vsZC10
DAVID_only_ZHF10vsZC10 <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Figures/Venn diagram HF diffIR/GO_Venn_intersections/GO_BP_diffIR_only_ZHF10vsZC10.txt", header = TRUE, sep = "\t")
REVIGO_only_ZHF10vsZC10 <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Figures/Venn diagram HF diffIR/GO_Venn_intersections/GO_BP_diffIR_only_ZHF10vsZC10 Revigo.tsv", header = TRUE, sep = "\t")

#ZHF10vsZC4-ZC10vsZC4
DAVID_intersection_ZHF10vsZC4.ZC10vsZC4 <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Figures/Venn diagram HF diffIR/GO_Venn_intersections/GO_BP_diffIR_intersection_ZHF10vsZC4-ZC10vsZC4.txt", header = TRUE, sep = "\t")
REVIGO_intersection_ZHF10vsZC4.ZC10vsZC4 <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Figures/Venn diagram HF diffIR/GO_Venn_intersections/GO_BP_diffIR_intersection_ZHF10vsZC4-ZC10vsZC4 Revigo.tsv", header = TRUE, sep = "\t")

#ZHF10vsZC4-ZHF10vsZC10
DAVID_intersection_ZHF10vsZC4.ZHF10vsZC10 <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Figures/Venn diagram HF diffIR/GO_Venn_intersections/GO_BP_diffIR_intersection_ZHF10vsZC4-ZHF10vsZC10.txt", header = TRUE, sep = "\t")
REVIGO_intersection_ZHF10vsZC4.ZHF10vsZC10 <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Figures/Venn diagram HF diffIR/GO_Venn_intersections/GO_BP_diffIR_intersection_ZHF10vsZC4-ZHF10vsZC10 Revigo.tsv", header = TRUE, sep = "\t")

#ZHF10vsZC10-ZC10vsZC4
DAVID_intersection_ZHF10vsZC10.ZC10vsZC4 <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Figures/Venn diagram HF diffIR/GO_Venn_intersections/GO_BP_diffIR_intersection_ZHF10vsZC10-ZC10vsZC4.txt", header = TRUE, sep = "\t")
REVIGO_intersection_ZHF10vsZC10.ZC10vsZC4 <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Figures/Venn diagram HF diffIR/GO_Venn_intersections/GO_BP_diffIR_intersection_ZHF10vsZC10-ZC10vsZC4 Revigo.tsv", header = TRUE, sep = "\t")

#intersection all
DAVID_intersection_all <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Figures/Venn diagram HF diffIR/GO_Venn_intersections/GO_BP_diffIR_intersection_all.txt", header = TRUE, sep = "\t")
REVIGO_intersection_all <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Figures/Venn diagram HF diffIR/GO_Venn_intersections/GO_BP_diffIR_intersection_all Revigo.tsv", header = TRUE, sep = "\t")


#integrate DAVID and REVIGO analyses

#keep only representative terms
REVIGO_only_ZC10vsZC4 <- subset(REVIGO_only_ZC10vsZC4, Representative == "null")

REVIGO_only_ZHF10vsZC4 <- subset(REVIGO_only_ZHF10vsZC4, Representative == "null")

REVIGO_only_ZHF10vsZC10 <- subset(REVIGO_only_ZHF10vsZC10, Representative == "null")

REVIGO_intersection_ZHF10vsZC4.ZC10vsZC4 <- subset(REVIGO_intersection_ZHF10vsZC4.ZC10vsZC4, Representative == "null")

REVIGO_intersection_ZHF10vsZC4.ZHF10vsZC10 <- subset(REVIGO_intersection_ZHF10vsZC4.ZHF10vsZC10, Representative == "null")

REVIGO_intersection_ZHF10vsZC10.ZC10vsZC4 <- subset(REVIGO_intersection_ZHF10vsZC10.ZC10vsZC4, Representative == "null")

REVIGO_intersection_all <- subset(REVIGO_intersection_all, Representative == "null")


#join the GO term ID and name
REVIGO_only_ZC10vsZC4$Term <- paste(REVIGO_only_ZC10vsZC4$TermID, REVIGO_only_ZC10vsZC4$Name, sep = "~")

REVIGO_only_ZHF10vsZC4$Term <- paste(REVIGO_only_ZHF10vsZC4$TermID, REVIGO_only_ZHF10vsZC4$Name, sep = "~")

REVIGO_only_ZHF10vsZC10$Term <- paste(REVIGO_only_ZHF10vsZC10$TermID, REVIGO_only_ZHF10vsZC10$Name, sep = "~")

REVIGO_intersection_ZHF10vsZC4.ZC10vsZC4$Term <- paste(REVIGO_intersection_ZHF10vsZC4.ZC10vsZC4$TermID, REVIGO_intersection_ZHF10vsZC4.ZC10vsZC4$Name, sep = "~")

REVIGO_intersection_ZHF10vsZC4.ZHF10vsZC10$Term <- paste(REVIGO_intersection_ZHF10vsZC4.ZHF10vsZC10$TermID, REVIGO_intersection_ZHF10vsZC4.ZHF10vsZC10$Name, sep = "~")

REVIGO_intersection_ZHF10vsZC10.ZC10vsZC4$Term <- paste(REVIGO_intersection_ZHF10vsZC10.ZC10vsZC4$TermID, REVIGO_intersection_ZHF10vsZC10.ZC10vsZC4$Name, sep = "~")

REVIGO_intersection_all$Term <- paste(REVIGO_intersection_all$TermID, REVIGO_intersection_all$Name, sep = "~")


#subset the GO BP DAVID analysis
REVIGO_only_ZC10vsZC4 <- DAVID_only_ZC10vsZC4[DAVID_only_ZC10vsZC4$Term %in% REVIGO_only_ZC10vsZC4$Term, ]

REVIGO_only_ZHF10vsZC4 <- DAVID_only_ZHF10vsZC4[DAVID_only_ZHF10vsZC4$Term %in% REVIGO_only_ZHF10vsZC4$Term, ]

REVIGO_only_ZHF10vsZC10 <- DAVID_only_ZHF10vsZC10[DAVID_only_ZHF10vsZC10$Term %in% REVIGO_only_ZHF10vsZC10$Term, ]

REVIGO_intersection_ZHF10vsZC4.ZC10vsZC4 <- DAVID_intersection_ZHF10vsZC4.ZC10vsZC4[DAVID_intersection_ZHF10vsZC4.ZC10vsZC4$Term %in% REVIGO_intersection_ZHF10vsZC4.ZC10vsZC4$Term, ]

REVIGO_intersection_ZHF10vsZC4.ZHF10vsZC10 <- DAVID_intersection_ZHF10vsZC4.ZHF10vsZC10[DAVID_intersection_ZHF10vsZC4.ZHF10vsZC10$Term %in% REVIGO_intersection_ZHF10vsZC4.ZHF10vsZC10$Term, ]

REVIGO_intersection_ZHF10vsZC10.ZC10vsZC4 <- DAVID_intersection_ZHF10vsZC10.ZC10vsZC4[DAVID_intersection_ZHF10vsZC10.ZC10vsZC4$Term %in% REVIGO_intersection_ZHF10vsZC10.ZC10vsZC4$Term, ]

REVIGO_intersection_all <- DAVID_intersection_all[DAVID_intersection_all$Term %in% REVIGO_intersection_all$Term, ]


#subset the significant terms (p-value < 0.05 & fold enrichment > 2)
REVIGO_only_ZC10vsZC4_sig <- REVIGO_only_ZC10vsZC4 %>% 
  subset(PValue < 0.05 & Fold.Enrichment > 2) %>% 
  arrange(desc(X.)) %>% 
  mutate(intersection = "10vs4 dpf")

REVIGO_only_ZHF10vsZC4_sig <- REVIGO_only_ZHF10vsZC4 %>% 
  subset(PValue < 0.05 & Fold.Enrichment > 2) %>% 
  arrange(desc(X.)) %>% 
  mutate(intersection = "10HFDvs4 dpf")

REVIGO_only_ZHF10vsZC10_sig <- REVIGO_only_ZHF10vsZC10 %>% 
  subset(PValue < 0.05 & Fold.Enrichment > 2) %>% 
  arrange(desc(X.)) %>% 
  mutate(intersection = "10HFDvs10 dpf")

REVIGO_intersection_ZHF10vsZC4.ZC10vsZC4_sig <- REVIGO_intersection_ZHF10vsZC4.ZC10vsZC4 %>% 
  subset(PValue < 0.05 & Fold.Enrichment > 2) %>% 
  arrange(desc(X.)) %>% 
  mutate(intersection = "10vs4 dpf-10HFDvs4 dpf")

REVIGO_intersection_ZHF10vsZC4.ZHF10vsZC10_sig <- REVIGO_intersection_ZHF10vsZC4.ZHF10vsZC10 %>% 
  subset(PValue < 0.05 & Fold.Enrichment > 2) %>% 
  arrange(desc(X.)) %>% 
  mutate(intersection = "10HFDvs4 dpf-10HFDvs10 dpf")

REVIGO_intersection_ZHF10vsZC10.ZC10vsZC4_sig <- REVIGO_intersection_ZHF10vsZC10.ZC10vsZC4 %>% 
  subset(PValue < 0.05 & Fold.Enrichment > 2) %>% 
  arrange(desc(X.)) %>% 
  mutate(intersection = "10HFDvs10 dpf-10vs4 dpf")

REVIGO_intersection_all_sig <- REVIGO_intersection_all %>% 
  subset(PValue < 0.05 & Fold.Enrichment > 2) %>% 
  arrange(desc(X.)) %>% 
  mutate(intersection = "Intersection all")


#final list of GO terms for plot
GO_final <- unique(c(REVIGO_only_ZC10vsZC4_sig[c(1:10), 2], 
                     REVIGO_only_ZHF10vsZC4_sig[c(1:10), 2], 
                     REVIGO_only_ZHF10vsZC10_sig[, 2], 
                     REVIGO_intersection_ZHF10vsZC4.ZC10vsZC4_sig[c(1:10), 2], 
                     REVIGO_intersection_ZHF10vsZC4.ZHF10vsZC10_sig[, 2], 
                     REVIGO_intersection_ZHF10vsZC10.ZC10vsZC4_sig[, 2], 
                     REVIGO_intersection_all_sig[, 2])) #38 significant GO terms for plot


#generate final table
REVIGO_final <- do.call("rbind", list(REVIGO_only_ZC10vsZC4_sig, 
                                      REVIGO_only_ZHF10vsZC4_sig, 
                                      REVIGO_only_ZHF10vsZC10_sig, 
                                      REVIGO_intersection_ZHF10vsZC4.ZC10vsZC4_sig, 
                                      REVIGO_intersection_ZHF10vsZC4.ZHF10vsZC10_sig, 
                                      REVIGO_intersection_ZHF10vsZC10.ZC10vsZC4_sig, 
                                      REVIGO_intersection_all_sig))

REVIGO_final <- REVIGO_final[REVIGO_final$Term %in% GO_final, ]


#create a column containing the GO term name
REVIGO_final$Term <- gsub(".*~", "", REVIGO_final$Term)

REVIGO_final$X. <- REVIGO_final$X. / 100
names(REVIGO_final)[4] <- "GeneRatio"


#factor for ordering
REVIGO_final$Term <- factor(REVIGO_final$Term, levels = rev(unique(REVIGO_final$Term)))
REVIGO_final$intersection <- factor(REVIGO_final$intersection, levels = rev(unique(REVIGO_final$intersection)))


#generate plot
GO_plot <- ggplot(REVIGO_final, aes(x = intersection, y = Term, color = PValue, size = GeneRatio)) + 
  geom_point() + 
  scale_color_viridis(direction = 1, option = "magma", begin = 0.2, end = 0.8) + 
  theme_bw() + 
  theme(axis.title = element_text(size = rel(1), face = "bold"), 
        axis.text = element_text(size = rel(1)), 
        axis.text.x.top = element_text(angle = 240, hjust = 1, vjust = 1), 
        axis.text.y = element_text(angle = 315, hjust = 1, vjust = 1), 
        axis.title.x = element_blank(), 
        axis.title.y = element_blank()) + 
  scale_x_discrete(position = "top") + 
  labs(size = "Gene Ratio", color = "PValue")

#save plot
ggsave("D:/PhD thesis/My data/Zebrafish/Paper/IR/Figures/Venn diagram HF diffIR/Zebrafish-GO-diffIR-intersections-Venn-HFD.pdf", GO_plot, width = 6, height = 12, units = "in")
ggsave("D:/PhD thesis/My data/Zebrafish/Paper/IR/Figures/Venn diagram HF diffIR/Zebrafish-GO-diffIR-intersections-Venn-HFD.png", GO_plot, width = 6, height = 12, units = "in", dpi = 600)

