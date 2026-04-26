#analysis of rmats output
#zebrafish data

library(tidyverse)
library(maser)
library(openxlsx)


# calculate gene FPKM values per group ------------------------------------

#load FPKM data per sample
fpkm_values <- read.delim("D:/PhD thesis/My data/Zebrafish/Analyses/DESeq2/FPKM/Zebrafish-FPKM-values-all-genes.txt", header = TRUE, sep = "\t")

#calculate FPKM values per group

#ZC4
fpkm_values$ZC4 <- rowMeans(fpkm_values[, c(2:4)])

#ZC10
fpkm_values$ZC10 <- rowMeans(fpkm_values[, c(5:7)])

#ZC15
fpkm_values$ZC15 <- rowMeans(fpkm_values[, c(8:10)])

#ZHF10
fpkm_values$ZHF10 <- rowMeans(fpkm_values[, c(11:13)])


# filter rMATS output with maser ------------------------------------------

#define main directory
main_dir <- "D:/PhD thesis/My data/Zebrafish/rmats"


#generate maser objects

#10 dpf vs 4 dpf
ZC10vsZC4 <- maser(path = paste(main_dir, "output_ZC10vsZC4", sep = "/"), cond_labels = c("ZC10", "ZC4"), ftype = "JCEC")

#15 dpf vs 4 dpf
ZC15vsZC4 <- maser(path = paste(main_dir, "output_ZC15vsZC4", sep = "/"), cond_labels = c("ZC15", "ZC4"), ftype = "JCEC")

#15 dpf vs 10 dpf
ZC15vsZC10 <- maser(path = paste(main_dir, "output_ZC15vsZC10", sep = "/"), cond_labels = c("ZC15", "ZC10"), ftype = "JCEC")

#10 dpf (HFD) vs 4 dpf
ZHF10vsZC4 <- maser(path = paste(main_dir, "output_ZHF10vsZC4", sep = "/"), cond_labels = c("ZHF10", "ZC4"), ftype = "JCEC")

#10 dpf (HFD) vs 10 dpf (CTRL)
ZHF10vsZC10 <- maser(path = paste(main_dir, "output_ZHF10vsZC10", sep = "/"), cond_labels = c("ZHF10", "ZC10"), ftype = "JCEC")


#filter by coverage (reads supporting the expression of the AS event >= 10)

#10 dpf vs 4 dpf
ZC10vsZC4 <- filterByCoverage(ZC10vsZC4, avg_reads = 10)

#15 dpf vs 4 dpf
ZC15vsZC4 <- filterByCoverage(ZC15vsZC4, avg_reads = 10)

#15 dpf vs 10 dpf
ZC15vsZC10 <- filterByCoverage(ZC15vsZC10, avg_reads = 10)

#10 dpf (HFD) vs 4 dpf
ZHF10vsZC4 <- filterByCoverage(ZHF10vsZC4, avg_reads = 10)

#10 dpf (HFD) vs 10 dpf (CTRL)
ZHF10vsZC10 <- filterByCoverage(ZHF10vsZC10, avg_reads = 10)


#identify significant AS events (|dPSI| > 0.1 & FDR < 0.05)

#10 dpf vs 4 dpf
ZC10vsZC4_sig <- topEvents(ZC10vsZC4, fdr = 0.05, deltaPSI = 0.1)

#15 dpf vs 4 dpf
ZC15vsZC4_sig <- topEvents(ZC15vsZC4, fdr = 0.05, deltaPSI = 0.1)

#15 dpf vs 10 dpf
ZC15vsZC10_sig <- topEvents(ZC15vsZC10, fdr = 0.05, deltaPSI = 0.1)

#10 dpf (HFD) vs 4 dpf
ZHF10vsZC4_sig <- topEvents(ZHF10vsZC4, fdr = 0.05, deltaPSI = 0.1)

#10 dpf (HFD) vs 10 dpf (CTRL)
ZHF10vsZC10_sig <- topEvents(ZHF10vsZC10, fdr = 0.05, deltaPSI = 0.1)


#final tables

#10 dpf vs 4 dpf

#SE
ZC10vsZC4_SE_sig <- summary(ZC10vsZC4_sig, type = "SE") %>% 
  mutate(threshold = GeneID %in% unique(c(fpkm_values$Geneid[fpkm_values$ZC4 > 1], fpkm_values$Geneid[fpkm_values$ZC10 > 1]))) %>% 
  subset(threshold == "TRUE") %>% 
  select(-threshold) %>% 
  mutate(event_type = "SE") #893

#A5SS
ZC10vsZC4_A5SS_sig <- summary(ZC10vsZC4_sig, type = "A5SS") %>% 
  mutate(threshold = GeneID %in% unique(c(fpkm_values$Geneid[fpkm_values$ZC4 > 1], fpkm_values$Geneid[fpkm_values$ZC10 > 1]))) %>% 
  subset(threshold == "TRUE") %>% 
  select(-threshold) %>% 
  mutate(event_type = "A5SS") #57

#A3SS
ZC10vsZC4_A3SS_sig <- summary(ZC10vsZC4_sig, type = "A3SS") %>% 
  mutate(threshold = GeneID %in% unique(c(fpkm_values$Geneid[fpkm_values$ZC4 > 1], fpkm_values$Geneid[fpkm_values$ZC10 > 1]))) %>% 
  subset(threshold == "TRUE") %>% 
  select(-threshold) %>% 
  mutate(event_type = "A3SS") #51

#MXE
ZC10vsZC4_MXE_sig <- summary(ZC10vsZC4_sig, type = "MXE") %>% 
  mutate(threshold = GeneID %in% unique(c(fpkm_values$Geneid[fpkm_values$ZC4 > 1], fpkm_values$Geneid[fpkm_values$ZC10 > 1]))) %>% 
  subset(threshold == "TRUE") %>% 
  select(-threshold) %>% 
  mutate(event_type = "MXE") #130

#RI
ZC10vsZC4_RI_sig <- summary(ZC10vsZC4_sig, type = "RI") %>% 
  mutate(threshold = GeneID %in% unique(c(fpkm_values$Geneid[fpkm_values$ZC4 > 1], fpkm_values$Geneid[fpkm_values$ZC10 > 1]))) %>% 
  subset(threshold == "TRUE") %>% 
  select(-threshold) %>% 
  mutate(event_type = "RI") #53


#15 dpf vs 4 dpf

#SE
ZC15vsZC4_SE_sig <- summary(ZC15vsZC4_sig, type = "SE") %>% 
  mutate(threshold = GeneID %in% unique(c(fpkm_values$Geneid[fpkm_values$ZC4 > 1], fpkm_values$Geneid[fpkm_values$ZC15 > 1]))) %>% 
  subset(threshold == "TRUE") %>% 
  select(-threshold) %>% 
  mutate(event_type = "SE") #1269

#A5SS
ZC15vsZC4_A5SS_sig <- summary(ZC15vsZC4_sig, type = "A5SS") %>% 
  mutate(threshold = GeneID %in% unique(c(fpkm_values$Geneid[fpkm_values$ZC4 > 1], fpkm_values$Geneid[fpkm_values$ZC15 > 1]))) %>% 
  subset(threshold == "TRUE") %>% 
  select(-threshold) %>% 
  mutate(event_type = "A5SS") #82

#A3SS
ZC15vsZC4_A3SS_sig <- summary(ZC15vsZC4_sig, type = "A3SS") %>% 
  mutate(threshold = GeneID %in% unique(c(fpkm_values$Geneid[fpkm_values$ZC4 > 1], fpkm_values$Geneid[fpkm_values$ZC15 > 1]))) %>% 
  subset(threshold == "TRUE") %>% 
  select(-threshold) %>% 
  mutate(event_type = "A3SS") #79

#MXE
ZC15vsZC4_MXE_sig <- summary(ZC15vsZC4_sig, type = "MXE") %>% 
  mutate(threshold = GeneID %in% unique(c(fpkm_values$Geneid[fpkm_values$ZC4 > 1], fpkm_values$Geneid[fpkm_values$ZC15 > 1]))) %>% 
  subset(threshold == "TRUE") %>% 
  select(-threshold) %>% 
  mutate(event_type = "MXE") #221

#RI
ZC15vsZC4_RI_sig <- summary(ZC15vsZC4_sig, type = "RI") %>% 
  mutate(threshold = GeneID %in% unique(c(fpkm_values$Geneid[fpkm_values$ZC4 > 1], fpkm_values$Geneid[fpkm_values$ZC15 > 1]))) %>% 
  subset(threshold == "TRUE") %>% 
  select(-threshold) %>% 
  mutate(event_type = "RI") #68


#15 dpf vs 10 dpf

#SE
ZC15vsZC10_SE_sig <- summary(ZC15vsZC10_sig, type = "SE") %>% 
  mutate(threshold = GeneID %in% unique(c(fpkm_values$Geneid[fpkm_values$ZC10 > 1], fpkm_values$Geneid[fpkm_values$ZC15 > 1]))) %>% 
  subset(threshold == "TRUE") %>% 
  select(-threshold) %>% 
  mutate(event_type = "SE") #473

#A5SS
ZC15vsZC10_A5SS_sig <- summary(ZC15vsZC10_sig, type = "A5SS") %>% 
  mutate(threshold = GeneID %in% unique(c(fpkm_values$Geneid[fpkm_values$ZC10 > 1], fpkm_values$Geneid[fpkm_values$ZC15 > 1]))) %>% 
  subset(threshold == "TRUE") %>% 
  select(-threshold) %>% 
  mutate(event_type = "A5SS") #29

#A3SS
ZC15vsZC10_A3SS_sig <- summary(ZC15vsZC10_sig, type = "A3SS") %>% 
  mutate(threshold = GeneID %in% unique(c(fpkm_values$Geneid[fpkm_values$ZC10 > 1], fpkm_values$Geneid[fpkm_values$ZC15 > 1]))) %>% 
  subset(threshold == "TRUE") %>% 
  select(-threshold) %>% 
  mutate(event_type = "A3SS") #43

#MXE
ZC15vsZC10_MXE_sig <- summary(ZC15vsZC10_sig, type = "MXE") %>% 
  mutate(threshold = GeneID %in% unique(c(fpkm_values$Geneid[fpkm_values$ZC10 > 1], fpkm_values$Geneid[fpkm_values$ZC15 > 1]))) %>% 
  subset(threshold == "TRUE") %>% 
  select(-threshold) %>% 
  mutate(event_type = "MXE") #76

#RI
ZC15vsZC10_RI_sig <- summary(ZC15vsZC10_sig, type = "RI") %>% 
  mutate(threshold = GeneID %in% unique(c(fpkm_values$Geneid[fpkm_values$ZC10 > 1], fpkm_values$Geneid[fpkm_values$ZC15 > 1]))) %>% 
  subset(threshold == "TRUE") %>% 
  select(-threshold) %>% 
  mutate(event_type = "RI") #21


#10 dpf (HFD) vs 4 dpf

#SE
ZHF10vsZC4_SE_sig <- summary(ZHF10vsZC4_sig, type = "SE") %>% 
  mutate(threshold = GeneID %in% unique(c(fpkm_values$Geneid[fpkm_values$ZC4 > 1], fpkm_values$Geneid[fpkm_values$ZHF10 > 1]))) %>% 
  subset(threshold == "TRUE") %>% 
  select(-threshold) %>% 
  mutate(event_type = "SE") #602

#A5SS
ZHF10vsZC4_A5SS_sig <- summary(ZHF10vsZC4_sig, type = "A5SS") %>% 
  mutate(threshold = GeneID %in% unique(c(fpkm_values$Geneid[fpkm_values$ZC4 > 1], fpkm_values$Geneid[fpkm_values$ZHF10 > 1]))) %>% 
  subset(threshold == "TRUE") %>% 
  select(-threshold) %>% 
  mutate(event_type = "A5SS") #29

#A3SS
ZHF10vsZC4_A3SS_sig <- summary(ZHF10vsZC4_sig, type = "A3SS") %>% 
  mutate(threshold = GeneID %in% unique(c(fpkm_values$Geneid[fpkm_values$ZC4 > 1], fpkm_values$Geneid[fpkm_values$ZHF10 > 1]))) %>% 
  subset(threshold == "TRUE") %>% 
  select(-threshold) %>% 
  mutate(event_type = "A3SS") #39

#MXE
ZHF10vsZC4_MXE_sig <- summary(ZHF10vsZC4_sig, type = "MXE") %>% 
  mutate(threshold = GeneID %in% unique(c(fpkm_values$Geneid[fpkm_values$ZC4 > 1], fpkm_values$Geneid[fpkm_values$ZHF10 > 1]))) %>% 
  subset(threshold == "TRUE") %>% 
  select(-threshold) %>% 
  mutate(event_type = "MXE") #93

#RI
ZHF10vsZC4_RI_sig <- summary(ZHF10vsZC4_sig, type = "RI") %>% 
  mutate(threshold = GeneID %in% unique(c(fpkm_values$Geneid[fpkm_values$ZC4 > 1], fpkm_values$Geneid[fpkm_values$ZHF10 > 1]))) %>% 
  subset(threshold == "TRUE") %>% 
  select(-threshold) %>% 
  mutate(event_type = "RI") #28


#10 dpf (HFD) vs 10 dpf (CTRL)

#SE
ZHF10vsZC10_SE_sig <- summary(ZHF10vsZC10_sig, type = "SE") %>% 
  mutate(threshold = GeneID %in% unique(c(fpkm_values$Geneid[fpkm_values$ZC10 > 1], fpkm_values$Geneid[fpkm_values$ZHF10 > 1]))) %>% 
  subset(threshold == "TRUE") %>% 
  select(-threshold) %>% 
  mutate(event_type = "SE") #228

#A5SS
ZHF10vsZC10_A5SS_sig <- summary(ZHF10vsZC10_sig, type = "A5SS") %>% 
  mutate(threshold = GeneID %in% unique(c(fpkm_values$Geneid[fpkm_values$ZC10 > 1], fpkm_values$Geneid[fpkm_values$ZHF10 > 1]))) %>% 
  subset(threshold == "TRUE") %>% 
  select(-threshold) %>% 
  mutate(event_type = "A5SS") #14

#A3SS
ZHF10vsZC10_A3SS_sig <- summary(ZHF10vsZC10_sig, type = "A3SS") %>% 
  mutate(threshold = GeneID %in% unique(c(fpkm_values$Geneid[fpkm_values$ZC10 > 1], fpkm_values$Geneid[fpkm_values$ZHF10 > 1]))) %>% 
  subset(threshold == "TRUE") %>% 
  select(-threshold) %>% 
  mutate(event_type = "A3SS") #18

#MXE
ZHF10vsZC10_MXE_sig <- summary(ZHF10vsZC10_sig, type = "MXE") %>% 
  mutate(threshold = GeneID %in% unique(c(fpkm_values$Geneid[fpkm_values$ZC10 > 1], fpkm_values$Geneid[fpkm_values$ZHF10 > 1]))) %>% 
  subset(threshold == "TRUE") %>% 
  select(-threshold) %>% 
  mutate(event_type = "MXE") #31

#RI
ZHF10vsZC10_RI_sig <- summary(ZHF10vsZC10_sig, type = "RI") %>% 
  mutate(threshold = GeneID %in% unique(c(fpkm_values$Geneid[fpkm_values$ZC10 > 1], fpkm_values$Geneid[fpkm_values$ZHF10 > 1]))) %>% 
  subset(threshold == "TRUE") %>% 
  select(-threshold) %>% 
  mutate(event_type = "RI") #11


#save final tables

#10 dpf vs 4 dpf
ZC10vsZC4_AS_all <- list("SE" = ZC10vsZC4_SE_sig, 
                         "A5SS" = ZC10vsZC4_A5SS_sig, 
                         "A3SS" = ZC10vsZC4_A3SS_sig, 
                         "MXE" = ZC10vsZC4_MXE_sig)

#write.xlsx(ZC10vsZC4_AS_all, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/rMATS/Results/Zebrafish diff AS rMATS 10 dpf vs 4 dpf.xlsx", asTable = TRUE)


#15 dpf vs 4 dpf
ZC15vsZC4_AS_all <- list("SE" = ZC15vsZC4_SE_sig, 
                         "A5SS" = ZC15vsZC4_A5SS_sig, 
                         "A3SS" = ZC15vsZC4_A3SS_sig, 
                         "MXE" = ZC15vsZC4_MXE_sig)

#write.xlsx(ZC15vsZC4_AS_all, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/rMATS/Results/Zebrafish diff AS rMATS 15 dpf vs 4 dpf.xlsx", asTable = TRUE)


#15 dpf vs 10 dpf
ZC15vsZC10_AS_all <- list("SE" = ZC15vsZC10_SE_sig, 
                         "A5SS" = ZC15vsZC10_A5SS_sig, 
                         "A3SS" = ZC15vsZC10_A3SS_sig, 
                         "MXE" = ZC15vsZC10_MXE_sig)

#write.xlsx(ZC15vsZC10_AS_all, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/rMATS/Results/Zebrafish diff AS rMATS 15 dpf vs 10 dpf.xlsx", asTable = TRUE)


#10 dpf (HFD) vs 4 dpf
ZHF10vsZC4_AS_all <- list("SE" = ZHF10vsZC4_SE_sig, 
                         "A5SS" = ZHF10vsZC4_A5SS_sig, 
                         "A3SS" = ZHF10vsZC4_A3SS_sig, 
                         "MXE" = ZHF10vsZC4_MXE_sig)

#write.xlsx(ZHF10vsZC4_AS_all, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/rMATS/Results/Zebrafish diff AS rMATS 10 dpf HFD vs 4 dpf.xlsx", asTable = TRUE)


#10 dpf (HFD) vs 10 dpf (CTRL)
ZHF10vsZC10_AS_all <- list("SE" = ZHF10vsZC10_SE_sig, 
                          "A5SS" = ZHF10vsZC10_A5SS_sig, 
                          "A3SS" = ZHF10vsZC10_A3SS_sig, 
                          "MXE" = ZHF10vsZC10_MXE_sig)

#write.xlsx(ZHF10vsZC10_AS_all, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/rMATS/Results/Zebrafish diff AS rMATS 10 dpf HFD vs CTRL.xlsx", asTable = TRUE)


# load IRFinder diff IR lists ---------------------------------------------


#10 dpf vs 4 dpf
diffIR_ZC10vsZC4 <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Differential IR/Results/Zebrafish sig diff IR 10 dpf vs 4 dpf.txt", header = TRUE, sep = "\t")

#15 dpf vs 4 dpf
diffIR_ZC15vsZC4 <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Differential IR/Results/Zebrafish sig diff IR 15 dpf vs 4 dpf.txt", header = TRUE, sep = "\t")

#15 dpf vs 10 dpf
diffIR_ZC15vsZC10 <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Differential IR/Results/Zebrafish sig diff IR 15 dpf vs 10 dpf.txt", header = TRUE, sep = "\t")

#10 dpf (HFD) vs 4 dpf
diffIR_ZHF10vsZC4 <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Differential IR/Results/Zebrafish sig diff IR 10 dpf HFD vs 4 dpf.txt", header = TRUE, sep = "\t")

#10 dpf (HFD) vs 10 dpf (CTRL)
diffIR_ZHF10vsZC10 <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Differential IR/Results/Zebrafish sig diff IR 10 dpf HFD vs CTRL.txt", header = TRUE, sep = "\t")


# generate plots ----------------------------------------------------------

#first plot: AS during development

#create table for plot
AS_all_dev <- data.frame(contrast = c(rep("10 dpf vs 4 dpf", 5), rep("15 dpf vs 4 dpf", 5)), 
                         ase = rep(c("IR", "SE", "A5SS", "A3SS", "MXE"), 2), 
                         count = c(length(diffIR_ZC10vsZC4$IntronID), length(ZC10vsZC4_SE_sig$ID), length(ZC10vsZC4_A5SS_sig$ID), length(ZC10vsZC4_A3SS_sig$ID), length(ZC10vsZC4_MXE_sig$ID), 
                                   length(diffIR_ZC15vsZC4$IntronID), length(ZC15vsZC4_SE_sig$ID), length(ZC15vsZC4_A5SS_sig$ID), length(ZC15vsZC4_A3SS_sig$ID), length(ZC15vsZC4_MXE_sig$ID)))

#calculate percentages
AS_all_dev <- AS_all_dev %>% 
  group_by(contrast) %>% 
  mutate(percentage = (count * 100) / sum(count))

#assign factors
AS_all_dev$ase <- factor(AS_all_dev$ase, levels = unique(AS_all_dev$ase))

#colors were selected from the ggsci nejm palette using the following function
#pal_nejm(alpha = 0.8)(7)

AS_dev_plot <- ggplot(data = AS_all_dev, aes(x = contrast, y = percentage, fill = ase)) + 
  ylab("Differential events (%)") + 
  geom_bar(stat = "identity", position = "stack", color = "black") + 
  theme_classic() + 
  theme(axis.title = element_text(size = rel(1.2), face = "bold"), 
        axis.text = element_text(size = rel(1)), 
        axis.title.x = element_blank(), 
        axis.text.x = element_text(angle = 45, hjust = 1), 
        legend.title = element_blank()) + 
  scale_fill_manual(values = c("#BC3C29CC", "#6F99ADCC", "#E18727CC", "#20854ECC", "#7876B1CC"))

#ggsave("D:/PhD thesis/My data/Zebrafish/Paper/IR/Figures/Zebrafish-diff-AS-dev.pdf", AS_dev_plot, width = 2.67, height = 3.61, units = "in")
#ggsave("D:/PhD thesis/My data/Zebrafish/Paper/IR/Figures/Zebrafish-diff-AS-dev.png", AS_dev_plot, width = 2.67, height = 3.61, units = "in", dpi = 600)


#second plot: AS during HFD exposure

#create table for plot
AS_all_HFD <- data.frame(contrast = c(rep("10 dpf (HFD) vs 4 dpf", 5), rep("10 dpf (HFD) vs 10 dpf (CTRL)", 5)), 
                         ase = rep(c("IR", "SE", "A5SS", "A3SS", "MXE"), 2), 
                         count = c(length(diffIR_ZHF10vsZC4$IntronID), length(ZHF10vsZC4_SE_sig$ID), length(ZHF10vsZC4_A5SS_sig$ID), length(ZHF10vsZC4_A3SS_sig$ID), length(ZHF10vsZC4_MXE_sig$ID), 
                                   length(diffIR_ZHF10vsZC10$IntronID), length(ZHF10vsZC10_SE_sig$ID), length(ZHF10vsZC10_A5SS_sig$ID), length(ZHF10vsZC10_A3SS_sig$ID), length(ZHF10vsZC10_MXE_sig$ID)))

#calculate percentages
AS_all_HFD <- AS_all_HFD %>% 
  group_by(contrast) %>% 
  mutate(percentage = (count * 100) / sum(count))

#assign factors
AS_all_HFD$ase <- factor(AS_all_HFD$ase, levels = unique(AS_all_HFD$ase))
AS_all_HFD$contrast <- factor(AS_all_HFD$contrast, levels = unique(AS_all_HFD$contrast))

AS_HFD_plot <- ggplot(data = AS_all_HFD, aes(x = contrast, y = percentage, fill = ase)) + 
  ylab("Differential events (%)") + 
  geom_bar(stat = "identity", position = "stack", color = "black") + 
  theme_classic() + 
  theme(axis.title = element_text(size = rel(1.2), face = "bold"), 
        axis.text = element_text(size = rel(1)), 
        axis.title.x = element_blank(), 
        axis.text.x = element_text(angle = 45, hjust = 1), 
        legend.title = element_blank()) + 
  scale_fill_manual(values = c("#BC3C29CC", "#6F99ADCC", "#E18727CC", "#20854ECC", "#7876B1CC"))

#ggsave("D:/PhD thesis/My data/Zebrafish/Paper/IR/Figures/Zebrafish-diff-AS-HFD.pdf", AS_HFD_plot, width = 2.67, height = 4.38, units = "in")
#ggsave("D:/PhD thesis/My data/Zebrafish/Paper/IR/Figures/Zebrafish-diff-AS-HFD.png", AS_HFD_plot, width = 2.67, height = 4.38, units = "in", dpi = 600)

