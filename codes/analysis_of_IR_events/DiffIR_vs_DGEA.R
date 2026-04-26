#code for comparing diff IR vs DGEA
#zebrafish data


library(tidyverse)
library(GenomicFeatures)
library(smplot2)
library(ggsci)


# (1) load data ------------------------------------------------------------


#(1.1) retained introns per group

ZC4_ir <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/IR events/Zebrafish 4dpf-ZC4 ALL retained introns.txt", header = TRUE, sep = "\t")

ZC10_ir <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/IR events/Zebrafish 10dpf-ZC10 ALL retained introns.txt", header = TRUE, sep = "\t")

ZC15_ir <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/IR events/Zebrafish 15dpf-ZC15 ALL retained introns.txt", header = TRUE, sep = "\t")


#(1.2) differentially retained introns

diffIR_ZC10vsZC4 <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Differential IR/Results/Zebrafish sig diff IR 10 dpf vs 4 dpf.txt", header = TRUE, sep = "\t")

diffIR_ZC15vsZC4 <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Differential IR/Results/Zebrafish sig diff IR 15 dpf vs 4 dpf.txt", header = TRUE, sep = "\t")

diffIR_ZC15vsZC10 <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Differential IR/Results/Zebrafish sig diff IR 15 dpf vs 10 dpf.txt", header = TRUE, sep = "\t")


#(1.3) DGEA

dgea_ZC10vsZC4 <- read.delim("D:/PhD thesis/My data/Zebrafish/Analyses/DESeq2/DGEA/Zebrafish DESeq2 DGEA 10 dpf vs 4 dpf.txt", header = TRUE, sep = "\t")

dgea_ZC15vsZC4 <- read.delim("D:/PhD thesis/My data/Zebrafish/Analyses/DESeq2/DGEA/Zebrafish DESeq2 DGEA 15 dpf vs 4 dpf.txt", header = TRUE, sep = "\t")

dgea_ZC15vsZC10 <- read.delim("D:/PhD thesis/My data/Zebrafish/Analyses/DESeq2/DGEA/Zebrafish DESeq2 DGEA 15 dpf vs 10 dpf.txt", header = TRUE, sep = "\t")


#(1.4) FPKM values

fpkm_values <- read.delim("D:/PhD thesis/My data/Zebrafish/Analyses/DESeq2/FPKM/Zebrafish-FPKM-values-all-genes.txt", header = TRUE, sep = "\t")


# (2) compare diff IR vs DGEA -------------------------------------------------

#(2.1) keep only genes with introns and FPKM > 1

#genes with FPKM > 1
genes <- unique(c(fpkm_values$Geneid[fpkm_values$ZC41 > 1], fpkm_values$Geneid[fpkm_values$ZC42 > 1], fpkm_values$Geneid[fpkm_values$ZC43 > 1], 
                  fpkm_values$Geneid[fpkm_values$ZC101 > 1], fpkm_values$Geneid[fpkm_values$ZC102 > 1], fpkm_values$Geneid[fpkm_values$ZC103 > 1], 
                  fpkm_values$Geneid[fpkm_values$ZC151 > 1], fpkm_values$Geneid[fpkm_values$ZC152 > 1], fpkm_values$Geneid[fpkm_values$ZC153 > 1])) #21078


#note: some genes with FPKM > 1 are one-exon genes, only genes with introns will be analyzed

#generate TxDb object
gtf <- makeTxDbFromGFF("D:/PhD thesis/My data/Zebrafish/GTF ENSEMBL 102/Danio_rerio.GRCz11.102.gtf")

#transcripts per gene
txs <- transcriptsBy(gtf, by = "gene") %>% 
  as.data.frame()

#introns per transcript
introns <- intronsByTranscript(gtf, use.names = T) %>% 
  as.data.frame()

#associate transcripts with their respective genes
introns$Geneid <- txs$group_name[match(introns$group_name, txs$tx_name)]

#keep only genes with introns
genes <- genes[genes %in% introns$Geneid] #20296


#(2.2) generate final table

#label the DGEA tables

dgea_ZC10vsZC4$contrast <- "10 dpf vs 4 dpf"

dgea_ZC15vsZC4$contrast <- "15 dpf vs 4 dpf"

dgea_ZC15vsZC10$contrast <- "15 dpf vs 10 dpf"

#join all DGEA tables

dgea_all <- do.call("rbind", list(dgea_ZC10vsZC4, 
                                  dgea_ZC15vsZC4, 
                                  dgea_ZC15vsZC10))

#filter the table to only display DGEA stats for genes with introns and FPKM > 1
dgea_all <- dgea_all[dgea_all$Geneid %in% genes, ]


#label groups (No IR, Stable IR, Diff IR)
dgea_all <- dgea_all %>% 
  mutate(group = ifelse(Geneid %in% unique(c(ZC4_ir$Geneid, 
                                             ZC10_ir$Geneid, 
                                             ZC15_ir$Geneid)), 
                        "Stable IR", 
                        "No IR")) %>% 
  mutate(group = ifelse(Geneid %in% unique(c(diffIR_ZC10vsZC4$Geneid, 
                                             diffIR_ZC15vsZC4$Geneid, 
                                             diffIR_ZC15vsZC10$Geneid)), 
                        "Diff IR", 
                        group))

#remove genes without padj values
dgea_all <- dgea_all[!is.na(dgea_all$padj), ]

#add factors
dgea_all$group <- factor(dgea_all$group, levels = c("No IR", "Stable IR", "Diff IR"))

dgea_all$threshold <- factor(dgea_all$threshold, levels = c("TRUE", "FALSE"))
levels(dgea_all$threshold) <- c("DE", "Not DE")

#generate plot
logfc_distr_plot <- ggplot(data = dgea_all %>% arrange(desc(threshold)), aes(x = group, y = log2FoldChange)) + 
  geom_violin(lwd = 1, color = "dodgerblue", width = 0.8) + 
  geom_jitter(aes(color = threshold), position = position_jitter(0.1), alpha = 0.5, size = 0.8) + 
  scale_color_manual(values = c("firebrick3", "gray75")) + 
  theme_classic() + 
  theme(axis.title = element_text(size = rel(1.2), face = "bold"), 
        axis.text = element_text(size = rel(1)), 
        axis.title.x = element_blank(), 
        legend.title = element_blank()) + 
  ylab("Gene logFC") + 
  geom_hline(yintercept = 0, linetype = "dashed")

#save plot
#ggsave("D:/PhD thesis/My data/Zebrafish/Paper/IR/Figures/Zebrafish-genes-logFC-distribution.pdf", logfc_distr_plot, width = 3.99, height = 3.28, units = "in")
#ggsave("D:/PhD thesis/My data/Zebrafish/Paper/IR/Figures/Zebrafish-genes-logFC-distribution.png", logfc_distr_plot, width = 3.99, height = 3.28, units = "in", dpi = 600)


#(2.3) make the previous plot showing each individual contrast

#generate final tables for plot

#10 dpf vs 4 dpf
ZC10vsZC4_pt1 <- dgea_ZC10vsZC4 %>% 
  mutate(group = ifelse(Geneid %in% unique(c(ZC4_ir$Geneid, 
                                             ZC10_ir$Geneid)), 
                        "All IR", 
                        "No IR"))

ZC10vsZC4_pt2 <- dgea_ZC10vsZC4[dgea_ZC10vsZC4$Geneid %in% unique(diffIR_ZC10vsZC4$Geneid), ] %>% 
  mutate(group = "Diff IR")


#15 dpf vs 4 dpf
ZC15vsZC4_pt1 <- dgea_ZC15vsZC4 %>% 
  mutate(group = ifelse(Geneid %in% unique(c(ZC4_ir$Geneid, 
                                             ZC15_ir$Geneid)), 
                        "All IR", 
                        "No IR"))

ZC15vsZC4_pt2 <- dgea_ZC15vsZC4[dgea_ZC15vsZC4$Geneid %in% unique(diffIR_ZC15vsZC4$Geneid), ] %>% 
  mutate(group = "Diff IR")


#15 dpf vs 10 dpf
ZC15vsZC10_pt1 <- dgea_ZC15vsZC10 %>% 
  mutate(group = ifelse(Geneid %in% unique(c(ZC10_ir$Geneid, 
                                             ZC15_ir$Geneid)), 
                        "All IR", 
                        "No IR"))

ZC15vsZC10_pt2 <- dgea_ZC15vsZC10[dgea_ZC15vsZC10$Geneid %in% unique(diffIR_ZC15vsZC10$Geneid), ] %>% 
  mutate(group = "Diff IR")


#join all tables
groups_all <- do.call("rbind", list(ZC10vsZC4_pt1, 
                                    ZC10vsZC4_pt2, 
                                    ZC15vsZC4_pt1, 
                                    ZC15vsZC4_pt2, 
                                    ZC15vsZC10_pt1, 
                                    ZC15vsZC10_pt2))

#remove genes without padj values
groups_all <- groups_all[!is.na(groups_all$padj), ]

#filter the table to only display DGEA stats for genes with introns and FPKM > 1
groups_all <- groups_all[groups_all$Geneid %in% genes, ]

#add factors
groups_all$group <- factor(groups_all$group, levels = c("No IR", "All IR", "Diff IR"))

groups_all$threshold <- factor(groups_all$threshold, levels = c("TRUE", "FALSE"))
levels(groups_all$threshold) <- c("DE", "Not DE")

#generate plot
groups_all_plot <- ggplot(data = groups_all %>% arrange(desc(threshold)), aes(x = group, y = log2FoldChange)) + 
  geom_violin(lwd = 1, color = "dodgerblue", width = 0.8) + 
  geom_jitter(aes(color = threshold), position = position_jitter(0.1), alpha = 0.5, size = 0.8) + 
  scale_color_manual(values = c("firebrick3", "gray75")) + 
  facet_wrap(~factor(contrast, levels = c("10 dpf vs 4 dpf", "15 dpf vs 4 dpf", "15 dpf vs 10 dpf")), strip.position = "top", nrow = 3, ncol = 1) + 
  theme_bw() + 
  theme(panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(), 
        panel.background = element_blank(), 
        axis.line = element_blank(), 
        axis.title = element_text(size = rel(1.2), face = "bold"), 
        axis.text = element_text(size = rel(1)), 
        axis.title.y = element_text(vjust = 2.5), 
        strip.background = element_blank(), 
        strip.placement = "outside", 
        strip.text.x = element_text(size = rel(1.2)), 
        panel.spacing.x = unit(5, "mm"), 
        legend.title = element_blank()) + 
  geom_hline(yintercept = 0, linetype = "dashed") + 
  xlab("Group") + 
  ylab("Gene logFC")

#save plot
#ggsave("D:/PhD thesis/My data/Zebrafish/Paper/IR/Figures/Zebrafish-genes-logFC-distribution-per-contrast.pdf", groups_all_plot, width = 3.6, height = 6.8, units = "in")
#ggsave("D:/PhD thesis/My data/Zebrafish/Paper/IR/Figures/Zebrafish-genes-logFC-distribution-per-contrast.png", groups_all_plot, width = 3.6, height = 6.8, units = "in", dpi = 600)


#statistical analysis
#10 vs 4 dpf
genes_10vs4dpf <- subset(groups_all, contrast == "10 dpf vs 4 dpf")

genes_10vs4dpf_summary <- data.frame(group = c("No IR", "All IR", "Diff IR"), 
                                     total = c(length(genes_10vs4dpf[genes_10vs4dpf$group == "No IR", ]$group), 
                                               length(genes_10vs4dpf[genes_10vs4dpf$group == "All IR", ]$group), 
                                               length(genes_10vs4dpf[genes_10vs4dpf$group == "Diff IR", ]$group)), 
                                     DE = c(length(genes_10vs4dpf[genes_10vs4dpf$group == "No IR" & genes_10vs4dpf$threshold == "DE", ]$threshold), 
                                            length(genes_10vs4dpf[genes_10vs4dpf$group == "All IR" & genes_10vs4dpf$threshold == "DE", ]$threshold), 
                                            length(genes_10vs4dpf[genes_10vs4dpf$group == "Diff IR" & genes_10vs4dpf$threshold == "DE", ]$threshold)))


genes_10vs4dpf_summary$DE_proportion <- (genes_10vs4dpf_summary$DE * 100) / genes_10vs4dpf_summary$total

genes_10vs4dpf_summary$NotDE <- genes_10vs4dpf_summary$total - genes_10vs4dpf_summary$DE

genes_10vs4dpf_summary$NotDE_proportion <- 100 - genes_10vs4dpf_summary$DE_proportion

rownames(genes_10vs4dpf_summary) <- genes_10vs4dpf_summary$group
genes_10vs4dpf_summary_NoIRvsAllIR <- genes_10vs4dpf_summary[c(1, 2), c(3, 5)]
genes_10vs4dpf_summary_NoIRvsDiffIR <- genes_10vs4dpf_summary[c(1, 3), c(3, 5)]


#conduct chi-square test, No IR vs All IR
print(chisq.test(genes_10vs4dpf_summary_NoIRvsAllIR))

#conduct chi-square test, No IR vs Diff IR
print(chisq.test(genes_10vs4dpf_summary_NoIRvsDiffIR))


#15 vs 4 dpf
genes_15vs4dpf <- subset(groups_all, contrast == "15 dpf vs 4 dpf")

genes_15vs4dpf_summary <- data.frame(group = c("No IR", "All IR", "Diff IR"), 
                                     total = c(length(genes_15vs4dpf[genes_15vs4dpf$group == "No IR", ]$group), 
                                               length(genes_15vs4dpf[genes_15vs4dpf$group == "All IR", ]$group), 
                                               length(genes_15vs4dpf[genes_15vs4dpf$group == "Diff IR", ]$group)), 
                                     DE = c(length(genes_15vs4dpf[genes_15vs4dpf$group == "No IR" & genes_15vs4dpf$threshold == "DE", ]$threshold), 
                                            length(genes_15vs4dpf[genes_15vs4dpf$group == "All IR" & genes_15vs4dpf$threshold == "DE", ]$threshold), 
                                            length(genes_15vs4dpf[genes_15vs4dpf$group == "Diff IR" & genes_15vs4dpf$threshold == "DE", ]$threshold)))


genes_15vs4dpf_summary$DE_proportion <- (genes_15vs4dpf_summary$DE * 100) / genes_15vs4dpf_summary$total

genes_15vs4dpf_summary$NotDE <- genes_15vs4dpf_summary$total - genes_15vs4dpf_summary$DE

genes_15vs4dpf_summary$NotDE_proportion <- 100 - genes_15vs4dpf_summary$DE_proportion

rownames(genes_15vs4dpf_summary) <- genes_15vs4dpf_summary$group
genes_15vs4dpf_summary_NoIRvsAllIR <- genes_15vs4dpf_summary[c(1, 2), c(3, 5)]
genes_15vs4dpf_summary_NoIRvsDiffIR <- genes_15vs4dpf_summary[c(1, 3), c(3, 5)]


#conduct chi-square test, No IR vs All IR
print(chisq.test(genes_15vs4dpf_summary_NoIRvsAllIR))

#conduct chi-square test, No IR vs Diff IR
print(chisq.test(genes_15vs4dpf_summary_NoIRvsDiffIR))


#describe the ranges

#10vs4 dpf
max(groups_all[groups_all$contrast == "10 dpf vs 4 dpf" & groups_all$group == "No IR", ]$log2FoldChange) #8.493706
min(groups_all[groups_all$contrast == "10 dpf vs 4 dpf" & groups_all$group == "No IR", ]$log2FoldChange) #-9.468273

max(groups_all[groups_all$contrast == "10 dpf vs 4 dpf" & groups_all$group == "All IR", ]$log2FoldChange) #6.184691
min(groups_all[groups_all$contrast == "10 dpf vs 4 dpf" & groups_all$group == "All IR", ]$log2FoldChange) #-4.265405

max(groups_all[groups_all$contrast == "10 dpf vs 4 dpf" & groups_all$group == "Diff IR", ]$log2FoldChange) #3.608612
min(groups_all[groups_all$contrast == "10 dpf vs 4 dpf" & groups_all$group == "Diff IR", ]$log2FoldChange) #-3.361334


#15vs4 dpf
max(groups_all[groups_all$contrast == "15 dpf vs 4 dpf" & groups_all$group == "No IR", ]$log2FoldChange) #7.939175
min(groups_all[groups_all$contrast == "15 dpf vs 4 dpf" & groups_all$group == "No IR", ]$log2FoldChange) #-9.402557

max(groups_all[groups_all$contrast == "15 dpf vs 4 dpf" & groups_all$group == "All IR", ]$log2FoldChange) #7.26233
min(groups_all[groups_all$contrast == "15 dpf vs 4 dpf" & groups_all$group == "All IR", ]$log2FoldChange) #-7.060825

max(groups_all[groups_all$contrast == "15 dpf vs 4 dpf" & groups_all$group == "Diff IR", ]$log2FoldChange) #4.799486
min(groups_all[groups_all$contrast == "15 dpf vs 4 dpf" & groups_all$group == "Diff IR", ]$log2FoldChange) #-5.891473


#get lists of No IR and Stable IR genes for GO analysis

#10vs4 dpf

#No IR
ZC10vsZC4_NoIR <- ZC10vsZC4_pt1[ZC10vsZC4_pt1$group == "No IR", ]

ZC10vsZC4_NoIR <- ZC10vsZC4_NoIR[ZC10vsZC4_NoIR$Geneid %in% genes, c(1:3, 10, 11)]


#Stable IR
ZC10vsZC4_stableIR <- ZC10vsZC4_pt1[ZC10vsZC4_pt1$group == "All IR", ]

ZC10vsZC4_stableIR <- ZC10vsZC4_stableIR[!ZC10vsZC4_stableIR$Geneid %in% ZC10vsZC4_pt2$Geneid, ]

ZC10vsZC4_stableIR <- ZC10vsZC4_stableIR[ZC10vsZC4_stableIR$Geneid %in% genes, c(1:3, 10, 11)]

ZC10vsZC4_stableIR$group <- "Stable IR"


#15vs4 dpf

#No IR
ZC15vsZC4_NoIR <- ZC15vsZC4_pt1[ZC15vsZC4_pt1$group == "No IR", ]

ZC15vsZC4_NoIR <- ZC15vsZC4_NoIR[ZC15vsZC4_NoIR$Geneid %in% genes, c(1:3, 10, 11)]


#Stable IR
ZC15vsZC4_stableIR <- ZC15vsZC4_pt1[ZC15vsZC4_pt1$group == "All IR", ]

ZC15vsZC4_stableIR <- ZC15vsZC4_stableIR[!ZC15vsZC4_stableIR$Geneid %in% ZC15vsZC4_pt2$Geneid, ]

ZC15vsZC4_stableIR <- ZC15vsZC4_stableIR[ZC15vsZC4_stableIR$Geneid %in% genes, c(1:3, 10, 11)]

ZC15vsZC4_stableIR$group <- "Stable IR"


#save tables
#write.table(ZC10vsZC4_NoIR, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/Lists of No IR and Stable IR genes for GO/Zebrafish 10vs4 dpf list of No IR genes for GO.txt", quote = F, sep = "\t", row.names = F)
#write.table(ZC10vsZC4_stableIR, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/Lists of No IR and Stable IR genes for GO/Zebrafish 10vs4 dpf list of Stable IR genes for GO.txt", quote = F, sep = "\t", row.names = F)

#write.table(ZC15vsZC4_NoIR, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/Lists of No IR and Stable IR genes for GO/Zebrafish 15vs4 dpf list of No IR genes for GO.txt", quote = F, sep = "\t", row.names = F)
#write.table(ZC15vsZC4_stableIR, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/Lists of No IR and Stable IR genes for GO/Zebrafish 15vs4 dpf list of Stable IR genes for GO.txt", quote = F, sep = "\t", row.names = F)


#(2.4) make correlation analysis for diff IR vs DGEA

#add DGEA information to the diff IR tables

diffIR_ZC10vsZC4 <- diffIR_ZC10vsZC4[, c(1:4, 7)] %>% 
  left_join(dgea_ZC10vsZC4[, c(1, 5, 9, 10)], by = "Geneid")

diffIR_ZC15vsZC4 <- diffIR_ZC15vsZC4[, c(1:4, 7)] %>% 
  left_join(dgea_ZC15vsZC4[, c(1, 5, 9, 10)], by = "Geneid")

diffIR_ZC15vsZC10 <- diffIR_ZC15vsZC10[, c(1:4, 7)] %>% 
  left_join(dgea_ZC15vsZC10[, c(1, 5, 9, 10)], by = "Geneid")

#join all tables
diffIR_all <- do.call("rbind", list(diffIR_ZC10vsZC4, 
                                    diffIR_ZC15vsZC4, 
                                    diffIR_ZC15vsZC10))

#add factors
diffIR_all$threshold <- factor(diffIR_all$threshold, levels = c("TRUE", "FALSE"))
levels(diffIR_all$threshold) <- c("DE", "Not DE")

#generate plot
diffIRvsDGEA_plot <- ggplot(data = diffIR_all %>% arrange(desc(threshold)), aes(x = deltaIRratio, y = log2FoldChange)) + 
  xlab(expression(bold(Delta*"IR ratio"))) + 
  ylab("Gene logFC") + 
  geom_point(aes(color = threshold), alpha = 0.7, size = 1.5) + 
  scale_color_manual(values = c("firebrick3", "gray75")) + 
  sm_statCorr(color = "black", corr_method = "spearman", separate_by = "\n", lwd = 1) + 
  facet_wrap(~factor(contrast, levels = c("10 dpf vs 4 dpf", "15 dpf vs 4 dpf", "15 dpf vs 10 dpf")), strip.position = "top", nrow = 1, ncol = 3) + 
  theme_bw() + 
  theme(panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(), 
        panel.background = element_blank(), 
        axis.line = element_blank(), 
        axis.title = element_text(size = rel(1.2), face = "bold"), 
        axis.text = element_text(size = rel(1)), 
        strip.background = element_blank(), 
        strip.placement = "outside", 
        strip.text.x = element_text(size = rel(1.2)), 
        panel.spacing.x = unit(5, "mm"), 
        legend.title = element_blank()) + 
  geom_vline(xintercept = 0, linetype = "dashed") + 
  geom_hline(yintercept = 0, linetype = "dashed")

#save plot
#ggsave("D:/PhD thesis/My data/Zebrafish/Paper/IR/Figures/Zebrafish-diffIR-vs-DGEA.pdf", diffIRvsDGEA_plot, width = 7.7, height = 2.55, units = "in")
#ggsave("D:/PhD thesis/My data/Zebrafish/Paper/IR/Figures/Zebrafish-diffIR-vs-DGEA.png", diffIRvsDGEA_plot, width = 7.7, height = 2.55, units = "in", dpi = 600)

