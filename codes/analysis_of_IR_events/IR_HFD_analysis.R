#detailed analysis of zebrafish HFD diff IR events


library(tidyverse)
library(pheatmap)
library(RColorBrewer)
library(VennDiagram)
library(smplot2)
library(ggrepel)


#load diff IR data
diffIR_ZC10vsZC4 <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Differential IR/Results/Zebrafish sig diff IR 10 dpf vs 4 dpf.txt", header = TRUE, sep = "\t")
diffIR_ZHF10vsZC4 <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Differential IR/Results/Zebrafish sig diff IR 10 dpf HFD vs 4 dpf.txt", header = TRUE, sep = "\t")
diffIR_ZHF10vsZC10 <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Differential IR/Results/Zebrafish sig diff IR 10 dpf HFD vs CTRL.txt", header = TRUE, sep = "\t")


#generate heatmap

#obtain the mean IR ratio values for the differentially retained introns

#first step: load the IRFinder data

#4 dpf
ZC41 <- read.delim("D:/PhD thesis/My data/Zebrafish/irfinder/ZC41_S29/IRFinder-IR-dir.txt", header = TRUE, sep = "\t")
ZC42 <- read.delim("D:/PhD thesis/My data/Zebrafish/irfinder/ZC42_S35/IRFinder-IR-dir.txt", header = TRUE, sep = "\t")
ZC43 <- read.delim("D:/PhD thesis/My data/Zebrafish/irfinder/ZC43_S41/IRFinder-IR-dir.txt", header = TRUE, sep = "\t")

#10 dpf
ZC101 <- read.delim("D:/PhD thesis/My data/Zebrafish/irfinder/ZC101_S47/IRFinder-IR-dir.txt", header = TRUE, sep = "\t")
ZC102 <- read.delim("D:/PhD thesis/My data/Zebrafish/irfinder/ZC102_S6/IRFinder-IR-dir.txt", header = TRUE, sep = "\t")
ZC103 <- read.delim("D:/PhD thesis/My data/Zebrafish/irfinder/ZC103_S12/IRFinder-IR-dir.txt", header = TRUE, sep = "\t")

#10 dpf (HFD)
ZHF101 <- read.delim("D:/PhD thesis/My data/Zebrafish/irfinder/ZHF101_S36/IRFinder-IR-dir.txt", header = TRUE, sep = "\t")
ZHF102 <- read.delim("D:/PhD thesis/My data/Zebrafish/irfinder/ZHF102_S42/IRFinder-IR-dir.txt", header = TRUE, sep = "\t")
ZHF103 <- read.delim("D:/PhD thesis/My data/Zebrafish/irfinder/ZHF103_S48/IRFinder-IR-dir.txt", header = TRUE, sep = "\t")

#second step: calculate the mean IR ratio values per group

#4 dpf
ZC4_all <- purrr::reduce(list(ZC41, ZC42, ZC43), inner_join, by = c("Chr", "Start", "End", "Name", "Null", "Strand"))
ZC4_all$IRratio.mean <- rowMeans(ZC4_all[, c(20, 35, 50)])

#generate Intron ID column
ZC4_all$IntronID <- paste(ZC4_all$Name, ZC4_all$Chr, sep = "/")
ZC4_all$IntronID <- paste(ZC4_all$IntronID, ZC4_all$Start, sep = ":")
ZC4_all$IntronID <- paste(ZC4_all$IntronID, ZC4_all$End, sep = "-")
ZC4_all$IntronID <- paste(ZC4_all$IntronID, ZC4_all$Strand, sep = ":")

ZC4_all <- ZC4_all[, c(53, 52)]

#10 dpf
ZC10_all <- purrr::reduce(list(ZC101, ZC102, ZC103), inner_join, by = c("Chr", "Start", "End", "Name", "Null", "Strand"))
ZC10_all$IRratio.mean <- rowMeans(ZC10_all[, c(20, 35, 50)])

#generate Intron ID column
ZC10_all$IntronID <- paste(ZC10_all$Name, ZC10_all$Chr, sep = "/")
ZC10_all$IntronID <- paste(ZC10_all$IntronID, ZC10_all$Start, sep = ":")
ZC10_all$IntronID <- paste(ZC10_all$IntronID, ZC10_all$End, sep = "-")
ZC10_all$IntronID <- paste(ZC10_all$IntronID, ZC10_all$Strand, sep = ":")

ZC10_all <- ZC10_all[, c(53, 52)]

#10 dpf (HFD)
ZHF10_all <- purrr::reduce(list(ZHF101, ZHF102, ZHF103), inner_join, by = c("Chr", "Start", "End", "Name", "Null", "Strand"))
ZHF10_all$IRratio.mean <- rowMeans(ZHF10_all[, c(20, 35, 50)])

#generate Intron ID column
ZHF10_all$IntronID <- paste(ZHF10_all$Name, ZHF10_all$Chr, sep = "/")
ZHF10_all$IntronID <- paste(ZHF10_all$IntronID, ZHF10_all$Start, sep = ":")
ZHF10_all$IntronID <- paste(ZHF10_all$IntronID, ZHF10_all$End, sep = "-")
ZHF10_all$IntronID <- paste(ZHF10_all$IntronID, ZHF10_all$Strand, sep = ":")

ZHF10_all <- ZHF10_all[, c(53, 52)]


#generate final table for heatmap
diffIR_all <- data.frame(IntronID = unique(c(diffIR_ZC10vsZC4$IntronID, 
                                             diffIR_ZHF10vsZC4$IntronID, 
                                             diffIR_ZHF10vsZC10$IntronID))) #1042 diff IR


diffIR_all$ZC4 <- ZC4_all$IRratio.mean[match(diffIR_all$IntronID, ZC4_all$IntronID)]
diffIR_all$ZC10 <- ZC10_all$IRratio.mean[match(diffIR_all$IntronID, ZC10_all$IntronID)]
diffIR_all$ZHF10 <- ZHF10_all$IRratio.mean[match(diffIR_all$IntronID, ZHF10_all$IntronID)]


#generate heatmap
my_colors <- rev(colorRampPalette(brewer.pal(9, "PuOr"))(50))

pheatmap(diffIR_all[, c(2:4)], 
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
ir <- list(ZC10vsZC4 = diffIR_ZC10vsZC4$IntronID, 
           ZHF10vsZC4 = diffIR_ZHF10vsZC4$IntronID, 
           ZHF10vsZC10 = diffIR_ZHF10vsZC10$IntronID)


#generate diagram

#png
#venn.diagram(x = ir, 
#             filename = "D:/PhD thesis/My data/Zebrafish/Paper/IR/Figures/Venn diagram HF diffIR/Zebrafish-Venn-diagram-HF-diffIR.png", 
#             output = T)


#draw venn diagram to export it in pdf
venn <- venn.diagram(x = ir, 
                     filename = NULL)

grid.draw(venn)


#retrieve intersections
overlap <- calculate.overlap(x = ir)

only_ZC10vsZC4 <- overlap$a1
only_ZHF10vsZC4 <- overlap$a3
only_ZHF10vsZC10 <- overlap$a7

intersection_ZHF10vsZC4.ZC10vsZC4 <- overlap$a2
intersection_ZHF10vsZC4.ZHF10vsZC10 <- overlap$a6
intersection_ZHF10vsZC10.ZC10vsZC4 <- overlap$a4

all <- overlap$a5


#final table
max_length <- 367 #this value corresponds to the diff IR that are only detected when comparing ZC10 vs ZC4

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
#write.table(overlap_df, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/Figures/Venn diagram HF diffIR/Zebrafish-HF-diffIR-Venn-diagram-intersections.txt", quote = F, sep = "\t", row.names = F, na = "")


#detailed analysis of the Venn diagram


#(1) diff IR out of the intersections

#ZC10vsZC4
only_ZC10vsZC4 <- data.frame(IntronID = only_ZC10vsZC4)

only_ZC10vsZC4$Geneid <- str_match(only_ZC10vsZC4$IntronID, "/\\s*(.*?)\\s*/")[, 2]
only_ZC10vsZC4$GeneName <- sub("\\/.*", "", only_ZC10vsZC4$IntronID)

only_ZC10vsZC4$deltaIRratio <- diffIR_ZC10vsZC4$deltaIRratio[match(only_ZC10vsZC4$IntronID, diffIR_ZC10vsZC4$IntronID)]

only_ZC10vsZC4 <- only_ZC10vsZC4 %>% 
  arrange(desc(deltaIRratio)) %>% 
  mutate(contrast = "10vs4 dpf")

only_ZC10vsZC4$IntronID <- factor(only_ZC10vsZC4$IntronID, levels = rev(only_ZC10vsZC4$IntronID))


#ZHF10vsZC4
only_ZHF10vsZC4 <- data.frame(IntronID = only_ZHF10vsZC4)

only_ZHF10vsZC4$Geneid <- str_match(only_ZHF10vsZC4$IntronID, "/\\s*(.*?)\\s*/")[, 2]
only_ZHF10vsZC4$GeneName <- sub("\\/.*", "", only_ZHF10vsZC4$IntronID)

only_ZHF10vsZC4$deltaIRratio <- diffIR_ZHF10vsZC4$deltaIRratio[match(only_ZHF10vsZC4$IntronID, diffIR_ZHF10vsZC4$IntronID)]

only_ZHF10vsZC4 <- only_ZHF10vsZC4 %>% 
  arrange(desc(deltaIRratio)) %>% 
  mutate(contrast = "10HFDvs4 dpf")

only_ZHF10vsZC4$IntronID <- factor(only_ZHF10vsZC4$IntronID, levels = rev(only_ZHF10vsZC4$IntronID))


#ZHF10vsZC10
only_ZHF10vsZC10 <- data.frame(IntronID = only_ZHF10vsZC10)

only_ZHF10vsZC10$Geneid <- str_match(only_ZHF10vsZC10$IntronID, "/\\s*(.*?)\\s*/")[, 2]
only_ZHF10vsZC10$GeneName <- sub("\\/.*", "", only_ZHF10vsZC10$IntronID)

only_ZHF10vsZC10$deltaIRratio <- diffIR_ZHF10vsZC10$deltaIRratio[match(only_ZHF10vsZC10$IntronID, diffIR_ZHF10vsZC10$IntronID)]

only_ZHF10vsZC10 <- only_ZHF10vsZC10 %>% 
  arrange(desc(deltaIRratio)) %>% 
  mutate(contrast = "10HFDvs10 dpf")

only_ZHF10vsZC10$IntronID <- factor(only_ZHF10vsZC10$IntronID, levels = rev(only_ZHF10vsZC10$IntronID))


#join tables for plot
final_only <- do.call("rbind", list(only_ZC10vsZC4, 
                                    only_ZHF10vsZC4, 
                                    only_ZHF10vsZC10))

#genes for labeling
genes_only <- c(top_n(only_ZC10vsZC4, 5, deltaIRratio)$GeneName, 
                top_n(only_ZC10vsZC4, -5, deltaIRratio)$GeneName, 
                top_n(only_ZHF10vsZC4, 5, deltaIRratio)$GeneName, 
                top_n(only_ZHF10vsZC4, -5, deltaIRratio)$GeneName, 
                top_n(only_ZHF10vsZC10, 5, deltaIRratio)$GeneName, 
                top_n(only_ZHF10vsZC10, -5, deltaIRratio)$GeneName)

#development genes
genes_development <- c("gli1", "dlc", "mib1", "fgf12a", "hes2.2", "pax6a", "pax8", "hbp1", "irx3a", "irx4a", "nkx3-2", "hmga1b", "fgfr1a")


#generate plot
final_only_plot <- ggplot(data = final_only, aes(x = deltaIRratio, y = IntronID)) + 
  xlab(expression(bold(Delta*"IR ratio"))) + 
  geom_bar(stat = "identity", alpha = 0.8, fill = "brown") + 
  facet_wrap(~factor(contrast, levels = c("10vs4 dpf", "10HFDvs4 dpf", "10HFDvs10 dpf")), strip.position = "top", nrow = 3, ncol = 1, scales = "free_y") + 
  theme_classic() + 
  theme(axis.line.y.left = element_blank(), 
        axis.title = element_text(size = rel(1.2), face = "bold"), 
        axis.title.y = element_blank(), 
        axis.text = element_text(size = rel(1)), 
        axis.text.y = element_blank(), 
        axis.ticks.y = element_blank(), 
        strip.background = element_blank(), 
        strip.placement = "outside", 
        strip.text.x = element_text(size = rel(1.2)), 
        panel.spacing.y = unit(5, "mm"), 
        legend.title = element_blank()) + 
  geom_vline(xintercept = 0, linetype = "dashed", lwd = 0.75) + 
  geom_text_repel(data = subset(final_only, deltaIRratio > 0), 
                  aes(label = ifelse(GeneName %in% genes_only | GeneName %in% genes_development, GeneName, "")), 
                  nudge_x = 0.4 - subset(final_only, deltaIRratio > 0)$deltaIRratio, 
                  max.overlaps = Inf, 
                  direction = "y", 
                  hjust = 1, 
                  vjust = 0.5, 
                  segment.size = 0.5, 
                  xlim = c(0.4, 0.6), 
                  size = 3, 
                  min.segment.length = 0) + 
  geom_text_repel(data = subset(final_only, deltaIRratio < 0), 
                  aes(label = ifelse(GeneName %in% genes_only | GeneName %in% genes_development, GeneName, "")), 
                  nudge_x = -0.2 - subset(final_only, deltaIRratio < 0)$deltaIRratio, 
                  max.overlaps = Inf, 
                  direction = "y", 
                  hjust = 0, 
                  vjust = 0.5, 
                  segment.size = 0.5, 
                  xlim = c(-0.4, -0.2), 
                  size = 3, 
                  min.segment.length = 0) + 
  xlim(-0.4, 0.6)


#save plot
#ggsave("D:/PhD thesis/My data/Zebrafish/Paper/IR/Figures/Venn diagram HF diffIR/Zebrafish-diffIR-out-of-intersections-Venn-HFD.pdf", final_only_plot, width = 3.6, height = 8.2, units = "in")
#ggsave("D:/PhD thesis/My data/Zebrafish/Paper/IR/Figures/Venn diagram HF diffIR/Zebrafish-diffIR-out-of-intersections-Venn-HFD.png", final_only_plot, width = 3.6, height = 8.2, units = "in", dpi = 600)


#percentage of exclusive introns with increased retention?
length(final_only[final_only$deltaIRratio > 0, ]$IntronID) #490

#490/596 = 82.22%


#(2) diff IR within intersections


#ZHF10vsZC4-ZC10vsZC4
intersection_ZHF10vsZC4.ZC10vsZC4 <- data.frame(IntronID = intersection_ZHF10vsZC4.ZC10vsZC4)

intersection_ZHF10vsZC4.ZC10vsZC4$Geneid <- str_match(intersection_ZHF10vsZC4.ZC10vsZC4$IntronID, "/\\s*(.*?)\\s*/")[, 2]
intersection_ZHF10vsZC4.ZC10vsZC4$GeneName <- sub("\\/.*", "", intersection_ZHF10vsZC4.ZC10vsZC4$IntronID)

intersection_ZHF10vsZC4.ZC10vsZC4$ZC10vsZC4 <- diffIR_ZC10vsZC4$deltaIRratio[match(intersection_ZHF10vsZC4.ZC10vsZC4$IntronID, diffIR_ZC10vsZC4$IntronID)]
intersection_ZHF10vsZC4.ZC10vsZC4$ZHF10vsZC4 <- diffIR_ZHF10vsZC4$deltaIRratio[match(intersection_ZHF10vsZC4.ZC10vsZC4$IntronID, diffIR_ZHF10vsZC4$IntronID)]

intersection_ZHF10vsZC4.ZC10vsZC4 <- intersection_ZHF10vsZC4.ZC10vsZC4 %>% 
  arrange(desc(ZHF10vsZC4))

#genes for labeling
#genes_intersection_ZHF10vsZC4.ZC10vsZC4 <- c(top_n(intersection_ZHF10vsZC4.ZC10vsZC4, 5, ZHF10vsZC4)$GeneName, 
#                                             top_n(intersection_ZHF10vsZC4.ZC10vsZC4, -5, ZHF10vsZC4)$GeneName)


#generate plot
intersection_ZHF10vsZC4.ZC10vsZC4_plot <- ggplot(data = intersection_ZHF10vsZC4.ZC10vsZC4, aes(x = ZHF10vsZC4, y = ZC10vsZC4)) + 
  xlab(expression(bold(Delta*"IR ratio 10HFDvs4 dpf"))) + 
  ylab(expression(bold(Delta*"IR ratio 10vs4 dpf"))) + 
  geom_point(alpha = 0.7, size = 2) + 
  sm_statCorr(color = "firebrick3", corr_method = "spearman", separate_by = "\n", lwd = 1) + 
  theme_bw() + 
  theme(panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(), 
        panel.background = element_blank(), 
        axis.line = element_blank(), 
        axis.title = element_text(size = rel(1.2), face = "bold"), 
        axis.text = element_text(size = rel(1)), 
        legend.position = "none") + 
  geom_vline(xintercept = 0, linetype = "dashed") + 
  geom_hline(yintercept = 0, linetype = "dashed") + 
  xlim(-0.5, 0.6) + 
  ylim(-0.5, 0.6) + 
  geom_text_repel(aes(label = ifelse(GeneName %in% genes_development, GeneName, "")), 
                  max.overlaps = Inf, 
                  hjust = 1, 
                  vjust = 0.5, 
                  segment.size = 0.5, 
                  size = 3, 
                  min.segment.length = 0, 
                  segment.color = "gray60")


#save plot
#ggsave("D:/PhD thesis/My data/Zebrafish/Paper/IR/Figures/Venn diagram HF diffIR/Zebrafish-diffIR-intersection_ZHF10vsZC4.ZC10vsZC4-Venn-HFD.pdf", intersection_ZHF10vsZC4.ZC10vsZC4_plot, width = 3.5, height = 3, units = "in")
#ggsave("D:/PhD thesis/My data/Zebrafish/Paper/IR/Figures/Venn diagram HF diffIR/Zebrafish-diffIR-intersection_ZHF10vsZC4.ZC10vsZC4-Venn-HFD.png", intersection_ZHF10vsZC4.ZC10vsZC4_plot, width = 3.5, height = 3, units = "in", dpi = 600)


#percentage of introns showing the same behavior
length(intersection_ZHF10vsZC4.ZC10vsZC4[sign(intersection_ZHF10vsZC4.ZC10vsZC4$ZHF10vsZC4) == sign(intersection_ZHF10vsZC4.ZC10vsZC4$ZC10vsZC4), ]$IntronID)

#283/286
#98.95%

#ZHF10vsZC4-ZHF10vsZC10
intersection_ZHF10vsZC4.ZHF10vsZC10 <- data.frame(IntronID = intersection_ZHF10vsZC4.ZHF10vsZC10)

intersection_ZHF10vsZC4.ZHF10vsZC10$Geneid <- str_match(intersection_ZHF10vsZC4.ZHF10vsZC10$IntronID, "/\\s*(.*?)\\s*/")[, 2]
intersection_ZHF10vsZC4.ZHF10vsZC10$GeneName <- sub("\\/.*", "", intersection_ZHF10vsZC4.ZHF10vsZC10$IntronID)

intersection_ZHF10vsZC4.ZHF10vsZC10$ZHF10vsZC10 <- diffIR_ZHF10vsZC10$deltaIRratio[match(intersection_ZHF10vsZC4.ZHF10vsZC10$IntronID, diffIR_ZHF10vsZC10$IntronID)]
intersection_ZHF10vsZC4.ZHF10vsZC10$ZHF10vsZC4 <- diffIR_ZHF10vsZC4$deltaIRratio[match(intersection_ZHF10vsZC4.ZHF10vsZC10$IntronID, diffIR_ZHF10vsZC4$IntronID)]

intersection_ZHF10vsZC4.ZHF10vsZC10 <- intersection_ZHF10vsZC4.ZHF10vsZC10 %>% 
  arrange(desc(ZHF10vsZC4))

#genes for labeling
#genes_intersection_ZHF10vsZC4.ZHF10vsZC10 <- c(top_n(intersection_ZHF10vsZC4.ZHF10vsZC10, 5, ZHF10vsZC4)$GeneName, 
#                                               top_n(intersection_ZHF10vsZC4.ZHF10vsZC10, -5, ZHF10vsZC4)$GeneName)


#generate plot
intersection_ZHF10vsZC4.ZHF10vsZC10_plot <- ggplot(data = intersection_ZHF10vsZC4.ZHF10vsZC10, aes(x = ZHF10vsZC4, y = ZHF10vsZC10)) + 
  xlab(expression(bold(Delta*"IR ratio 10HFDvs4 dpf"))) + 
  ylab(expression(bold(Delta*"IR ratio 10HFDvs10 dpf"))) + 
  geom_point(alpha = 0.7, size = 2) + 
  sm_statCorr(color = "firebrick3", corr_method = "spearman", separate_by = "\n", lwd = 1) + 
  theme_bw() + 
  theme(panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(), 
        panel.background = element_blank(), 
        axis.line = element_blank(), 
        axis.title = element_text(size = rel(1.2), face = "bold"), 
        axis.text = element_text(size = rel(1)), 
        legend.position = "none") + 
  geom_vline(xintercept = 0, linetype = "dashed") + 
  geom_hline(yintercept = 0, linetype = "dashed") + 
  xlim(-0.5, 0.6) + 
  ylim(-0.5, 0.6) + 
  geom_text_repel(aes(label = ifelse(GeneName %in% genes_development, GeneName, "")), 
                  max.overlaps = Inf, 
                  hjust = 1, 
                  vjust = 0.5, 
                  segment.size = 0.5, 
                  size = 3, 
                  min.segment.length = 0, 
                  segment.color = "gray60")


#save plot
#ggsave("D:/PhD thesis/My data/Zebrafish/Paper/IR/Figures/Venn diagram HF diffIR/Zebrafish-diffIR-intersection_ZHF10vsZC4.ZHF10vsZC10-Venn-HFD.pdf", intersection_ZHF10vsZC4.ZHF10vsZC10_plot, width = 3.5, height = 3, units = "in")
#ggsave("D:/PhD thesis/My data/Zebrafish/Paper/IR/Figures/Venn diagram HF diffIR/Zebrafish-diffIR-intersection_ZHF10vsZC4.ZHF10vsZC10-Venn-HFD.png", intersection_ZHF10vsZC4.ZHF10vsZC10_plot, width = 3.5, height = 3, units = "in", dpi = 600)


#ZHF10vsZC10-ZC10vsZC4
intersection_ZHF10vsZC10.ZC10vsZC4 <- data.frame(IntronID = intersection_ZHF10vsZC10.ZC10vsZC4)

intersection_ZHF10vsZC10.ZC10vsZC4$Geneid <- str_match(intersection_ZHF10vsZC10.ZC10vsZC4$IntronID, "/\\s*(.*?)\\s*/")[, 2]
intersection_ZHF10vsZC10.ZC10vsZC4$GeneName <- sub("\\/.*", "", intersection_ZHF10vsZC10.ZC10vsZC4$IntronID)

intersection_ZHF10vsZC10.ZC10vsZC4$ZHF10vsZC10 <- diffIR_ZHF10vsZC10$deltaIRratio[match(intersection_ZHF10vsZC10.ZC10vsZC4$IntronID, diffIR_ZHF10vsZC10$IntronID)]
intersection_ZHF10vsZC10.ZC10vsZC4$ZC10vsZC4 <- diffIR_ZC10vsZC4$deltaIRratio[match(intersection_ZHF10vsZC10.ZC10vsZC4$IntronID, diffIR_ZC10vsZC4$IntronID)]

intersection_ZHF10vsZC10.ZC10vsZC4 <- intersection_ZHF10vsZC10.ZC10vsZC4 %>% 
  arrange(desc(ZHF10vsZC10))

#genes for labeling
#genes_intersection_ZHF10vsZC10.ZC10vsZC4 <- c(top_n(intersection_ZHF10vsZC10.ZC10vsZC4, 5, ZHF10vsZC10)$GeneName, 
#                                              top_n(intersection_ZHF10vsZC10.ZC10vsZC4, -5, ZHF10vsZC10)$GeneName)


#generate plot
intersection_ZHF10vsZC10.ZC10vsZC4_plot <- ggplot(data = intersection_ZHF10vsZC10.ZC10vsZC4, aes(x = ZC10vsZC4, y = ZHF10vsZC10)) + 
  xlab(expression(bold(Delta*"IR ratio 10vs4 dpf"))) + 
  ylab(expression(bold(Delta*"IR ratio 10HFDvs10 dpf"))) + 
  geom_point(alpha = 0.7, size = 2) + 
  sm_statCorr(color = "firebrick3", corr_method = "spearman", separate_by = "\n", lwd = 1) + 
  theme_bw() + 
  theme(panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(), 
        panel.background = element_blank(), 
        axis.line = element_blank(), 
        axis.title = element_text(size = rel(1.2), face = "bold"), 
        axis.text = element_text(size = rel(1)), 
        legend.position = "none") + 
  geom_vline(xintercept = 0, linetype = "dashed") + 
  geom_hline(yintercept = 0, linetype = "dashed") + 
  xlim(-0.5, 0.6) + 
  ylim(-0.5, 0.6) + 
  geom_text_repel(aes(label = ifelse(GeneName %in% genes_development, GeneName, "")), 
                  max.overlaps = Inf, 
                  hjust = 1, 
                  vjust = 0.5, 
                  segment.size = 0.5, 
                  size = 3, 
                  min.segment.length = 0, 
                  segment.color = "gray60")


#save plot
#ggsave("D:/PhD thesis/My data/Zebrafish/Paper/IR/Figures/Venn diagram HF diffIR/Zebrafish-diffIR-intersection_ZHF10vsZC10.ZC10vsZC4-Venn-HFD.pdf", intersection_ZHF10vsZC10.ZC10vsZC4_plot, width = 3.5, height = 3, units = "in")
#ggsave("D:/PhD thesis/My data/Zebrafish/Paper/IR/Figures/Venn diagram HF diffIR/Zebrafish-diffIR-intersection_ZHF10vsZC10.ZC10vsZC4-Venn-HFD.png", intersection_ZHF10vsZC10.ZC10vsZC4_plot, width = 3.5, height = 3, units = "in", dpi = 600)


#(3) diffIR shared by all
all <- data.frame(IntronID = all)

all$Geneid <- str_match(all$IntronID, "/\\s*(.*?)\\s*/")[, 2]
all$GeneName <- sub("\\/.*", "", all$IntronID)

all$ZC10vsZC4 <- diffIR_ZC10vsZC4$deltaIRratio[match(all$IntronID, diffIR_ZC10vsZC4$IntronID)]
all$ZHF10vsZC4 <- diffIR_ZHF10vsZC4$deltaIRratio[match(all$IntronID, diffIR_ZHF10vsZC4$IntronID)]
all$ZHF10vsZC10 <- diffIR_ZHF10vsZC10$deltaIRratio[match(all$IntronID, diffIR_ZHF10vsZC10$IntronID)]

#generate heatmap
my_colors <- rev(colorRampPalette(brewer.pal(9, "PuOr"))(50))

pheatmap(all[, c(4:6)], 
         cluster_rows = T, 
         cluster_cols = F, 
         treeheight_row = F, 
         show_rownames = T, 
         scale = "none", 
         border_color = NA, 
         color = my_colors, 
         clustering_method = "centroid", 
         angle_col = 45, 
         labels_row = all$GeneName, 
         labels_col = c("10vs4 dpf", "10HFDvs4 dpf", "10HFDvs10 dpf"))

