#identify NMD-prone introns across No IR, All IR and Diff IR introns


library(tidyverse)
library(ggnewscale)
library(smplot2)
library(scales)
library(openxlsx)


#considerations for this analysis:

#for each intron, only the most expressed transcript will be kept


#load data


#lists of No IR, All IR, and Diff IR introns

introns_ZC10vsZC4 <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Files for Dr Silvia-Fig 4/Figure A/Final files/Zebrafish 10vs4 dpf introns with sequences.txt", 
                                header = T, 
                                sep = "\t") %>% 
  dplyr::select(-Sequence)


introns_ZC15vsZC4 <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Files for Dr Silvia-Fig 4/Figure A/Final files/Zebrafish 15vs4 dpf introns with sequences.txt", 
                                header = T, 
                                sep = "\t") %>% 
  dplyr::select(-Sequence)


introns_ZHF10vsZC4 <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Files for Dr Silvia-Fig 4/Figure A/Final files/Zebrafish 10HFDvs4 dpf introns with sequences.txt", 
                                 header = T, 
                                 sep = "\t") %>% 
  dplyr::select(-Sequence)


introns_ZHF10vsZC10 <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Files for Dr Silvia-Fig 4/Figure A/Final files/Zebrafish 10HFDvs10 dpf introns with sequences.txt", 
                                  header = T, 
                                  sep = "\t") %>% 
  dplyr::select(-Sequence)


#IR transcripts classified as NMD or no-NMD

nmd <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/nmd_classifier/my_data_zebrafish/nmd/nmd.txt", 
                  header = T, 
                  sep = "\t")



#load differential IR analyses

diffIR_ZC10vsZC4 <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Differential IR/Results/Zebrafish sig diff IR 10 dpf vs 4 dpf.txt", 
                               header = T, 
                               sep = "\t")


diffIR_ZC15vsZC4 <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Differential IR/Results/Zebrafish sig diff IR 15 dpf vs 4 dpf.txt", 
                               header = T, 
                               sep = "\t")


diffIR_ZHF10vsZC4 <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Differential IR/Results/Zebrafish sig diff IR 10 dpf HFD vs 4 dpf.txt", 
                                header = T, 
                                sep = "\t")


diffIR_ZHF10vsZC10 <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Differential IR/Results/Zebrafish sig diff IR 10 dpf HFD vs CTRL.txt", 
                                 header = T, 
                                 sep = "\t")


#load DGEA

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


#load kallisto transcript abundances


#define parent directory

main_dir <- "D:/PhD thesis/My data/Zebrafish/Paper/IR/nmd_classifier/my_data_zebrafish/kallisto_my_data_zebrafish/"


#search for abundance.tsv files

abundance_files <- list.files(main_dir, 
                              pattern = "abundance\\.tsv$", 
                              recursive = T, 
                              full.names = T)


#load abundance.tsv files

for(file in abundance_files) {
  
  
  obj_name <- basename(dirname(file))
  
  
  assign(obj_name, read.delim(file), envir = .GlobalEnv)
  
  
}


#calculate mean TPM values per group


#4 dpf


ZC4_tpm <- ZC41_S29[, c(1, 5)] %>% 
  dplyr::rename(sample1 = tpm)


ZC4_tpm$sample2 <- ZC42_S35$tpm[match(ZC4_tpm$target_id, ZC42_S35$target_id)]

ZC4_tpm$sample3 <- ZC43_S41$tpm[match(ZC4_tpm$target_id, ZC43_S41$target_id)]


ZC4_tpm$mean_tpm <- rowMeans(ZC4_tpm[, c(2:4)])


#remove transcript ID version

ZC4_tpm$target_id <- gsub("\\..*$", "", ZC4_tpm$target_id)


#10 dpf


ZC10_tpm <- ZC101_S47[, c(1, 5)] %>% 
  dplyr::rename(sample1 = tpm)


ZC10_tpm$sample2 <- ZC102_S6$tpm[match(ZC10_tpm$target_id, ZC102_S6$target_id)]

ZC10_tpm$sample3 <- ZC103_S12$tpm[match(ZC10_tpm$target_id, ZC103_S12$target_id)]


ZC10_tpm$mean_tpm <- rowMeans(ZC10_tpm[, c(2:4)])


#remove transcript ID version

ZC10_tpm$target_id <- gsub("\\..*$", "", ZC10_tpm$target_id)


#10HFD


ZHF10_tpm <- ZHF101_S36[, c(1, 5)] %>% 
  dplyr::rename(sample1 = tpm)


ZHF10_tpm$sample2 <- ZHF102_S42$tpm[match(ZHF10_tpm$target_id, ZHF102_S42$target_id)]

ZHF10_tpm$sample3 <- ZHF103_S48$tpm[match(ZHF10_tpm$target_id, ZHF103_S48$target_id)]


ZHF10_tpm$mean_tpm <- rowMeans(ZHF10_tpm[, c(2:4)])


#remove transcript ID version

ZHF10_tpm$target_id <- gsub("\\..*$", "", ZHF10_tpm$target_id)


#15 dpf


ZC15_tpm <- ZC151_S18[, c(1, 5)] %>% 
  dplyr::rename(sample1 = tpm)


ZC15_tpm$sample2 <- ZC152_S24$tpm[match(ZC15_tpm$target_id, ZC152_S24$target_id)]

ZC15_tpm$sample3 <- ZC153_S30$tpm[match(ZC15_tpm$target_id, ZC153_S30$target_id)]


ZC15_tpm$mean_tpm <- rowMeans(ZC15_tpm[, c(2:4)])


#remove transcript ID version

ZC15_tpm$target_id <- gsub("\\..*$", "", ZC15_tpm$target_id)


#mean transcript TPM values per contrast


#10vs4 dpf

ZC10vsZC4_tpm <- ZC4_tpm %>% 
  left_join(ZC10_tpm, by = "target_id")


ZC10vsZC4_tpm$mean_tpm <- rowMeans(ZC10vsZC4_tpm[, c(5, 9)])


#keep only transcripts with TPM > 1

ZC10vsZC4_tpm <- ZC10vsZC4_tpm[ZC10vsZC4_tpm$mean_tpm > 1, ]


#15vs4 dpf

ZC15vsZC4_tpm <- ZC4_tpm %>% 
  left_join(ZC15_tpm, by = "target_id")


ZC15vsZC4_tpm$mean_tpm <- rowMeans(ZC15vsZC4_tpm[, c(5, 9)])


#keep only transcripts with TPM > 1

ZC15vsZC4_tpm <- ZC15vsZC4_tpm[ZC15vsZC4_tpm$mean_tpm > 1, ]


#10HFDvs4 dpf

ZHF10vsZC4_tpm <- ZC4_tpm %>% 
  left_join(ZHF10_tpm, by = "target_id")


ZHF10vsZC4_tpm$mean_tpm <- rowMeans(ZHF10vsZC4_tpm[, c(5, 9)])


#keep only transcripts with TPM > 1

ZHF10vsZC4_tpm <- ZHF10vsZC4_tpm[ZHF10vsZC4_tpm$mean_tpm > 1, ]


#10HFDvs10 dpf

ZHF10vsZC10_tpm <- ZC10_tpm %>% 
  left_join(ZHF10_tpm, by = "target_id")


ZHF10vsZC10_tpm$mean_tpm <- rowMeans(ZHF10vsZC10_tpm[, c(5, 9)])


#keep only transcripts with TPM > 1

ZHF10vsZC10_tpm <- ZHF10vsZC10_tpm[ZHF10vsZC10_tpm$mean_tpm > 1, ]


#analyze No IR, All IR and Diff IR introns


#10vs4 dpf


#classify introns

introns_ZC10vsZC4 <- introns_ZC10vsZC4 %>% 
  mutate(Start = Start + 1) %>% 
  dplyr::rename(intron_id = IntronID, 
                gene_id = Geneid, 
                gene_name = GeneName, 
                chr = Chr, 
                start = Start, 
                end = End, 
                strand = Strand, 
                category = Category) %>% 
  left_join(nmd, by = c("gene_id", 
                        "gene_name", 
                        "chr", 
                        "start", 
                        "end", 
                        "strand"), 
            relationship = "many-to-many")


#for each intron, keep only the most expressed transcript

introns_ZC10vsZC4$transcript_tpm <- ZC10vsZC4_tpm$mean_tpm[match(introns_ZC10vsZC4$transcript_id, ZC10vsZC4_tpm$target_id)]


introns_ZC10vsZC4 <- introns_ZC10vsZC4 %>% 
  group_by(intron_id) %>% 
  slice_max(transcript_tpm) %>% 
  ungroup()


#add DGEA data

introns_ZC10vsZC4$log2fc <- dgea_ZC10vsZC4$log2FoldChange[match(introns_ZC10vsZC4$gene_id, dgea_ZC10vsZC4$Geneid)]

introns_ZC10vsZC4$differential <- dgea_ZC10vsZC4$threshold[match(introns_ZC10vsZC4$gene_id, dgea_ZC10vsZC4$Geneid)]


#remove NAs

introns_ZC10vsZC4 <- na.omit(introns_ZC10vsZC4)


#add factors

introns_ZC10vsZC4$differential <- factor(introns_ZC10vsZC4$differential, levels = c("TRUE", "FALSE"))
levels(introns_ZC10vsZC4$differential) <- c("DE", "Not DE")


introns_ZC10vsZC4$category <- factor(introns_ZC10vsZC4$category, levels = c("No IR", "All IR", "Diff IR"))


#15vs4 dpf


#classify introns

introns_ZC15vsZC4 <- introns_ZC15vsZC4 %>% 
  mutate(Start = Start + 1) %>% 
  dplyr::rename(intron_id = IntronID, 
                gene_id = Geneid, 
                gene_name = GeneName, 
                chr = Chr, 
                start = Start, 
                end = End, 
                strand = Strand, 
                category = Category) %>% 
  left_join(nmd, by = c("gene_id", 
                        "gene_name", 
                        "chr", 
                        "start", 
                        "end", 
                        "strand"), 
            relationship = "many-to-many")


#for each intron, keep only the most expressed transcript

introns_ZC15vsZC4$transcript_tpm <- ZC15vsZC4_tpm$mean_tpm[match(introns_ZC15vsZC4$transcript_id, ZC15vsZC4_tpm$target_id)]


introns_ZC15vsZC4 <- introns_ZC15vsZC4 %>% 
  group_by(intron_id) %>% 
  slice_max(transcript_tpm) %>% 
  ungroup()


#add DGEA data

introns_ZC15vsZC4$log2fc <- dgea_ZC15vsZC4$log2FoldChange[match(introns_ZC15vsZC4$gene_id, dgea_ZC15vsZC4$Geneid)]

introns_ZC15vsZC4$differential <- dgea_ZC15vsZC4$threshold[match(introns_ZC15vsZC4$gene_id, dgea_ZC15vsZC4$Geneid)]


#remove NAs

introns_ZC15vsZC4 <- na.omit(introns_ZC15vsZC4)


#add factors

introns_ZC15vsZC4$differential <- factor(introns_ZC15vsZC4$differential, levels = c("TRUE", "FALSE"))
levels(introns_ZC15vsZC4$differential) <- c("DE", "Not DE")


introns_ZC15vsZC4$category <- factor(introns_ZC15vsZC4$category, levels = c("No IR", "All IR", "Diff IR"))


#10HFDvs4 dpf


#classify introns

introns_ZHF10vsZC4 <- introns_ZHF10vsZC4 %>% 
  mutate(Start = Start + 1) %>% 
  dplyr::rename(intron_id = IntronID, 
                gene_id = Geneid, 
                gene_name = GeneName, 
                chr = Chr, 
                start = Start, 
                end = End, 
                strand = Strand, 
                category = Category) %>% 
  left_join(nmd, by = c("gene_id", 
                        "gene_name", 
                        "chr", 
                        "start", 
                        "end", 
                        "strand"), 
            relationship = "many-to-many")


#for each intron, keep only the most expressed transcript

introns_ZHF10vsZC4$transcript_tpm <- ZHF10vsZC4_tpm$mean_tpm[match(introns_ZHF10vsZC4$transcript_id, ZHF10vsZC4_tpm$target_id)]


introns_ZHF10vsZC4 <- introns_ZHF10vsZC4 %>% 
  group_by(intron_id) %>% 
  slice_max(transcript_tpm) %>% 
  ungroup()


#add DGEA data

introns_ZHF10vsZC4$log2fc <- dgea_ZHF10vsZC4$log2FoldChange[match(introns_ZHF10vsZC4$gene_id, dgea_ZHF10vsZC4$Geneid)]

introns_ZHF10vsZC4$differential <- dgea_ZHF10vsZC4$threshold[match(introns_ZHF10vsZC4$gene_id, dgea_ZHF10vsZC4$Geneid)]


#remove NAs

introns_ZHF10vsZC4 <- na.omit(introns_ZHF10vsZC4)


#add factors

introns_ZHF10vsZC4$differential <- factor(introns_ZHF10vsZC4$differential, levels = c("TRUE", "FALSE"))
levels(introns_ZHF10vsZC4$differential) <- c("DE", "Not DE")


introns_ZHF10vsZC4$category <- factor(introns_ZHF10vsZC4$category, levels = c("No IR", "All IR", "Diff IR"))


#10HFDvs10 dpf


#classify introns

introns_ZHF10vsZC10 <- introns_ZHF10vsZC10 %>% 
  mutate(Start = Start + 1) %>% 
  dplyr::rename(intron_id = IntronID, 
                gene_id = Geneid, 
                gene_name = GeneName, 
                chr = Chr, 
                start = Start, 
                end = End, 
                strand = Strand, 
                category = Category) %>% 
  left_join(nmd, by = c("gene_id", 
                        "gene_name", 
                        "chr", 
                        "start", 
                        "end", 
                        "strand"), 
            relationship = "many-to-many")


#for each intron, keep only the most expressed transcript

introns_ZHF10vsZC10$transcript_tpm <- ZHF10vsZC10_tpm$mean_tpm[match(introns_ZHF10vsZC10$transcript_id, ZHF10vsZC10_tpm$target_id)]


introns_ZHF10vsZC10 <- introns_ZHF10vsZC10 %>% 
  group_by(intron_id) %>% 
  slice_max(transcript_tpm) %>% 
  ungroup()


#add DGEA data

introns_ZHF10vsZC10$log2fc <- dgea_ZHF10vsZC10$log2FoldChange[match(introns_ZHF10vsZC10$gene_id, dgea_ZHF10vsZC10$Geneid)]

introns_ZHF10vsZC10$differential <- dgea_ZHF10vsZC10$threshold[match(introns_ZHF10vsZC10$gene_id, dgea_ZHF10vsZC10$Geneid)]


#remove NAs

introns_ZHF10vsZC10 <- na.omit(introns_ZHF10vsZC10)


#add factors

introns_ZHF10vsZC10$differential <- factor(introns_ZHF10vsZC10$differential, levels = c("TRUE", "FALSE"))
levels(introns_ZHF10vsZC10$differential) <- c("DE", "Not DE")


introns_ZHF10vsZC10$category <- factor(introns_ZHF10vsZC10$category, levels = c("No IR", "All IR", "Diff IR"))


#generate plot for paper


#add contrast column

introns_ZC10vsZC4$contrast <- "10vs4 dpf"

introns_ZC15vsZC4$contrast <- "15vs4 dpf"

introns_ZHF10vsZC4$contrast <- "10HFDvs4 dpf"

introns_ZHF10vsZC10$contrast <- "10HFDvs10 dpf"


#join tables

introns_final <- do.call("rbind", list(introns_ZC10vsZC4, 
                                       introns_ZC15vsZC4, 
                                       introns_ZHF10vsZC4, 
                                       introns_ZHF10vsZC10))


#plot

introns_final_plot <- ggplot(data = introns_final %>% arrange(desc(differential)), aes(x = category, y = log2fc)) + 
  geom_violin(aes(group = interaction(category, nmd), 
                  color = nmd), 
              lwd = 1, width = 0.8, 
              position = position_dodge(0.9)) + 
  scale_color_manual(name = "nmd", 
                     values = c("NMD" = "#542788", "no-NMD" = "#F1A340")) + 
  new_scale_color() + 
  geom_point(aes(group = interaction(category, nmd), 
                 color = differential), 
             position = position_jitterdodge(jitter.width = 0.15, 
                                             dodge.width = 0.9), 
             alpha = 0.5, size = 0.8) + 
  scale_color_manual(name = "differential", 
                     values = c("DE" = "firebrick3", "Not DE" = "gray45")) + 
  facet_wrap(~factor(contrast, levels = c("10vs4 dpf", "15vs4 dpf", "10HFDvs4 dpf", "10HFDvs10 dpf")), strip.position = "top", nrow = 4, ncol = 1) + 
  theme_bw() + 
  theme(panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(), 
        panel.background = element_blank(), 
        axis.line = element_blank(), 
        axis.title = element_text(size = rel(1.2), face = "bold"), 
        axis.text = element_text(size = rel(1)), 
        axis.title.x = element_blank(), 
        legend.position = "none", 
        strip.background = element_blank(), 
        strip.placement = "outside", 
        strip.text.x = element_text(size = rel(1.5)), 
        panel.spacing.y = unit(5, "mm")) + 
  ylab("Gene Log2FC") + 
  geom_hline(yintercept = 0, linetype = "dashed")


#save plot

#ggsave("D:/PhD thesis/My data/Zebrafish/Paper/IR/nmd_classifier/my_data_zebrafish/figures/my_data_zebrafish_NMD_oneIntron-oneTranscript_mainFig.pdf", introns_final_plot, width = 3, height = 10.91, units = "in")
#ggsave("D:/PhD thesis/My data/Zebrafish/Paper/IR/nmd_classifier/my_data_zebrafish/figures/my_data_zebrafish_NMD_oneIntron-oneTranscript_mainFig.png", introns_final_plot, width = 3, height = 10.91, units = "in", dpi = 600)


#save plot with legend (for Illustrator)

introns_final_plotLegend <- ggplot(data = introns_final %>% arrange(desc(differential)), aes(x = category, y = log2fc)) + 
  geom_violin(aes(group = interaction(category, nmd), 
                  color = nmd), 
              lwd = 1, width = 0.8, 
              position = position_dodge(0.9)) + 
  scale_color_manual(name = "nmd", 
                     values = c("NMD" = "#542788", "no-NMD" = "#F1A340")) + 
  new_scale_color() + 
  geom_point(aes(group = interaction(category, nmd), 
                 color = differential), 
             position = position_jitterdodge(jitter.width = 0.15, 
                                             dodge.width = 0.9), 
             alpha = 0.5, size = 0.8) + 
  scale_color_manual(name = "differential", 
                     values = c("DE" = "firebrick3", "Not DE" = "gray45")) + 
  facet_wrap(~factor(contrast, levels = c("10vs4 dpf", "15vs4 dpf", "10HFDvs4 dpf", "10HFDvs10 dpf")), strip.position = "top", nrow = 4, ncol = 1) + 
  theme_bw() + 
  theme(panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(), 
        panel.background = element_blank(), 
        axis.line = element_blank(), 
        axis.title = element_text(size = rel(1.2), face = "bold"), 
        axis.text = element_text(size = rel(1)), 
        axis.title.x = element_blank(), 
        strip.background = element_blank(), 
        strip.placement = "outside", 
        strip.text.x = element_text(size = rel(1.5)), 
        panel.spacing.y = unit(5, "mm")) + 
  ylab("Gene Log2FC") + 
  geom_hline(yintercept = 0, linetype = "dashed")


#save plot

#ggsave("D:/PhD thesis/My data/Zebrafish/Paper/IR/nmd_classifier/my_data_zebrafish/figures/my_data_zebrafish_NMD_oneIntron-oneTranscript_mainFig_wLegend.pdf", introns_final_plotLegend, width = 3, height = 10.91, units = "in")
#ggsave("D:/PhD thesis/My data/Zebrafish/Paper/IR/nmd_classifier/my_data_zebrafish/figures/my_data_zebrafish_NMD_oneIntron-oneTranscript_mainFig_wLegend.png", introns_final_plotLegend, width = 3, height = 10.91, units = "in", dpi = 600)


#Diff IR vs DGEA including NMD information


#subset Diff IR introns

introns_ZC10vsZC4_DiffIR <- subset(introns_ZC10vsZC4, category == "Diff IR")

introns_ZC15vsZC4_DiffIR <- subset(introns_ZC15vsZC4, category == "Diff IR")

introns_ZHF10vsZC4_DiffIR <- subset(introns_ZHF10vsZC4, category == "Diff IR")

introns_ZHF10vsZC10_DiffIR <- subset(introns_ZHF10vsZC10, category == "Diff IR")


#add delta IR ratio values

introns_ZC10vsZC4_DiffIR$deltaIRratio <- diffIR_ZC10vsZC4$deltaIRratio[match(introns_ZC10vsZC4_DiffIR$intron_id, diffIR_ZC10vsZC4$IntronID)]

introns_ZC15vsZC4_DiffIR$deltaIRratio <- diffIR_ZC15vsZC4$deltaIRratio[match(introns_ZC15vsZC4_DiffIR$intron_id, diffIR_ZC15vsZC4$IntronID)]

introns_ZHF10vsZC4_DiffIR$deltaIRratio <- diffIR_ZHF10vsZC4$deltaIRratio[match(introns_ZHF10vsZC4_DiffIR$intron_id, diffIR_ZHF10vsZC4$IntronID)]

introns_ZHF10vsZC10_DiffIR$deltaIRratio <- diffIR_ZHF10vsZC10$deltaIRratio[match(introns_ZHF10vsZC10_DiffIR$intron_id, diffIR_ZHF10vsZC10$IntronID)]


#join tables

introns_final_DiffIR <- do.call("rbind", list(introns_ZC10vsZC4_DiffIR, 
                                              introns_ZC15vsZC4_DiffIR, 
                                              introns_ZHF10vsZC4_DiffIR, 
                                              introns_ZHF10vsZC10_DiffIR))


#add factor

introns_final_DiffIR$nmd <- factor(introns_final_DiffIR$nmd, levels = c("NMD", "no-NMD"))


#plot

introns_final_DiffIR_plot <- ggplot(data = introns_final_DiffIR %>% arrange(desc(differential), desc(nmd)), aes(x = deltaIRratio, y = log2fc)) + 
  xlab(expression(bold(Delta*"IR ratio"))) + 
  ylab("Gene Log2FC") + 
  geom_point(aes(pch = differential, color = nmd), alpha = 0.8, size = 3) + 
  scale_shape_manual(values = c(8, 18)) + 
  scale_color_manual(values = c("#542788", "#E08214")) + 
  facet_wrap(~factor(contrast, levels = c("10vs4 dpf", "15vs4 dpf", "10HFDvs4 dpf", "10HFDvs10 dpf")), strip.position = "top", nrow = 4, ncol = 1) + 
  theme_bw() + 
  theme(panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(), 
        panel.background = element_blank(), 
        axis.line = element_blank(), 
        axis.title = element_text(size = rel(1.2), face = "bold"), 
        axis.text = element_text(size = rel(1)), 
        axis.title.x = element_blank(), 
        legend.position = "none", 
        strip.background = element_blank(), 
        strip.placement = "outside", 
        strip.text.x = element_text(size = rel(1.5)), 
        panel.spacing.y = unit(5, "mm")) + 
  geom_vline(xintercept = 0, linetype = "dashed") + 
  geom_hline(yintercept = 0, linetype = "dashed") + 
  geom_hline(yintercept = 1, linetype = "dashed") + 
  geom_hline(yintercept = -1, linetype = "dashed")


#save plot

#ggsave("D:/PhD thesis/My data/Zebrafish/Paper/IR/nmd_classifier/my_data_zebrafish/figures/my_data_zebrafish_NMD_oneIntron-oneTranscript_DiffIR.pdf", introns_final_DiffIR_plot, width = 3, height = 10.91, units = "in")
#ggsave("D:/PhD thesis/My data/Zebrafish/Paper/IR/nmd_classifier/my_data_zebrafish/figures/my_data_zebrafish_NMD_oneIntron-oneTranscript_DiffIR.png", introns_final_DiffIR_plot, width = 3, height = 10.91, units = "in", dpi = 600)


#save plot with Legend (for Illustrator)

introns_final_DiffIR_plotLegend <- ggplot(data = introns_final_DiffIR %>% arrange(desc(differential), desc(nmd)), aes(x = deltaIRratio, y = log2fc)) + 
  xlab(expression(bold(Delta*"IR ratio"))) + 
  ylab("Gene Log2FC") + 
  geom_point(aes(pch = differential, color = nmd), alpha = 0.8, size = 3) + 
  scale_shape_manual(values = c(8, 18)) + 
  scale_color_manual(values = c("#542788", "#E08214")) + 
  facet_wrap(~factor(contrast, levels = c("10vs4 dpf", "15vs4 dpf", "10HFDvs4 dpf", "10HFDvs10 dpf")), strip.position = "top", nrow = 4, ncol = 1) + 
  theme_bw() + 
  theme(panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(), 
        panel.background = element_blank(), 
        axis.line = element_blank(), 
        axis.title = element_text(size = rel(1.2), face = "bold"), 
        axis.text = element_text(size = rel(1)), 
        axis.title.x = element_blank(), 
        strip.background = element_blank(), 
        strip.placement = "outside", 
        strip.text.x = element_text(size = rel(1.5)), 
        panel.spacing.y = unit(5, "mm")) + 
  geom_vline(xintercept = 0, linetype = "dashed") + 
  geom_hline(yintercept = 0, linetype = "dashed") + 
  geom_hline(yintercept = 1, linetype = "dashed") + 
  geom_hline(yintercept = -1, linetype = "dashed")


#save plot

#ggsave("D:/PhD thesis/My data/Zebrafish/Paper/IR/nmd_classifier/my_data_zebrafish/figures/my_data_zebrafish_NMD_oneIntron-oneTranscript_DiffIR_wLegend.pdf", introns_final_DiffIR_plotLegend, width = 3, height = 10.91, units = "in")
#ggsave("D:/PhD thesis/My data/Zebrafish/Paper/IR/nmd_classifier/my_data_zebrafish/figures/my_data_zebrafish_NMD_oneIntron-oneTranscript_DiffIR_wLegend.png", introns_final_DiffIR_plotLegend, width = 3, height = 10.91, units = "in", dpi = 600)


#analyze proportions of DE and Not DE genes in NMD and no-NMD IR transcripts


#work with No IR, All IR and Diff IR groups


#generate summary table

summary_all <- introns_final %>% 
  mutate(expression = case_when(differential == "Not DE" ~ "Not DE", 
                                differential == "DE" & log2fc > 0 ~ "DE Up", 
                                differential == "DE" & log2fc < 0 ~ "DE Down", 
                                TRUE ~ NA_character_)) %>% 
  count(contrast, category, nmd, expression, name = "count") %>% 
  group_by(contrast, category, nmd) %>% 
  mutate(total = sum(count), 
         proportion = count / total, 
         percentage = proportion * 100) %>% 
  ungroup()


#add factors

summary_all$contrast <- factor(summary_all$contrast, levels = c("10vs4 dpf", 
                                                                "15vs4 dpf", 
                                                                "10HFDvs4 dpf", 
                                                                "10HFDvs10 dpf"))


summary_all$nmd <- factor(summary_all$nmd, levels = c("no-NMD", 
                                                      "NMD"))


summary_all$expression <- factor(summary_all$expression, levels = c("DE Up", 
                                                                    "Not DE", 
                                                                    "DE Down"))


#label only percentages above 1

summary_all <- summary_all %>% 
  mutate(label = ifelse(proportion >= 0.01, 
                        percent(proportion, accuracy = 0.1), 
                        NA))


#generate plot

summary_all_plot <- ggplot(summary_all, aes(x = nmd, y = percentage, fill = expression)) + 
  geom_col(width = 0.7, color = "black", linewidth = 0.2) + 
  geom_text(aes(label = label),
            position = position_stack(vjust = 0.5),
            size = 3) + 
  facet_grid(contrast ~ category) + 
  scale_fill_manual(values = c("DE Up" = "#D6604D", 
                               "Not DE" = "#BDBDBD", 
                               "DE Down" = "#4393C3")) + 
  labs(x = NULL, 
       y = "Percentage (%)", 
       fill = NULL) + 
  theme_bw() + 
  theme(panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(), 
        panel.background = element_blank(), 
        axis.line = element_blank(), 
        axis.title = element_text(size = rel(1.2), face = "bold"), 
        axis.text = element_text(size = rel(1)), 
        axis.title.x = element_blank(), 
        strip.background = element_blank(), 
        strip.placement = "outside", 
        strip.text.x = element_text(size = rel(1.5)), 
        strip.text.y = element_text(size = rel(1.5)), 
        panel.spacing.x = unit(5, "mm"), 
        panel.spacing.y = unit(5, "mm"))


#save plot

#ggsave("D:/PhD thesis/My data/Zebrafish/Paper/IR/nmd_classifier/my_data_zebrafish/figures/my_data_zebrafish_NMD_oneIntron-oneTranscript_proportions_all_categories.pdf", summary_all_plot, width = 6, height = 5.5, units = "in")
#ggsave("D:/PhD thesis/My data/Zebrafish/Paper/IR/nmd_classifier/my_data_zebrafish/figures/my_data_zebrafish_NMD_oneIntron-oneTranscript_proportions_all_categories.png", summary_all_plot, width = 6, height = 5.5, units = "in", dpi = 600)


#work only with Diff IR introns


#generate summary table

summary_diffIR <- introns_final_DiffIR %>% 
  mutate(subsection = case_when(deltaIRratio > 0 & log2fc > 0 & log2fc < 1 ~ "Q1.1", 
                                deltaIRratio > 0 & log2fc >= 1 ~ "Q1.2", 
                                deltaIRratio < 0 & log2fc > 0 & log2fc < 1 ~ "Q2.1", 
                                deltaIRratio < 0 & log2fc >= 1 ~ "Q2.2", 
                                deltaIRratio < 0 & log2fc < 0 & log2fc > -1 ~ "Q3.1", 
                                deltaIRratio < 0 & log2fc <= -1 ~ "Q3.2", 
                                deltaIRratio > 0 & log2fc < 0 & log2fc > -1 ~"Q4.1", 
                                deltaIRratio > 0 & log2fc <= -1 ~ "Q4.2", 
                                TRUE ~ NA_character_)) %>% 
  count(contrast, subsection, nmd, name = "count") %>% 
  group_by(contrast, subsection) %>% 
  mutate(total = sum(count), 
         proportion = count / total, 
         percentage = proportion * 100) %>% 
  ungroup()


#add factors

summary_diffIR$contrast <- factor(summary_diffIR$contrast, levels = c("10vs4 dpf", 
                                                                      "15vs4 dpf", 
                                                                      "10HFDvs4 dpf", 
                                                                      "10HFDvs10 dpf"))


summary_diffIR$subsection <- factor(summary_diffIR$subsection, levels = rev(c("Q1.1", "Q1.2", 
                                                                              "Q2.1", "Q2.2", 
                                                                              "Q3.1", "Q3.2", 
                                                                              "Q4.1", "Q4.2")))


summary_diffIR$nmd <- factor(summary_diffIR$nmd, levels = c("NMD", "no-NMD"))


#generate plot

summary_diffIR_plot <- ggplot(summary_diffIR, aes(x = nmd, y = subsection, fill = proportion)) + 
  geom_tile(color = "white", linewidth = 0.3) + 
  geom_text(aes(label = percent(proportion, accuracy = 1)), size = 3) + 
  facet_wrap(~ contrast) + 
  scale_fill_gradient(low = "white", high = "#4C7F8C", 
                      labels = percent_format(accuracy = 1), 
                      limits = c(0, 1)) + 
  labs(x = NULL, 
       y = NULL, 
       fill = "Introns (%)") + 
  theme_bw() + 
  theme(panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(), 
        panel.background = element_blank(), 
        axis.line = element_blank(), 
        axis.title = element_text(size = rel(1.2), face = "bold"), 
        axis.text = element_text(size = rel(1)), 
        axis.title.x = element_blank(), 
        strip.background = element_blank(), 
        strip.placement = "outside", 
        strip.text.x = element_text(size = rel(1.5)), 
        strip.text.y = element_text(size = rel(1.5)), 
        panel.spacing.x = unit(5, "mm"), 
        panel.spacing.y = unit(5, "mm"))


#save plot

#ggsave("D:/PhD thesis/My data/Zebrafish/Paper/IR/nmd_classifier/my_data_zebrafish/figures/my_data_zebrafish_NMD_oneIntron-oneTranscript_proportions_DiffIR.pdf", summary_diffIR_plot, width = 6, height = 5.5, units = "in")
#ggsave("D:/PhD thesis/My data/Zebrafish/Paper/IR/nmd_classifier/my_data_zebrafish/figures/my_data_zebrafish_NMD_oneIntron-oneTranscript_proportions_DiffIR.png", summary_diffIR_plot, width = 6, height = 5.5, units = "in", dpi = 600)


#new plot suggestions


#Figs 4B, S4B, and S5

#add factors

introns_final$contrast <- factor(introns_final$contrast, levels = c("10vs4 dpf", 
                                                                    "15vs4 dpf", 
                                                                    "10HFDvs4 dpf", 
                                                                    "10HFDvs10 dpf"))


introns_final$nmd <- factor(introns_final$nmd, levels = c("no-NMD", 
                                                          "NMD"))


#modify differential column: DE Up, Not DE, DE Down

introns_final$differential <- as.character(introns_final$differential)

introns_final <- introns_final %>% 
  mutate(differential = ifelse(differential == "DE" & log2fc > 1, "DE Up", differential)) %>% 
  mutate(differential = ifelse(differential == "DE" & log2fc < -1, "DE Down", differential))

introns_final$differential <- factor(introns_final$differential, levels = c("DE Up", 
                                                                            "DE Down", 
                                                                            "Not DE"))


#Violin plots

introns_final_plot_v2 <- ggplot(data = introns_final %>% arrange(desc(differential)), aes(x = nmd, y = log2fc)) + 
  geom_violin(aes(color = nmd), 
              lwd = 1, width = 0.8) + 
  scale_color_manual(name = "nmd", 
                     values = c("no-NMD" = "gray65", "NMD" = "gray65")) + 
  new_scale_color() + 
  geom_point(aes(group = interaction(category, nmd), 
                 color = differential), 
             position = position_jitterdodge(jitter.width = 0.15, 
                                             dodge.width = 0.9), 
             alpha = 0.7, size = 1.5) + 
  scale_color_manual(name = "differential", 
                     values = c("DE Up"   = "#C95A44", 
                                "Not DE"  = "#6E6E6E", 
                                "DE Down" = "#0073C2")) + 
  facet_grid(contrast ~ category) + 
  theme_bw() + 
  theme(panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(), 
        panel.background = element_blank(), 
        axis.line = element_blank(), 
        axis.title = element_text(size = rel(1.2), face = "bold"), 
        axis.text = element_text(size = rel(1)), 
        axis.title.x = element_blank(), 
        strip.background = element_blank(), 
        strip.placement = "outside", 
        strip.text.x = element_text(size = rel(1.5)), 
        strip.text.y = element_text(size = rel(1.5)), 
        panel.spacing.x = unit(5, "mm"), 
        panel.spacing.y = unit(5, "mm"), 
        legend.position = "none") + 
  ylab("Gene Log2FC") + 
  geom_hline(yintercept = 0, linetype = "dashed")


#save plot

#ggsave("D:/PhD thesis/My data/Zebrafish/Paper/IR/nmd_classifier/my_data_zebrafish/figures/my_data_zebrafish_NMD_oneIntron-oneTranscript_mainFig_v2.pdf", introns_final_plot_v2, width = 5, height = 10.91, units = "in")
#ggsave("D:/PhD thesis/My data/Zebrafish/Paper/IR/nmd_classifier/my_data_zebrafish/figures/my_data_zebrafish_NMD_oneIntron-oneTranscript_mainFig_v2.png", introns_final_plot_v2, width = 5, height = 10.91, units = "in", dpi = 600)


#save copy with legend

introns_final_plot_v2wL <- ggplot(data = introns_final %>% arrange(desc(differential)), aes(x = nmd, y = log2fc)) + 
  geom_violin(aes(color = nmd), 
              lwd = 1, width = 0.8) + 
  scale_color_manual(name = "nmd", 
                     values = c("no-NMD" = "gray65", "NMD" = "gray65")) + 
  new_scale_color() + 
  geom_point(aes(group = interaction(category, nmd), 
                 color = differential), 
             position = position_jitterdodge(jitter.width = 0.15, 
                                             dodge.width = 0.9), 
             alpha = 0.7, size = 1.5) + 
  scale_color_manual(name = "differential", 
                     values = c("DE Up" = "#D6604D", 
                                "Not DE" = "#6E6E6E", 
                                "DE Down" = "#4393C3")) + 
  facet_grid(contrast ~ category) + 
  theme_bw() + 
  theme(panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(), 
        panel.background = element_blank(), 
        axis.line = element_blank(), 
        axis.title = element_text(size = rel(1.2), face = "bold"), 
        axis.text = element_text(size = rel(1)), 
        axis.title.x = element_blank(), 
        strip.background = element_blank(), 
        strip.placement = "outside", 
        strip.text.x = element_text(size = rel(1.5)), 
        strip.text.y = element_text(size = rel(1.5)), 
        panel.spacing.x = unit(5, "mm"), 
        panel.spacing.y = unit(5, "mm")) + 
  ylab("Gene Log2FC") + 
  geom_hline(yintercept = 0, linetype = "dashed")


#save plot

#ggsave("D:/PhD thesis/My data/Zebrafish/Paper/IR/nmd_classifier/my_data_zebrafish/figures/my_data_zebrafish_NMD_oneIntron-oneTranscript_mainFig_v2_wLegend.pdf", introns_final_plot_v2wL, width = 5, height = 10.91, units = "in")
#ggsave("D:/PhD thesis/My data/Zebrafish/Paper/IR/nmd_classifier/my_data_zebrafish/figures/my_data_zebrafish_NMD_oneIntron-oneTranscript_mainFig_v2_wLegend.png", introns_final_plot_v2wL, width = 5, height = 10.91, units = "in", dpi = 600)


#Bar plots

summary_all_plot_v2 <- ggplot(summary_all, aes(x = nmd, y = percentage, fill = expression)) + 
  geom_col(width = 0.7, color = "black", linewidth = 0.2, alpha = 0.7) + 
  geom_text(aes(label = label),
            position = position_stack(vjust = 0.5),
            size = 3) + 
  facet_grid(contrast ~ category) + 
  scale_fill_manual(values = c("DE Up" = "#D6604D", 
                               "Not DE" = "#6E6E6E", 
                               "DE Down" = "#4393C3")) + 
  labs(x = NULL, 
       y = "Percentage (%)", 
       fill = NULL) + 
  theme_bw() + 
  theme(panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(), 
        panel.background = element_blank(), 
        axis.line = element_blank(), 
        axis.title = element_text(size = rel(1.2), face = "bold"), 
        axis.text = element_text(size = rel(1)), 
        axis.title.x = element_blank(), 
        strip.background = element_blank(), 
        strip.placement = "outside", 
        strip.text.x = element_text(size = rel(1.5)), 
        strip.text.y = element_text(size = rel(1.5)), 
        panel.spacing.x = unit(5, "mm"), 
        panel.spacing.y = unit(5, "mm"), 
        legend.position = "none")


#save plot

#ggsave("D:/PhD thesis/My data/Zebrafish/Paper/IR/nmd_classifier/my_data_zebrafish/figures/my_data_zebrafish_NMD_oneIntron-oneTranscript_proportions_all_categories_v2.pdf", summary_all_plot_v2, width = 5.08, height = 10.91, units = "in")
#ggsave("D:/PhD thesis/My data/Zebrafish/Paper/IR/nmd_classifier/my_data_zebrafish/figures/my_data_zebrafish_NMD_oneIntron-oneTranscript_proportions_all_categories_v2.png", summary_all_plot_v2, width = 5.08, height = 10.91, units = "in", dpi = 600)


#save copy with legend

summary_all_plot_v2wL <- ggplot(summary_all, aes(x = nmd, y = percentage, fill = expression)) + 
  geom_col(width = 0.7, color = "black", linewidth = 0.2, alpha = 0.7) + 
  geom_text(aes(label = label),
            position = position_stack(vjust = 0.5),
            size = 3) + 
  facet_grid(contrast ~ category) + 
  scale_fill_manual(values = c("DE Up" = "#D6604D", 
                               "Not DE" = "#6E6E6E", 
                               "DE Down" = "#4393C3")) + 
  labs(x = NULL, 
       y = "Percentage (%)", 
       fill = NULL) + 
  theme_bw() + 
  theme(panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(), 
        panel.background = element_blank(), 
        axis.line = element_blank(), 
        axis.title = element_text(size = rel(1.2), face = "bold"), 
        axis.text = element_text(size = rel(1)), 
        axis.title.x = element_blank(), 
        strip.background = element_blank(), 
        strip.placement = "outside", 
        strip.text.x = element_text(size = rel(1.5)), 
        strip.text.y = element_text(size = rel(1.5)), 
        panel.spacing.x = unit(5, "mm"), 
        panel.spacing.y = unit(5, "mm"))


#save plot

#ggsave("D:/PhD thesis/My data/Zebrafish/Paper/IR/nmd_classifier/my_data_zebrafish/figures/my_data_zebrafish_NMD_oneIntron-oneTranscript_proportions_all_categories_v2_wLegend.pdf", summary_all_plot_v2wL, width = 5.08, height = 10.91, units = "in")
#ggsave("D:/PhD thesis/My data/Zebrafish/Paper/IR/nmd_classifier/my_data_zebrafish/figures/my_data_zebrafish_NMD_oneIntron-oneTranscript_proportions_all_categories_v2_wLegend.png", summary_all_plot_v2wL, width = 5.08, height = 10.91, units = "in", dpi = 600)


#final plot

#Figs 4B and S4B

introns_final_plot_v3 <- ggplot(data = introns_final %>% arrange(desc(differential)), aes(x = nmd, y = log2fc)) + 
  geom_violin(aes(color = nmd), 
              lwd = 1, width = 0.8) + 
  scale_color_manual(name = "nmd", 
                     values = c("no-NMD" = "gray65", "NMD" = "gray65")) + 
  new_scale_color() + 
  geom_point(aes(group = interaction(category, nmd), 
                 color = differential), 
             position = position_jitterdodge(jitter.width = 0.15, 
                                             dodge.width = 0.9), 
             alpha = 0.7, size = 1.5) + 
  scale_color_manual(name = "differential", 
                     values = c("DE Up" = "#C95A44", 
                                "Not DE" = "#6E6E6E", 
                                "DE Down" = "#0073C2")) + 
  facet_grid(contrast ~ category) + 
  theme_bw() + 
  theme(panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(), 
        panel.background = element_blank(), 
        axis.line = element_blank(), 
        axis.title = element_text(size = rel(1.2), face = "bold"), 
        axis.text = element_text(size = rel(1)), 
        axis.title.x = element_blank(), 
        strip.background = element_blank(), 
        strip.placement = "outside", 
        strip.text.x = element_text(size = rel(1.5)), 
        strip.text.y = element_text(size = rel(1.5)), 
        panel.spacing.x = unit(5, "mm"), 
        panel.spacing.y = unit(5, "mm"), 
        legend.position = "none") + 
  ylab("Gene Log2FC") + 
  geom_hline(yintercept = 0, linetype = "dashed")


#save plot

#ggsave("D:/PhD thesis/My data/Zebrafish/Paper/IR/nmd_classifier/my_data_zebrafish/figures/my_data_zebrafish_NMD_oneIntron-oneTranscript_mainFig_v3.pdf", introns_final_plot_v3, width = 8.93, height = 10.91, units = "in")
#ggsave("D:/PhD thesis/My data/Zebrafish/Paper/IR/nmd_classifier/my_data_zebrafish/figures/my_data_zebrafish_NMD_oneIntron-oneTranscript_mainFig_v3.png", introns_final_plot_v3, width = 8.93, height = 10.91, units = "in", dpi = 600)


#save copy with legend

introns_final_plot_v3wL <- ggplot(data = introns_final %>% arrange(desc(differential)), aes(x = nmd, y = log2fc)) + 
  geom_violin(aes(color = nmd), 
              lwd = 1, width = 0.8) + 
  scale_color_manual(name = "nmd", 
                     values = c("no-NMD" = "gray65", "NMD" = "gray65")) + 
  new_scale_color() + 
  geom_point(aes(group = interaction(category, nmd), 
                 color = differential), 
             position = position_jitterdodge(jitter.width = 0.15, 
                                             dodge.width = 0.9), 
             alpha = 0.7, size = 1.5) + 
  scale_color_manual(name = "differential", 
                     values = c("DE Up" = "#C95A44", 
                                "Not DE" = "#6E6E6E", 
                                "DE Down" = "#0073C2")) + 
  facet_grid(contrast ~ category) + 
  theme_bw() + 
  theme(panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(), 
        panel.background = element_blank(), 
        axis.line = element_blank(), 
        axis.title = element_text(size = rel(1.2), face = "bold"), 
        axis.text = element_text(size = rel(1)), 
        axis.title.x = element_blank(), 
        strip.background = element_blank(), 
        strip.placement = "outside", 
        strip.text.x = element_text(size = rel(1.5)), 
        strip.text.y = element_text(size = rel(1.5)), 
        panel.spacing.x = unit(5, "mm"), 
        panel.spacing.y = unit(5, "mm")) + 
  ylab("Gene Log2FC") + 
  geom_hline(yintercept = 0, linetype = "dashed")


#save plot

#ggsave("D:/PhD thesis/My data/Zebrafish/Paper/IR/nmd_classifier/my_data_zebrafish/figures/my_data_zebrafish_NMD_oneIntron-oneTranscript_mainFig_v3_wLegend.pdf", introns_final_plot_v3wL, width = 8.93, height = 10.91, units = "in")
#ggsave("D:/PhD thesis/My data/Zebrafish/Paper/IR/nmd_classifier/my_data_zebrafish/figures/my_data_zebrafish_NMD_oneIntron-oneTranscript_mainFig_v3_wLegend.png", introns_final_plot_v3wL, width = 8.93, height = 10.91, units = "in", dpi = 600)


#statistical analysis

#10 vs 4 dpf
diffIR_10vs4dpf_summary <- data.frame(class = c("no-NMD", "NMD"), 
                                      total = c(length(introns_final_DiffIR$intron_id[introns_final_DiffIR$contrast == "10vs4 dpf" & introns_final_DiffIR$nmd == "no-NMD"]), 
                                                length(introns_final_DiffIR$intron_id[introns_final_DiffIR$contrast == "10vs4 dpf" & introns_final_DiffIR$nmd == "NMD"])), 
                                      down = c(length(introns_final_DiffIR$intron_id[introns_final_DiffIR$contrast == "10vs4 dpf" & introns_final_DiffIR$nmd == "no-NMD" & introns_final_DiffIR$differential == "DE" & introns_final_DiffIR$log2fc < -1]), 
                                             length(introns_final_DiffIR$intron_id[introns_final_DiffIR$contrast == "10vs4 dpf" & introns_final_DiffIR$nmd == "NMD" & introns_final_DiffIR$differential == "DE" & introns_final_DiffIR$log2fc < -1])))


diffIR_10vs4dpf_summary$down_proportion <- (diffIR_10vs4dpf_summary$down * 100) / diffIR_10vs4dpf_summary$total

diffIR_10vs4dpf_summary$not_down <- diffIR_10vs4dpf_summary$total - diffIR_10vs4dpf_summary$down

diffIR_10vs4dpf_summary$not_down_proportion <- 100 - diffIR_10vs4dpf_summary$down_proportion

rownames(diffIR_10vs4dpf_summary) <- diffIR_10vs4dpf_summary$class
diffIR_10vs4dpf_summary_NMDvsnoNMD <- diffIR_10vs4dpf_summary[, c(3, 5)]


#conduct chi-square test
print(chisq.test(diffIR_10vs4dpf_summary_NMDvsnoNMD))


#15 vs 4 dpf
diffIR_15vs4dpf_summary <- data.frame(class = c("no-NMD", "NMD"), 
                                      total = c(length(introns_final_DiffIR$intron_id[introns_final_DiffIR$contrast == "15vs4 dpf" & introns_final_DiffIR$nmd == "no-NMD"]), 
                                                length(introns_final_DiffIR$intron_id[introns_final_DiffIR$contrast == "15vs4 dpf" & introns_final_DiffIR$nmd == "NMD"])), 
                                      down = c(length(introns_final_DiffIR$intron_id[introns_final_DiffIR$contrast == "15vs4 dpf" & introns_final_DiffIR$nmd == "no-NMD" & introns_final_DiffIR$differential == "DE" & introns_final_DiffIR$log2fc < -1]), 
                                               length(introns_final_DiffIR$intron_id[introns_final_DiffIR$contrast == "15vs4 dpf" & introns_final_DiffIR$nmd == "NMD" & introns_final_DiffIR$differential == "DE" & introns_final_DiffIR$log2fc < -1])))


diffIR_15vs4dpf_summary$down_proportion <- (diffIR_15vs4dpf_summary$down * 100) / diffIR_15vs4dpf_summary$total

diffIR_15vs4dpf_summary$not_down <- diffIR_15vs4dpf_summary$total - diffIR_15vs4dpf_summary$down

diffIR_15vs4dpf_summary$not_down_proportion <- 100 - diffIR_15vs4dpf_summary$down_proportion

rownames(diffIR_15vs4dpf_summary) <- diffIR_15vs4dpf_summary$class
diffIR_15vs4dpf_summary_NMDvsnoNMD <- diffIR_15vs4dpf_summary[, c(3, 5)]


#conduct chi-square test
print(chisq.test(diffIR_15vs4dpf_summary_NMDvsnoNMD))


#generate final supplemental table 14


#add gene descriptions

introns_final_DiffIR$description <- dgea_ZC10vsZC4$Description[match(introns_final_DiffIR$gene_id, dgea_ZC10vsZC4$Geneid)]

#final table structure

table_S14 <- introns_final_DiffIR %>% 
  select(intron_id, gene_id, gene_name, description, category, ir_id, class, nmd, transcript_tpm, log2fc, differential, contrast, deltaIRratio) %>% 
  rename(Intron_ID = intron_id, 
         Gene_ID = gene_id, 
         Gene_Name = gene_name, 
         Description = description, 
         IR_Transcript = ir_id, 
         Intron_Position = class, 
         Classification = nmd, 
         Transcript_TPM = transcript_tpm, 
         Gene_Log2FC = log2fc, 
         Differential = differential, 
         Contrast = contrast, 
         delta_IRratio = deltaIRratio)


#save final table
table_S14 <- list("10vs4 dpf" = table_S14[table_S14$Contrast == "10vs4 dpf", ], 
                  "15vs4 dpf" = table_S14[table_S14$Contrast == "15vs4 dpf", ], 
                  "10HFDvs4 dpf" = table_S14[table_S14$Contrast == "10HFDvs4 dpf", ], 
                  "10HFDvs10 dpf" = table_S14[table_S14$Contrast == "10HFDvs10 dpf", ])


write.xlsx(table_S14, file = "D:/PhD thesis/My data/Zebrafish/Paper/Supplemental tables/Supplemental Tables/Table_S14.xlsx", asTable = T)

