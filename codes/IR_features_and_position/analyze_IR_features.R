#zebrafish data
#this code includes the following analyses:

#length of IR genes
#transcript levels of IR genes
#length of retained introns
#GC content of retained introns
#splice site strength of retained introns

library(plyr)
library(tidyverse)
library(ggsci)
library(GenomicFeatures)
library(scales)


# (1) load data ------------------------------------------------------------

#(1.1) load lists of IR events per sample

#4 dpf
ZC41_ir <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/IR events/Zebrafish 4dpf_1-ZC41 retained introns.txt", header = TRUE, sep = "\t")
ZC42_ir <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/IR events/Zebrafish 4dpf_2-ZC42 retained introns.txt", header = TRUE, sep = "\t")
ZC43_ir <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/IR events/Zebrafish 4dpf_3-ZC43 retained introns.txt", header = TRUE, sep = "\t")

#10 dpf
ZC101_ir <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/IR events/Zebrafish 10dpf_1-ZC101 retained introns.txt", header = TRUE, sep = "\t")
ZC102_ir <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/IR events/Zebrafish 10dpf_2-ZC102 retained introns.txt", header = TRUE, sep = "\t")
ZC103_ir <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/IR events/Zebrafish 10dpf_3-ZC103 retained introns.txt", header = TRUE, sep = "\t")

#15 dpf
ZC151_ir <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/IR events/Zebrafish 15dpf_1-ZC151 retained introns.txt", header = TRUE, sep = "\t")
ZC152_ir <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/IR events/Zebrafish 15dpf_2-ZC152 retained introns.txt", header = TRUE, sep = "\t")
ZC153_ir <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/IR events/Zebrafish 15dpf_3-ZC153 retained introns.txt", header = TRUE, sep = "\t")


#(1.2) load lists of retained introns per group

#4 dpf
ZC4_ir <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/IR events/Zebrafish 4dpf-ZC4 ALL retained introns.txt", header = TRUE, sep = "\t")

#10 dpf
ZC10_ir <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/IR events/Zebrafish 10dpf-ZC10 ALL retained introns.txt", header = TRUE, sep = "\t")

#15 dpf
ZC15_ir <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/IR events/Zebrafish 15dpf-ZC15 ALL retained introns.txt", header = TRUE, sep = "\t")


#(1.3) load lists of non-retained introns per group

#4 dpf
ZC4_no_ir <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/IR events/Zebrafish 4dpf-ZC4 non-retained introns.txt", header = TRUE, sep = "\t")

#10 dpf
ZC10_no_ir <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/IR events/Zebrafish 10dpf-ZC10 non-retained introns.txt", header = TRUE, sep = "\t")

#15 dpf
ZC15_no_ir <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/IR events/Zebrafish 15dpf-ZC15 non-retained introns.txt", header = TRUE, sep = "\t")


#(1.4) load FPKM data

#FPKM values for all samples
fpkm_per_sample <- read.delim("D:/PhD thesis/My data/Zebrafish/Analyses/DESeq2/FPKM/Zebrafish-FPKM-values-all-genes.txt", header = TRUE, sep = "\t")

#calculate mean FPKM values per group
fpkm_per_group <- fpkm_per_sample

#4 dpf
fpkm_per_group$ZC4 <- rowMeans(fpkm_per_group[, c(2:4)])

#10 dpf
fpkm_per_group$ZC10 <- rowMeans(fpkm_per_group[, c(5:7)])

#15 dpf
fpkm_per_group$ZC15 <- rowMeans(fpkm_per_group[, c(8:10)])

#only keep the mean FPKM values
fpkm_per_group <- fpkm_per_group[, c(1, 14:16)]


# (2) analyze gene lengths and transcript levels ----------------------------------------------------

#gene lengths will be obtained using biomart

#(2.1) retrieve start and end coordinates of all genes showing FPKM > 1

#set ENSEMBL version
biomaRt::listEnsembl(version = 102)

ensembl <- biomaRt::useEnsembl(biomart = "genes")

biomaRt::searchDatasets(mart = ensembl, pattern = "drerio") #drerio_gene_ensembl

ensembl102 <- biomaRt::useEnsembl(biomart = "genes", 
                                  dataset = "drerio_gene_ensembl",
                                  version = 102)

#filter type
filterType <- "ensembl_gene_id"

#filter values

#4 dpf
filterValues_4dpf <- unique(c(fpkm_per_sample$Geneid[fpkm_per_sample$ZC41 > 1], 
                              fpkm_per_sample$Geneid[fpkm_per_sample$ZC42 > 1], 
                              fpkm_per_sample$Geneid[fpkm_per_sample$ZC43 > 1])) #19596

#10 dpf
filterValues_10dpf <- unique(c(fpkm_per_sample$Geneid[fpkm_per_sample$ZC101 > 1], 
                               fpkm_per_sample$Geneid[fpkm_per_sample$ZC102 > 1], 
                               fpkm_per_sample$Geneid[fpkm_per_sample$ZC103 > 1])) #19421

#15 dpf
filterValues_15dpf <- unique(c(fpkm_per_sample$Geneid[fpkm_per_sample$ZC151 > 1], 
                               fpkm_per_sample$Geneid[fpkm_per_sample$ZC152 > 1], 
                               fpkm_per_sample$Geneid[fpkm_per_sample$ZC153 > 1])) #19571

#set the list of attributes
attributeNames <- c("ensembl_gene_id", "start_position", "end_position")

#run the query

#4 dpf
gene_lengths_4dpf <- biomaRt::getBM(attributes = attributeNames, 
                                    filters = filterType, 
                                    values = filterValues_4dpf, 
                                    mart = ensembl102)

#calculate gene lengths (4 dpf)
gene_lengths_4dpf$length <- gene_lengths_4dpf$end_position - gene_lengths_4dpf$start_position

#10 dpf
gene_lengths_10dpf <- biomaRt::getBM(attributes = attributeNames, 
                                     filters = filterType, 
                                     values = filterValues_10dpf, 
                                     mart = ensembl102)

#calculate gene lengths (10 dpf)
gene_lengths_10dpf$length <- gene_lengths_10dpf$end_position - gene_lengths_10dpf$start_position

#15 dpf
gene_lengths_15dpf <- biomaRt::getBM(attributes = attributeNames, 
                                     filters = filterType, 
                                     values = filterValues_15dpf, 
                                     mart = ensembl102)

#calculate gene lengths (15 dpf)
gene_lengths_15dpf$length <- gene_lengths_15dpf$end_position - gene_lengths_15dpf$start_position


#(2.2) identify genes without introns

#note: some genes with FPKM > 1 are one-exon genes, only genes with introns will be analyzed

#generate TxDb object
gtf <- makeTxDbFromGFF("D:/PhD thesis/My data/Zebrafish/GTF ENSEMBL 102/Danio_rerio.GRCz11.102.gtf")

#transcripts per gene
txs <- transcriptsBy(gtf, by = "gene") %>% 
  as.data.frame()

#introns per transcript
introns <- intronsByTranscript(gtf, use.names = T) %>% 
  as.data.frame()

#associate the transcripts with their respective genes
introns$Geneid <- txs$group_name[match(introns$group_name, txs$tx_name)]


#(2.3) gene length analysis

#keep only genes with introns

#4 dpf
gene_lengths_4dpf <- gene_lengths_4dpf[gene_lengths_4dpf$ensembl_gene_id %in% introns$Geneid, ] #18978

#10 dpf
gene_lengths_10dpf <- gene_lengths_10dpf[gene_lengths_10dpf$ensembl_gene_id %in% introns$Geneid, ] #18765

#15 dpf
gene_lengths_15dpf <- gene_lengths_15dpf[gene_lengths_15dpf$ensembl_gene_id %in% introns$Geneid, ] #18868

#label genes that retain introns

#4 dpf
gene_lengths_4dpf <- gene_lengths_4dpf %>% 
  mutate(IR = ensembl_gene_id %in% unique(ZC4_ir$Geneid))

#assign factors
gene_lengths_4dpf$IR <- factor(gene_lengths_4dpf$IR, levels = c("FALSE", "TRUE"))
levels(gene_lengths_4dpf$IR) <- c("NO IR", "IR")

#add age label
gene_lengths_4dpf$age <- "4 dpf"


#10 dpf
gene_lengths_10dpf <- gene_lengths_10dpf %>% 
  mutate(IR = ensembl_gene_id %in% unique(ZC10_ir$Geneid))

#assign factors
gene_lengths_10dpf$IR <- factor(gene_lengths_10dpf$IR, levels = c("FALSE", "TRUE"))
levels(gene_lengths_10dpf$IR) <- c("NO IR", "IR")

#add age label
gene_lengths_10dpf$age <- "10 dpf"


#15 dpf
gene_lengths_15dpf <- gene_lengths_15dpf %>% 
  mutate(IR = ensembl_gene_id %in% unique(ZC15_ir$Geneid))

#assign factors
gene_lengths_15dpf$IR <- factor(gene_lengths_15dpf$IR, levels = c("FALSE", "TRUE"))
levels(gene_lengths_15dpf$IR) <- c("NO IR", "IR")

#add age label
gene_lengths_15dpf$age <- "15 dpf"

#join all tables
gene_lengths_all <- do.call("rbind", list(gene_lengths_4dpf, gene_lengths_10dpf, gene_lengths_15dpf))


#generate gene lengths plot

#calculate mean gene length values per age and intron group
gene_lengths_stat <- ddply(gene_lengths_all, c("IR", "age"), summarise, grp.mean=mean(length))

gene_lengths_plot <- ggplot(data = gene_lengths_all, aes(x = IR, y = length, fill = IR)) + 
  geom_violin(width = 0.6, lwd = 0.3) + 
  geom_point(data = gene_lengths_stat, aes(x = IR, y = grp.mean), color = "white", size = 0.8) + 
  facet_wrap(~factor(age, levels = c("4 dpf", "10 dpf", "15 dpf")), strip.position = "top", nrow = 1, ncol = 3) + 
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
        panel.spacing.x = unit(5, "mm")) + 
  ylab("Gene length (bp)") + 
  scale_fill_manual(values = c('#868686', '#0073C2')) + 
  geom_hline(data = gene_lengths_stat, aes(yintercept = grp.mean, linetype = IR), lwd = 0.3) + 
  scale_y_log10(limits=c(10^1, 10^6.5), breaks=10^(1:6), labels = trans_format("log10", math_format(10^.x)))

#save plots
#ggsave("D:/PhD thesis/My data/Zebrafish/Paper/IR/Figures/Zebrafish-gene-lengths-IR-vs-NOIR.pdf", gene_lengths_plot, width = 4, height = 2.3, units = "in")
#ggsave("D:/PhD thesis/My data/Zebrafish/Paper/IR/Figures/Zebrafish-gene-lengths-IR-vs-NOIR.png", gene_lengths_plot, width = 4, height = 2.3, units = "in", dpi = 600)


#statistical analysis for gene lengths

#4 dpf

#mean gene length
mean(gene_lengths_4dpf$length[gene_lengths_4dpf$IR == "IR"]) #38749.36
mean(gene_lengths_4dpf$length[gene_lengths_4dpf$IR == "NO IR"]) #35915.86

#median gene length
median(gene_lengths_4dpf$length[gene_lengths_4dpf$IR == "IR"]) #20444
median(gene_lengths_4dpf$length[gene_lengths_4dpf$IR == "NO IR"]) #16948

wilcox.test(length ~ IR, 
            data = gene_lengths_4dpf, 
            exact = FALSE) #p-value = 1.918e-12


#10 dpf

#mean gene length
mean(gene_lengths_10dpf$length[gene_lengths_10dpf$IR == "IR"]) #40116.43
mean(gene_lengths_10dpf$length[gene_lengths_10dpf$IR == "NO IR"]) #34966.28

#median gene length
median(gene_lengths_10dpf$length[gene_lengths_10dpf$IR == "IR"]) #20914
median(gene_lengths_10dpf$length[gene_lengths_10dpf$IR == "NO IR"]) #16341

wilcox.test(length ~ IR, 
            data = gene_lengths_10dpf, 
            exact = FALSE) #p-value < 2.2e-16


#15 dpf

#mean gene length
mean(gene_lengths_15dpf$length[gene_lengths_15dpf$IR == "IR"]) #37622.25
mean(gene_lengths_15dpf$length[gene_lengths_15dpf$IR == "NO IR"]) #35445.17

#median gene length
median(gene_lengths_15dpf$length[gene_lengths_15dpf$IR == "IR"]) #19697
median(gene_lengths_15dpf$length[gene_lengths_15dpf$IR == "NO IR"]) #16427

wilcox.test(length ~ IR, 
            data = gene_lengths_15dpf, 
            exact = FALSE) #p-value < 2.2e-16


#(2.4) transcript levels analysis

#generate final tables

#4 dpf
ZC4_genes <- data.frame(Geneid = unique(c(fpkm_per_sample$Geneid[fpkm_per_sample$ZC41 > 1], 
                                          fpkm_per_sample$Geneid[fpkm_per_sample$ZC42 > 1], 
                                          fpkm_per_sample$Geneid[fpkm_per_sample$ZC43 > 1])), 
                        group = "4 dpf") %>% 
  mutate(IR = Geneid %in% ZC4_ir$Geneid) %>% 
  left_join(fpkm_per_group[, c(1, 2)], by = "Geneid")

names(ZC4_genes)[4] <- "FPKM"


#10 dpf
ZC10_genes <- data.frame(Geneid = unique(c(fpkm_per_sample$Geneid[fpkm_per_sample$ZC101 > 1], 
                                           fpkm_per_sample$Geneid[fpkm_per_sample$ZC102 > 1], 
                                           fpkm_per_sample$Geneid[fpkm_per_sample$ZC103 > 1])), 
                         group = "10 dpf") %>% 
  mutate(IR = Geneid %in% ZC10_ir$Geneid) %>% 
  left_join(fpkm_per_group[, c(1, 3)], by = "Geneid")

names(ZC10_genes)[4] <- "FPKM"


#15 dpf
ZC15_genes <- data.frame(Geneid = unique(c(fpkm_per_sample$Geneid[fpkm_per_sample$ZC151 > 1], 
                                           fpkm_per_sample$Geneid[fpkm_per_sample$ZC152 > 1], 
                                           fpkm_per_sample$Geneid[fpkm_per_sample$ZC153 > 1])), 
                         group = "15 dpf") %>% 
  mutate(IR = Geneid %in% ZC15_ir$Geneid) %>% 
  left_join(fpkm_per_group[, c(1, 4)], by = "Geneid")

names(ZC15_genes)[4] <- "FPKM"


#join all tables
all_genes <- do.call("rbind", list(ZC4_genes, ZC10_genes, ZC15_genes))

#keep only genes with introns
all_genes <- all_genes[all_genes$Geneid %in% introns$Geneid, ]

#assign factors
all_genes$IR <- factor(all_genes$IR, levels = c("FALSE", "TRUE"))
levels(all_genes$IR) <- c("NO IR", "IR")


#generate plot

#calculate mean values per age and intron group
fpkm_stat <- ddply(all_genes, c("IR", "group"), summarise, grp.mean=mean(FPKM))

gene_fpkm_plot <- ggplot(data = all_genes, aes(x = IR, y = FPKM, fill = IR)) + 
  geom_violin(width = 0.6, lwd = 0.3) + 
  geom_point(data = fpkm_stat, aes(x = IR, y = grp.mean), color = "white", size = 0.8) + 
  facet_wrap(~factor(group, levels = c("4 dpf", "10 dpf", "15 dpf")), strip.position = "top", nrow = 1, ncol = 3) + 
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
        panel.spacing.x = unit(5, "mm")) + 
  ylab("Gene FPKM") + 
  scale_fill_manual(values = c('#868686', '#0073C2')) + 
  geom_hline(data = fpkm_stat, aes(yintercept = grp.mean, linetype = IR), lwd = 0.3) + 
  scale_y_log10(limits=c(10^-1, 10^4.5), breaks=10^(-1:4), labels = trans_format("log10", math_format(10^.x)))


#save plots
#ggsave("D:/PhD thesis/My data/Zebrafish/Paper/IR/Figures/Zebrafish-gene-FPKM-IR-vs-NOIR.pdf", gene_fpkm_plot, width = 4, height = 2.3, units = "in")
#ggsave("D:/PhD thesis/My data/Zebrafish/Paper/IR/Figures/Zebrafish-gene-FPKM-IR-vs-NOIR.png", gene_fpkm_plot, width = 4, height = 2.3, units = "in", dpi = 600)


#statistical analysis for gene FPKM values

#4 dpf

#mean gene FPKM
mean(all_genes$FPKM[all_genes$group == "4 dpf" & all_genes$IR == "IR"]) #9.130965
mean(all_genes$FPKM[all_genes$group == "4 dpf" & all_genes$IR == "NO IR"]) #23.83628

#median gene FPKM
median(all_genes$FPKM[all_genes$group == "4 dpf" & all_genes$IR == "IR"]) #5.44839
median(all_genes$FPKM[all_genes$group == "4 dpf" & all_genes$IR == "NO IR"]) #6.523608

wilcox.test(FPKM ~ IR, 
            data = all_genes[all_genes$group == "4 dpf", ], 
            exact = FALSE) #p-value = 2.112e-11


#10 dpf

#mean gene FPKM
mean(all_genes$FPKM[all_genes$group == "10 dpf" & all_genes$IR == "IR"]) #8.707952
mean(all_genes$FPKM[all_genes$group == "10 dpf" & all_genes$IR == "NO IR"]) #27.55649

#median gene FPKM
median(all_genes$FPKM[all_genes$group == "10 dpf" & all_genes$IR == "IR"]) #5.026658
median(all_genes$FPKM[all_genes$group == "10 dpf" & all_genes$IR == "NO IR"]) #5.412981

wilcox.test(FPKM ~ IR, 
            data = all_genes[all_genes$group == "10 dpf", ], 
            exact = FALSE) #0.0001098


#15 dpf

#mean gene FPKM
mean(all_genes$FPKM[all_genes$group == "15 dpf" & all_genes$IR == "IR"]) #9.668319
mean(all_genes$FPKM[all_genes$group == "15 dpf" & all_genes$IR == "NO IR"]) #25.64197

#median gene FPKM
median(all_genes$FPKM[all_genes$group == "15 dpf" & all_genes$IR == "IR"]) #5.312031
median(all_genes$FPKM[all_genes$group == "15 dpf" & all_genes$IR == "NO IR"]) #6.171885

wilcox.test(FPKM ~ IR, 
            data = all_genes[all_genes$group == "15 dpf", ], 
            exact = FALSE) #p-value = 1.215e-11


#check whether there are significant differences in FPKM values of intron-retaining genes between time points
wilcox.test(FPKM ~ group, 
            data = all_genes[all_genes$IR == "IR" & (all_genes$group == "4 dpf" | all_genes$group == "10 dpf"), ], 
            exact = FALSE) #p-value = 3.031e-05


wilcox.test(FPKM ~ group, 
            data = all_genes[all_genes$IR == "IR" & (all_genes$group == "4 dpf" | all_genes$group == "15 dpf"), ], 
            exact = FALSE) #p-value = 0.05278


wilcox.test(FPKM ~ group, 
            data = all_genes[all_genes$IR == "IR" & (all_genes$group == "10 dpf" | all_genes$group == "15 dpf"), ], 
            exact = FALSE) #p-value = 0.01915



# (3) analyze intron lengths --------------------------------------------------

#generate final table of intron lengths per age

#4 dpf
intron_lengths_4dpf <- rbind(ZC4_ir, ZC4_no_ir) %>% 
  mutate(length = End - Start) %>% 
  mutate(IR = IntronID %in% ZC4_ir$IntronID) %>% 
  mutate(age = "4 dpf")

#assign factors
intron_lengths_4dpf$IR <- factor(intron_lengths_4dpf$IR, levels = c("FALSE", "TRUE"))
levels(intron_lengths_4dpf$IR) <- c("NO IR", "IR")


#10 dpf
intron_lengths_10dpf <- rbind(ZC10_ir, ZC10_no_ir) %>% 
  mutate(length = End - Start) %>% 
  mutate(IR = IntronID %in% ZC10_ir$IntronID) %>% 
  mutate(age = "10 dpf")

#assign factors
intron_lengths_10dpf$IR <- factor(intron_lengths_10dpf$IR, levels = c("FALSE", "TRUE"))
levels(intron_lengths_10dpf$IR) <- c("NO IR", "IR")


#15 dpf
intron_lengths_15dpf <- rbind(ZC15_ir, ZC15_no_ir) %>% 
  mutate(length = End - Start) %>% 
  mutate(IR = IntronID %in% ZC15_ir$IntronID) %>% 
  mutate(age = "15 dpf")

#assign factors
intron_lengths_15dpf$IR <- factor(intron_lengths_15dpf$IR, levels = c("FALSE", "TRUE"))
levels(intron_lengths_15dpf$IR) <- c("NO IR", "IR")


#join all tables
intron_lengths_all <- do.call("rbind", list(intron_lengths_4dpf, intron_lengths_10dpf, intron_lengths_15dpf))


#generate plot

#calculate mean values per age and intron group
intron_lengths_stat <- ddply(intron_lengths_all, c("IR", "age"), summarise, grp.mean=mean(length))

intron_lengths_plot <- ggplot(data = intron_lengths_all, aes(x = IR, y = length, fill = IR)) + 
  geom_violin(width = 0.6, lwd = 0.3) + 
  geom_point(data = intron_lengths_stat, aes(x = IR, y = grp.mean), color = "white", size = 0.8) + 
  facet_wrap(~factor(age, levels = c("4 dpf", "10 dpf", "15 dpf")), strip.position = "top", nrow = 1, ncol = 3) + 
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
        panel.spacing.x = unit(5, "mm")) + 
  ylab("Intron length (bp)") + 
  scale_fill_manual(values = c('#868686', '#0073C2')) + 
  geom_hline(data = intron_lengths_stat, aes(yintercept = grp.mean, linetype = IR), lwd = 0.3) + 
  scale_y_log10(limits=c(10^1, 10^6.5), breaks=10^(1:6), labels = trans_format("log10", math_format(10^.x)))


#save plots
#ggsave("D:/PhD thesis/My data/Zebrafish/Paper/IR/Figures/Zebrafish-intron-length-IR-vs-NOIR.pdf", intron_lengths_plot, width = 4, height = 2.3, units = "in")
#ggsave("D:/PhD thesis/My data/Zebrafish/Paper/IR/Figures/Zebrafish-intron-length-IR-vs-NOIR.png", intron_lengths_plot, width = 4, height = 2.3, units = "in", dpi = 600)


#statistical analysis for intron lengths

#4 dpf

#mean intron length
mean(intron_lengths_4dpf$length[intron_lengths_4dpf$IR == "IR"]) #1754.956
mean(intron_lengths_4dpf$length[intron_lengths_4dpf$IR == "NO IR"]) #3605.286

#median intron length
median(intron_lengths_4dpf$length[intron_lengths_4dpf$IR == "IR"]) #652
median(intron_lengths_4dpf$length[intron_lengths_4dpf$IR == "NO IR"]) #1244

wilcox.test(length ~ IR, 
            data = intron_lengths_4dpf, 
            exact = FALSE) #p-value < 2.2e-16


#10 dpf

#mean intron length
mean(intron_lengths_10dpf$length[intron_lengths_10dpf$IR == "IR"]) #1971.588
mean(intron_lengths_10dpf$length[intron_lengths_10dpf$IR == "NO IR"]) #3606.267

#median intron length
median(intron_lengths_10dpf$length[intron_lengths_10dpf$IR == "IR"]) #985
median(intron_lengths_10dpf$length[intron_lengths_10dpf$IR == "NO IR"]) #1222

wilcox.test(length ~ IR, 
            data = intron_lengths_10dpf, 
            exact = FALSE) #p-value = 0.006158


#15 dpf

#mean intron length
mean(intron_lengths_15dpf$length[intron_lengths_15dpf$IR == "IR"]) #1900.275
mean(intron_lengths_15dpf$length[intron_lengths_15dpf$IR == "NO IR"]) #3661.014

#median intron length
median(intron_lengths_15dpf$length[intron_lengths_15dpf$IR == "IR"]) #913
median(intron_lengths_15dpf$length[intron_lengths_15dpf$IR == "NO IR"]) #1228

wilcox.test(length ~ IR, 
            data = intron_lengths_15dpf, 
            exact = FALSE) #p-value = 1.154e-07


# (4) analysis of GC content and splice site strength -------------------------

#(4.1) generate tables for GC analysis

#4 dpf

#IR
ir_bed_4dpf <- ZC4_ir[, c(4:6, 1, 7)]
ir_bed_4dpf$Null <- 0
ir_bed_4dpf <- ir_bed_4dpf[, c(1:4, 6, 5)]

#NO IR
no_ir_bed_4dpf <- ZC4_no_ir[, c(4:6, 1, 7)]
no_ir_bed_4dpf$Null <- 0
no_ir_bed_4dpf <- no_ir_bed_4dpf[, c(1:4, 6, 5)]


#10 dpf

#IR
ir_bed_10dpf <- ZC10_ir[, c(4:6, 1, 7)]
ir_bed_10dpf$Null <- 0
ir_bed_10dpf <- ir_bed_10dpf[, c(1:4, 6, 5)]

#NO IR
no_ir_bed_10dpf <- ZC10_no_ir[, c(4:6, 1, 7)]
no_ir_bed_10dpf$Null <- 0
no_ir_bed_10dpf <- no_ir_bed_10dpf[, c(1:4, 6, 5)]


#15 dpf

#IR
ir_bed_15dpf <- ZC15_ir[, c(4:6, 1, 7)]
ir_bed_15dpf$Null <- 0
ir_bed_15dpf <- ir_bed_15dpf[, c(1:4, 6, 5)]

#NO IR
no_ir_bed_15dpf <- ZC15_no_ir[, c(4:6, 1, 7)]
no_ir_bed_15dpf$Null <- 0
no_ir_bed_15dpf <- no_ir_bed_15dpf[, c(1:4, 6, 5)]


#save the tables
#write.table(ir_bed_4dpf, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/GC content/BED/IR_ZC4.bed", quote = F, sep = "\t", row.names = F, col.names = F)
#write.table(no_ir_bed_4dpf, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/GC content/BED/NO-IR_ZC4.bed", quote = F, sep = "\t", row.names = F, col.names = F)

#write.table(ir_bed_10dpf, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/GC content/BED/IR_ZC10.bed", quote = F, sep = "\t", row.names = F, col.names = F)
#write.table(no_ir_bed_10dpf, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/GC content/BED/NO-IR_ZC10.bed", quote = F, sep = "\t", row.names = F, col.names = F)

#write.table(ir_bed_15dpf, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/GC content/BED/IR_ZC15.bed", quote = F, sep = "\t", row.names = F, col.names = F)
#write.table(no_ir_bed_15dpf, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/GC content/BED/NO-IR_ZC15.bed", quote = F, sep = "\t", row.names = F, col.names = F)


#(4.2) GC analysis

#load the emboss output
#note: some intron sequences contain Ns, these sequences were discarded for the GC analysis

#4 dpf

#IR
ir_gc_4dpf <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/GC content/Analysis woNseq/IR_ZC4_woNseq_GC.txt", header = TRUE, sep = "\t")
ir_gc_4dpf <- read.table(text = ir_gc_4dpf$X.Sequence...GC.content, header = F, col.names = c("Sequence", "GC"))
ir_gc_4dpf$IR <- "IR"

#NO IR
no_ir_gc_4dpf <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/GC content/Analysis woNseq/NO-IR_ZC4_woNseq_GC.txt", header = TRUE, sep = "\t")
no_ir_gc_4dpf <- read.table(text = no_ir_gc_4dpf$X.Sequence...GC.content, header = F, col.names = c("Sequence", "GC"))
no_ir_gc_4dpf$IR <- "NO IR"

#join tables
gc_4dpf <- rbind(ir_gc_4dpf, no_ir_gc_4dpf)
gc_4dpf$age <- "4 dpf"

#10 dpf

#IR
ir_gc_10dpf <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/GC content/Analysis woNseq/IR_ZC10_woNseq_GC.txt", header = TRUE, sep = "\t")
ir_gc_10dpf <- read.table(text = ir_gc_10dpf$X.Sequence...GC.content, header = F, col.names = c("Sequence", "GC"))
ir_gc_10dpf$IR <- "IR"

#NO IR
no_ir_gc_10dpf <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/GC content/Analysis woNseq/NO-IR_ZC10_woNseq_GC.txt", header = TRUE, sep = "\t")
no_ir_gc_10dpf <- read.table(text = no_ir_gc_10dpf$X.Sequence...GC.content, header = F, col.names = c("Sequence", "GC"))
no_ir_gc_10dpf$IR <- "NO IR"

#join tables
gc_10dpf <- rbind(ir_gc_10dpf, no_ir_gc_10dpf)
gc_10dpf$age <- "10 dpf"


#15 dpf

#IR
ir_gc_15dpf <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/GC content/Analysis woNseq/IR_ZC15_woNseq_GC.txt", header = TRUE, sep = "\t")
ir_gc_15dpf <- read.table(text = ir_gc_15dpf$X.Sequence...GC.content, header = F, col.names = c("Sequence", "GC"))
ir_gc_15dpf$IR <- "IR"

#NO IR
no_ir_gc_15dpf <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/GC content/Analysis woNseq/NO-IR_ZC15_woNseq_GC.txt", header = TRUE, sep = "\t")
no_ir_gc_15dpf <- read.table(text = no_ir_gc_15dpf$X.Sequence...GC.content, header = F, col.names = c("Sequence", "GC"))
no_ir_gc_15dpf$IR <- "NO IR"

#join tables
gc_15dpf <- rbind(ir_gc_15dpf, no_ir_gc_15dpf)
gc_15dpf$age <- "15 dpf"


#join all tables
gc_all <- do.call("rbind", list(gc_4dpf, gc_10dpf, gc_15dpf))

#assign factors
gc_all$IR <- factor(gc_all$IR, levels = c("NO IR", "IR"))


#generate plot

#calculate mean values per age and intron group
gc_stat <- ddply(gc_all, c("IR", "age"), summarise, grp.mean=mean(GC))

gc_plot <- ggplot(data = gc_all, aes(x = GC*100, fill = IR)) + 
  geom_density(alpha = 0.5, lwd = 0.3, adjust = 2) + 
  facet_wrap(~factor(age, levels = c("4 dpf", "10 dpf", "15 dpf")), strip.position = "top", nrow = 1, ncol = 3) + 
  theme_bw() + 
  theme(panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(), 
        panel.background = element_blank(), 
        axis.line = element_blank(), 
        axis.title = element_text(size = rel(1.2), face = "bold"), 
        axis.text = element_text(size = rel(1)), 
        legend.position = "none", 
        strip.background = element_blank(), 
        strip.placement = "outside", 
        strip.text.x = element_text(size = rel(1.5)), 
        panel.spacing.x = unit(5, "mm")) + 
  xlab("GC content (%)") + 
  ylab("Density") + 
  scale_fill_manual(values = c('#868686', '#0073C2')) + 
  geom_vline(data = gc_stat, aes(xintercept = grp.mean*100, linetype = IR), lwd = 0.3) + 
  scale_linetype_manual(values = c("NO IR" = "solid", "IR" = "dashed"))


#save plots
#ggsave("D:/PhD thesis/My data/Zebrafish/Paper/IR/Figures/Zebrafish-GC-content-IR-vs-NOIR.pdf", gc_plot, width = 8, height = 2.3, units = "in")
#ggsave("D:/PhD thesis/My data/Zebrafish/Paper/IR/Figures/Zebrafish-GC-content-IR-vs-NOIR.png", gc_plot, width = 8, height = 2.3, units = "in", dpi = 600)


#statistical analysis for intron GC content

#4 dpf

#mean GC content
mean(gc_4dpf$GC[gc_4dpf$IR == "IR"]) #0.3666971
mean(gc_4dpf$GC[gc_4dpf$IR == "NO IR"]) #0.3416184

#median GC content
median(gc_4dpf$GC[gc_4dpf$IR == "IR"]) #0.36
median(gc_4dpf$GC[gc_4dpf$IR == "NO IR"]) #0.34

wilcox.test(GC ~ IR, 
            data = gc_4dpf,
            exact = FALSE) #p-value < 2.2e-16


#10 dpf

#mean GC content
mean(gc_10dpf$GC[gc_10dpf$IR == "IR"]) #0.3626995
mean(gc_10dpf$GC[gc_10dpf$IR == "NO IR"]) #0.3415304

#median GC content
median(gc_10dpf$GC[gc_10dpf$IR == "IR"]) #0.36
median(gc_10dpf$GC[gc_10dpf$IR == "NO IR"]) #0.34

wilcox.test(GC ~ IR, 
            data = gc_10dpf,
            exact = FALSE) #p-value < 2.2e-16


#15 dpf

#mean GC content
mean(gc_15dpf$GC[gc_15dpf$IR == "IR"]) #0.362877
mean(gc_15dpf$GC[gc_15dpf$IR == "NO IR"]) #0.341257

#median GC content
median(gc_15dpf$GC[gc_15dpf$IR == "IR"]) #0.36
median(gc_15dpf$GC[gc_15dpf$IR == "NO IR"]) #0.34

wilcox.test(GC ~ IR, 
            data = gc_15dpf,
            exact = FALSE) #p-value < 2.2e-16




#(4.3) generate tables for 5ss and 3ss analysis

#4 dpf

#coordinates for the 5ss and 3ss
ir_5ss_4dpf <- ir_bed_4dpf %>% 
  mutate(Start.5ss = ifelse(Strand == "+", Start - 3, End - 6)) %>% 
  mutate(End.5ss = ifelse(Strand == "+", Start + 6, End + 3))

no_ir_5ss_4dpf <- no_ir_bed_4dpf %>% 
  mutate(Start.5ss = ifelse(Strand == "+", Start - 3, End - 6)) %>% 
  mutate(End.5ss = ifelse(Strand == "+", Start + 6, End + 3))

ir_3ss_4dpf <- ir_bed_4dpf %>% 
  mutate(Start.3ss = ifelse(Strand == "+", End - 20, Start - 3)) %>% 
  mutate(End.3ss = ifelse(Strand == "+", End + 3, Start + 20))

no_ir_3ss_4dpf <- no_ir_bed_4dpf %>% 
  mutate(Start.3ss = ifelse(Strand == "+", End - 20, Start - 3)) %>% 
  mutate(End.3ss = ifelse(Strand == "+", End + 3, Start + 20))

#rearrange tables
ir_5ss_4dpf <- ir_5ss_4dpf[, c(1, 7, 8, 4:6)]
no_ir_5ss_4dpf <- no_ir_5ss_4dpf[, c(1, 7, 8, 4:6)]
ir_3ss_4dpf <- ir_3ss_4dpf[, c(1, 7, 8, 4:6)]
no_ir_3ss_4dpf <- no_ir_3ss_4dpf[, c(1, 7, 8, 4:6)]


#10 dpf

#coordinates for the 5ss and 3ss
ir_5ss_10dpf <- ir_bed_10dpf %>% 
  mutate(Start.5ss = ifelse(Strand == "+", Start - 3, End - 6)) %>% 
  mutate(End.5ss = ifelse(Strand == "+", Start + 6, End + 3))

no_ir_5ss_10dpf <- no_ir_bed_10dpf %>% 
  mutate(Start.5ss = ifelse(Strand == "+", Start - 3, End - 6)) %>% 
  mutate(End.5ss = ifelse(Strand == "+", Start + 6, End + 3))

ir_3ss_10dpf <- ir_bed_10dpf %>% 
  mutate(Start.3ss = ifelse(Strand == "+", End - 20, Start - 3)) %>% 
  mutate(End.3ss = ifelse(Strand == "+", End + 3, Start + 20))

no_ir_3ss_10dpf <- no_ir_bed_10dpf %>% 
  mutate(Start.3ss = ifelse(Strand == "+", End - 20, Start - 3)) %>% 
  mutate(End.3ss = ifelse(Strand == "+", End + 3, Start + 20))

#rearrange tables
ir_5ss_10dpf <- ir_5ss_10dpf[, c(1, 7, 8, 4:6)]
no_ir_5ss_10dpf <- no_ir_5ss_10dpf[, c(1, 7, 8, 4:6)]
ir_3ss_10dpf <- ir_3ss_10dpf[, c(1, 7, 8, 4:6)]
no_ir_3ss_10dpf <- no_ir_3ss_10dpf[, c(1, 7, 8, 4:6)]


#15 dpf

#coordinates for the 5ss and 3ss
ir_5ss_15dpf <- ir_bed_15dpf %>% 
  mutate(Start.5ss = ifelse(Strand == "+", Start - 3, End - 6)) %>% 
  mutate(End.5ss = ifelse(Strand == "+", Start + 6, End + 3))

no_ir_5ss_15dpf <- no_ir_bed_15dpf %>% 
  mutate(Start.5ss = ifelse(Strand == "+", Start - 3, End - 6)) %>% 
  mutate(End.5ss = ifelse(Strand == "+", Start + 6, End + 3))

ir_3ss_15dpf <- ir_bed_15dpf %>% 
  mutate(Start.3ss = ifelse(Strand == "+", End - 20, Start - 3)) %>% 
  mutate(End.3ss = ifelse(Strand == "+", End + 3, Start + 20))

no_ir_3ss_15dpf <- no_ir_bed_15dpf %>% 
  mutate(Start.3ss = ifelse(Strand == "+", End - 20, Start - 3)) %>% 
  mutate(End.3ss = ifelse(Strand == "+", End + 3, Start + 20))

#rearrange tables
ir_5ss_15dpf <- ir_5ss_15dpf[, c(1, 7, 8, 4:6)]
no_ir_5ss_15dpf <- no_ir_5ss_15dpf[, c(1, 7, 8, 4:6)]
ir_3ss_15dpf <- ir_3ss_15dpf[, c(1, 7, 8, 4:6)]
no_ir_3ss_15dpf <- no_ir_3ss_15dpf[, c(1, 7, 8, 4:6)]


#save the tables
#write.table(ir_5ss_4dpf, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/Splice site strength/BED/IR_ZC4_5SS.bed", quote = F, sep = "\t", row.names = F, col.names = F)
#write.table(no_ir_5ss_4dpf, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/Splice site strength/BED/NO-IR_ZC4_5SS.bed", quote = F, sep = "\t", row.names = F, col.names = F)
#write.table(ir_3ss_4dpf, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/Splice site strength/BED/IR_ZC4_3SS.bed", quote = F, sep = "\t", row.names = F, col.names = F)
#write.table(no_ir_3ss_4dpf, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/Splice site strength/BED/NO-IR_ZC4_3SS.bed", quote = F, sep = "\t", row.names = F, col.names = F)

#write.table(ir_5ss_10dpf, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/Splice site strength/BED/IR_ZC10_5SS.bed", quote = F, sep = "\t", row.names = F, col.names = F)
#write.table(no_ir_5ss_10dpf, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/Splice site strength/BED/NO-IR_ZC10_5SS.bed", quote = F, sep = "\t", row.names = F, col.names = F)
#write.table(ir_3ss_10dpf, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/Splice site strength/BED/IR_ZC10_3SS.bed", quote = F, sep = "\t", row.names = F, col.names = F)
#write.table(no_ir_3ss_10dpf, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/Splice site strength/BED/NO-IR_ZC10_3SS.bed", quote = F, sep = "\t", row.names = F, col.names = F)

#write.table(ir_5ss_15dpf, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/Splice site strength/BED/IR_ZC15_5SS.bed", quote = F, sep = "\t", row.names = F, col.names = F)
#write.table(no_ir_5ss_15dpf, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/Splice site strength/BED/NO-IR_ZC15_5SS.bed", quote = F, sep = "\t", row.names = F, col.names = F)
#write.table(ir_3ss_15dpf, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/Splice site strength/BED/IR_ZC15_3SS.bed", quote = F, sep = "\t", row.names = F, col.names = F)
#write.table(no_ir_3ss_15dpf, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/Splice site strength/BED/NO-IR_ZC15_3SS.bed", quote = F, sep = "\t", row.names = F, col.names = F)


#(4.4) 5ss and 3ss entropy analysis

#load the MaxEntScore output (data was obtained using the Maximum Entropy model)

#4 dpf

#IR 5SS
ir_5ss_4dpf_ent <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/Splice site strength/Analysis woNseq/IR_ZC4_5SS_woNseq.txt", header = F, sep = "\t")
ir_5ss_4dpf_ent <- ir_5ss_4dpf_ent[, 2]
ir_5ss_4dpf_ent <- ir_5ss_4dpf_ent[nzchar(ir_5ss_4dpf_ent)]
ir_5ss_4dpf_ent <-gsub(".*: ", "", ir_5ss_4dpf_ent)
ir_5ss_4dpf_ent <- data.frame(score = as.numeric(ir_5ss_4dpf_ent), 
                             ss = "5SS", 
                             IR = "IR", 
                             age = "4 dpf")

#NO IR 5SS
no_ir_5ss_4dpf_ent <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/Splice site strength/Analysis woNseq/NO-IR_ZC4_5SS_woNseq.txt", header = F, sep = "\t")
no_ir_5ss_4dpf_ent <- no_ir_5ss_4dpf_ent[, 2]
no_ir_5ss_4dpf_ent <- no_ir_5ss_4dpf_ent[nzchar(no_ir_5ss_4dpf_ent)]
no_ir_5ss_4dpf_ent <-gsub(".*: ", "", no_ir_5ss_4dpf_ent)
no_ir_5ss_4dpf_ent <- data.frame(score = as.numeric(no_ir_5ss_4dpf_ent), 
                              ss = "5SS", 
                              IR = "NO IR", 
                              age = "4 dpf")

#join both tables
ent_5ss_4dpf <- rbind(ir_5ss_4dpf_ent, no_ir_5ss_4dpf_ent)

#IR 3SS
ir_3ss_4dpf_ent <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/Splice site strength/Analysis woNseq/IR_ZC4_3SS_woNseq.txt", header = F, sep = "\t")
ir_3ss_4dpf_ent <- ir_3ss_4dpf_ent[, 2]
ir_3ss_4dpf_ent <- ir_3ss_4dpf_ent[nzchar(ir_3ss_4dpf_ent)]
ir_3ss_4dpf_ent <-gsub(".*: ", "", ir_3ss_4dpf_ent)
ir_3ss_4dpf_ent <- data.frame(score = as.numeric(ir_3ss_4dpf_ent), 
                              ss = "3SS", 
                              IR = "IR", 
                              age = "4 dpf")

#NO IR 3SS
no_ir_3ss_4dpf_ent <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/Splice site strength/Analysis woNseq/NO-IR_ZC4_3SS_woNseq.txt", header = F, sep = "\t")
no_ir_3ss_4dpf_ent <- no_ir_3ss_4dpf_ent[, 2]
no_ir_3ss_4dpf_ent <- no_ir_3ss_4dpf_ent[nzchar(no_ir_3ss_4dpf_ent)]
no_ir_3ss_4dpf_ent <-gsub(".*: ", "", no_ir_3ss_4dpf_ent)
no_ir_3ss_4dpf_ent <- data.frame(score = as.numeric(no_ir_3ss_4dpf_ent), 
                                 ss = "3SS", 
                                 IR = "NO IR", 
                                 age = "4 dpf")

#join both tables
ent_3ss_4dpf <- rbind(ir_3ss_4dpf_ent, no_ir_3ss_4dpf_ent)


#10 dpf

#IR 5SS
ir_5ss_10dpf_ent <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/Splice site strength/Analysis woNseq/IR_ZC10_5SS_woNseq.txt", header = F, sep = "\t")
ir_5ss_10dpf_ent <- ir_5ss_10dpf_ent[, 2]
ir_5ss_10dpf_ent <- ir_5ss_10dpf_ent[nzchar(ir_5ss_10dpf_ent)]
ir_5ss_10dpf_ent <-gsub(".*: ", "", ir_5ss_10dpf_ent)
ir_5ss_10dpf_ent <- data.frame(score = as.numeric(ir_5ss_10dpf_ent), 
                              ss = "5SS", 
                              IR = "IR", 
                              age = "10 dpf")

#NO IR 5SS
no_ir_5ss_10dpf_ent <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/Splice site strength/Analysis woNseq/NO-IR_ZC10_5SS_woNseq.txt", header = F, sep = "\t")
no_ir_5ss_10dpf_ent <- no_ir_5ss_10dpf_ent[, 2]
no_ir_5ss_10dpf_ent <- no_ir_5ss_10dpf_ent[nzchar(no_ir_5ss_10dpf_ent)]
no_ir_5ss_10dpf_ent <-gsub(".*: ", "", no_ir_5ss_10dpf_ent)
no_ir_5ss_10dpf_ent <- data.frame(score = as.numeric(no_ir_5ss_10dpf_ent), 
                                 ss = "5SS", 
                                 IR = "NO IR", 
                                 age = "10 dpf")

#join both tables
ent_5ss_10dpf <- rbind(ir_5ss_10dpf_ent, no_ir_5ss_10dpf_ent)

#IR 3SS
ir_3ss_10dpf_ent <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/Splice site strength/Analysis woNseq/IR_ZC10_3SS_woNseq.txt", header = F, sep = "\t")
ir_3ss_10dpf_ent <- ir_3ss_10dpf_ent[, 2]
ir_3ss_10dpf_ent <- ir_3ss_10dpf_ent[nzchar(ir_3ss_10dpf_ent)]
ir_3ss_10dpf_ent <-gsub(".*: ", "", ir_3ss_10dpf_ent)
ir_3ss_10dpf_ent <- data.frame(score = as.numeric(ir_3ss_10dpf_ent), 
                              ss = "3SS", 
                              IR = "IR", 
                              age = "10 dpf")

#NO IR 3SS
no_ir_3ss_10dpf_ent <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/Splice site strength/Analysis woNseq/NO-IR_ZC10_3SS_woNseq.txt", header = F, sep = "\t")
no_ir_3ss_10dpf_ent <- no_ir_3ss_10dpf_ent[, 2]
no_ir_3ss_10dpf_ent <- no_ir_3ss_10dpf_ent[nzchar(no_ir_3ss_10dpf_ent)]
no_ir_3ss_10dpf_ent <-gsub(".*: ", "", no_ir_3ss_10dpf_ent)
no_ir_3ss_10dpf_ent <- data.frame(score = as.numeric(no_ir_3ss_10dpf_ent), 
                                 ss = "3SS", 
                                 IR = "NO IR", 
                                 age = "10 dpf")

#join both tables
ent_3ss_10dpf <- rbind(ir_3ss_10dpf_ent, no_ir_3ss_10dpf_ent)


#15 dpf

#IR 5SS
ir_5ss_15dpf_ent <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/Splice site strength/Analysis woNseq/IR_ZC15_5SS_woNseq.txt", header = F, sep = "\t")
ir_5ss_15dpf_ent <- ir_5ss_15dpf_ent[, 2]
ir_5ss_15dpf_ent <- ir_5ss_15dpf_ent[nzchar(ir_5ss_15dpf_ent)]
ir_5ss_15dpf_ent <-gsub(".*: ", "", ir_5ss_15dpf_ent)
ir_5ss_15dpf_ent <- data.frame(score = as.numeric(ir_5ss_15dpf_ent), 
                               ss = "5SS", 
                               IR = "IR", 
                               age = "15 dpf")

#NO IR 5SS
no_ir_5ss_15dpf_ent <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/Splice site strength/Analysis woNseq/NO-IR_ZC15_5SS_woNseq.txt", header = F, sep = "\t")
no_ir_5ss_15dpf_ent <- no_ir_5ss_15dpf_ent[, 2]
no_ir_5ss_15dpf_ent <- no_ir_5ss_15dpf_ent[nzchar(no_ir_5ss_15dpf_ent)]
no_ir_5ss_15dpf_ent <-gsub(".*: ", "", no_ir_5ss_15dpf_ent)
no_ir_5ss_15dpf_ent <- data.frame(score = as.numeric(no_ir_5ss_15dpf_ent), 
                                  ss = "5SS", 
                                  IR = "NO IR", 
                                  age = "15 dpf")

#join both tables
ent_5ss_15dpf <- rbind(ir_5ss_15dpf_ent, no_ir_5ss_15dpf_ent)

#IR 3SS
ir_3ss_15dpf_ent <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/Splice site strength/Analysis woNseq/IR_ZC15_3SS_woNseq.txt", header = F, sep = "\t")
ir_3ss_15dpf_ent <- ir_3ss_15dpf_ent[, 2]
ir_3ss_15dpf_ent <- ir_3ss_15dpf_ent[nzchar(ir_3ss_15dpf_ent)]
ir_3ss_15dpf_ent <-gsub(".*: ", "", ir_3ss_15dpf_ent)
ir_3ss_15dpf_ent <- data.frame(score = as.numeric(ir_3ss_15dpf_ent), 
                               ss = "3SS", 
                               IR = "IR", 
                               age = "15 dpf")

#NO IR 3SS
no_ir_3ss_15dpf_ent <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/Splice site strength/Analysis woNseq/NO-IR_ZC15_3SS_woNseq.txt", header = F, sep = "\t")
no_ir_3ss_15dpf_ent <- no_ir_3ss_15dpf_ent[, 2]
no_ir_3ss_15dpf_ent <- no_ir_3ss_15dpf_ent[nzchar(no_ir_3ss_15dpf_ent)]
no_ir_3ss_15dpf_ent <-gsub(".*: ", "", no_ir_3ss_15dpf_ent)
no_ir_3ss_15dpf_ent <- data.frame(score = as.numeric(no_ir_3ss_15dpf_ent), 
                                  ss = "3SS", 
                                  IR = "NO IR", 
                                  age = "15 dpf")

#join both tables
ent_3ss_15dpf <- rbind(ir_3ss_15dpf_ent, no_ir_3ss_15dpf_ent)


#join all tables for plot
ent_all <- do.call("rbind", list(ent_5ss_4dpf, 
                                 ent_3ss_4dpf, 
                                 ent_5ss_10dpf, 
                                 ent_3ss_10dpf, 
                                 ent_5ss_15dpf, 
                                 ent_3ss_15dpf))

#assign factors
ent_all$ss <- factor(ent_all$ss, levels = c("5SS", "3SS"))
ent_all$IR <- factor(ent_all$IR, levels = c("NO IR", "IR"))
ent_all$age <- factor(ent_all$age, levels = c("4 dpf", "10 dpf", "15 dpf"))


#generate plot

#calculate mean Max Ent Score values per age, intron group and splice site
ent_stat <- ddply(ent_all, c("IR", "age", "ss"), summarise, grp.mean=mean(score))

ent_plot <- ggplot(data = ent_all, aes(x = IR, y = score, fill = IR)) + 
  geom_violin(width = 0.6, lwd = 0.3) + 
  geom_point(data = ent_stat, aes(x = IR, y = grp.mean), color = "white", size = 0.8) + 
  facet_grid(ss ~ age) + 
  theme_bw() + 
  theme(panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(), 
        panel.background = element_blank(), 
        axis.line = element_blank(), 
        axis.title.y = element_text(size = rel(1.2), face = "bold", vjust = 2), 
        axis.text = element_text(size = rel(1)), 
        axis.title.x = element_blank(), 
        legend.position = "none", 
        strip.background = element_blank(), 
        strip.placement = "outside", 
        strip.text.x = element_text(size = rel(1.5)), 
        panel.spacing.x = unit(5, "mm")) + 
  ylab("Max. Entropy") + 
  scale_fill_manual(values = c('#868686', '#0073C2')) + 
  geom_hline(data = ent_stat, aes(yintercept = grp.mean, linetype = IR), lwd = 0.3) + 
  ylim(-55, 20)

#save plots
#ggsave("D:/PhD thesis/My data/Zebrafish/Paper/IR/Figures/Zebrafish-SS-MaxEntScore-IR-vs-NOIR.pdf", ent_plot, width = 4, height = 4.6, units = "in")
#ggsave("D:/PhD thesis/My data/Zebrafish/Paper/IR/Figures/Zebrafish-SS-MaxEntScore-IR-vs-NOIR.png", ent_plot, width = 4, height = 4.6, units = "in", dpi = 600)


#statistical analysis for 5SS Max Ent

#4 dpf

#mean 5SS Max Ent
mean(ent_5ss_4dpf$score[ent_5ss_4dpf$IR == "IR"]) #6.639718
mean(ent_5ss_4dpf$score[ent_5ss_4dpf$IR == "NO IR"]) #7.241278

#median 5SS Max Ent
median(ent_5ss_4dpf$score[ent_5ss_4dpf$IR == "IR"]) #7.52
median(ent_5ss_4dpf$score[ent_5ss_4dpf$IR == "NO IR"]) #7.96

wilcox.test(score ~ IR, 
            data = ent_5ss_4dpf,
            exact = FALSE) #p-value < 2.2e-16


#10 dpf

#mean 5SS Max Ent
mean(ent_5ss_10dpf$score[ent_5ss_10dpf$IR == "IR"]) #6.837229
mean(ent_5ss_10dpf$score[ent_5ss_10dpf$IR == "NO IR"]) #7.240218

#median 5SS Max Ent
median(ent_5ss_10dpf$score[ent_5ss_10dpf$IR == "IR"]) #7.7
median(ent_5ss_10dpf$score[ent_5ss_10dpf$IR == "NO IR"]) #7.96

wilcox.test(score ~ IR, 
            data = ent_5ss_10dpf,
            exact = FALSE) #p-value < 2.2e-16


#15 dpf

#mean 5SS Max Ent
mean(ent_5ss_15dpf$score[ent_5ss_15dpf$IR == "IR"]) #6.901954
mean(ent_5ss_15dpf$score[ent_5ss_15dpf$IR == "NO IR"]) #7.256619

#median 5SS Max Ent
median(ent_5ss_15dpf$score[ent_5ss_15dpf$IR == "IR"]) #7.76
median(ent_5ss_15dpf$score[ent_5ss_15dpf$IR == "NO IR"]) #7.96

wilcox.test(score ~ IR, 
            data = ent_5ss_15dpf,
            exact = FALSE) #p-value = 3.679e-15


#statistical analysis for 3SS Max Ent

#4 dpf

#mean 3SS Max Ent
mean(ent_3ss_4dpf$score[ent_3ss_4dpf$IR == "IR"]) #7.334153
mean(ent_3ss_4dpf$score[ent_3ss_4dpf$IR == "NO IR"]) #8.170105

#median 3SS Max Ent
median(ent_3ss_4dpf$score[ent_3ss_4dpf$IR == "IR"]) #7.74
median(ent_3ss_4dpf$score[ent_3ss_4dpf$IR == "NO IR"]) #8.53

wilcox.test(score ~ IR, 
            data = ent_3ss_4dpf,
            exact = FALSE) #p-value < 2.2e-16


#10 dpf

#mean 3SS Max Ent
mean(ent_3ss_10dpf$score[ent_3ss_10dpf$IR == "IR"]) #7.491497
mean(ent_3ss_10dpf$score[ent_3ss_10dpf$IR == "NO IR"]) #8.176638

#median 3SS Max Ent
median(ent_3ss_10dpf$score[ent_3ss_10dpf$IR == "IR"]) #7.83
median(ent_3ss_10dpf$score[ent_3ss_10dpf$IR == "NO IR"]) #8.54

wilcox.test(score ~ IR, 
            data = ent_3ss_10dpf,
            exact = FALSE) #p-value < 2.2e-16


#15 dpf

#mean 3SS Max Ent
mean(ent_3ss_15dpf$score[ent_3ss_15dpf$IR == "IR"]) #7.390536
mean(ent_3ss_15dpf$score[ent_3ss_15dpf$IR == "NO IR"]) #8.204392

#median 3SS Max Ent
median(ent_3ss_15dpf$score[ent_3ss_15dpf$IR == "IR"]) #7.77
median(ent_3ss_15dpf$score[ent_3ss_15dpf$IR == "NO IR"]) #8.56

wilcox.test(score ~ IR, 
            data = ent_3ss_15dpf,
            exact = FALSE) #p-value < 2.2e-16


# (5) general plots of the IR analysis ----------------------------------------

#(5.1) plot the number of retained introns identified per sample

#table containing the number of retained introns per sample
ir_per_sample <- data.frame(age = c(rep("4 dpf", 3), rep("10 dpf", 3), rep("15 dpf", 3)), 
                            sample = c("4dpf_1", "4dpf_2", "4dpf_3", 
                                       "10dpf_1", "10dpf_2", "10dpf_3", 
                                       "15dpf_1", "15dpf_2", "15dpf_3"), 
                            introns = c(length(ZC41_ir$IntronID), length(ZC42_ir$IntronID), length(ZC43_ir$IntronID), 
                                        length(ZC101_ir$IntronID), length(ZC102_ir$IntronID), length(ZC103_ir$IntronID), 
                                        length(ZC151_ir$IntronID), length(ZC152_ir$IntronID), length(ZC153_ir$IntronID)))

#assign factors
ir_per_sample$sample <- factor(ir_per_sample$sample, levels = unique(ir_per_sample$sample))
ir_per_sample$age <- factor(ir_per_sample$age, levels = unique(ir_per_sample$age))

#generate bar plot
ir_per_sample_plot <- ggplot(data = ir_per_sample, aes(x = sample, y = introns, fill = age)) + 
  ylab("Retained introns") + 
  geom_bar(stat = "identity") + 
  theme_bw() + 
  theme(axis.title = element_text(size = rel(1.2), face = "bold"), 
        axis.text = element_text(size = rel(1)), 
        axis.title.x = element_blank(), 
        axis.text.x = element_text(size = rel(0.8), angle = 45, hjust = 1), 
        legend.title = element_blank()) + 
  scale_fill_d3()

#save plots
#ggsave("D:/PhD thesis/My data/Zebrafish/Paper/IR/Figures/Zebrafish-retained-introns-per-sample.pdf", ir_per_sample_plot, width = 4.7, height = 2.5, units = "in")
#ggsave("D:/PhD thesis/My data/Zebrafish/Paper/IR/Figures/Zebrafish-retained-introns-per-sample.png", ir_per_sample_plot, width = 4.7, height = 2.5, units = "in", dpi = 600)

#save table containing the number of genes for each category
#write.table(ir_per_sample, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/Figures/Zebrafish-IR-per-sample.txt", quote = F, sep = "\t", row.names = F)


#(5.2) plot the number of genes retaining introns in each tissue

#table containing the number of genes with and without IR
genes_by_cat <- data.frame(age = c("4 dpf", "10 dpf", "15 dpf"), 
                           expr_genes = c(length(unique(c(fpkm_per_sample$Geneid[fpkm_per_sample$ZC41 > 1], 
                                                          fpkm_per_sample$Geneid[fpkm_per_sample$ZC42 > 1], 
                                                          fpkm_per_sample$Geneid[fpkm_per_sample$ZC43 > 1]))), 
                                          length(unique(c(fpkm_per_sample$Geneid[fpkm_per_sample$ZC101 > 1], 
                                                          fpkm_per_sample$Geneid[fpkm_per_sample$ZC102 > 1], 
                                                          fpkm_per_sample$Geneid[fpkm_per_sample$ZC103 > 1]))), 
                                          length(unique(c(fpkm_per_sample$Geneid[fpkm_per_sample$ZC151 > 1], 
                                                          fpkm_per_sample$Geneid[fpkm_per_sample$ZC152 > 1], 
                                                          fpkm_per_sample$Geneid[fpkm_per_sample$ZC153 > 1])))), 
                           ir_genes = c(length(unique(c(ZC41_ir$Geneid, 
                                                        ZC42_ir$Geneid, 
                                                        ZC43_ir$Geneid))), 
                                        length(unique(c(ZC101_ir$Geneid, 
                                                        ZC102_ir$Geneid, 
                                                        ZC103_ir$Geneid))), 
                                        length(unique(c(ZC151_ir$Geneid, 
                                                        ZC152_ir$Geneid, 
                                                        ZC153_ir$Geneid)))), 
                           w_introns = c(sum(unique(c(fpkm_per_sample$Geneid[fpkm_per_sample$ZC41 > 1], 
                                                      fpkm_per_sample$Geneid[fpkm_per_sample$ZC42 > 1], 
                                                      fpkm_per_sample$Geneid[fpkm_per_sample$ZC43 > 1])) %in% introns$Geneid), 
                                         sum(unique(c(fpkm_per_sample$Geneid[fpkm_per_sample$ZC101 > 1], 
                                                      fpkm_per_sample$Geneid[fpkm_per_sample$ZC102 > 1], 
                                                      fpkm_per_sample$Geneid[fpkm_per_sample$ZC103 > 1])) %in% introns$Geneid), 
                                         sum(unique(c(fpkm_per_sample$Geneid[fpkm_per_sample$ZC151 > 1], 
                                                      fpkm_per_sample$Geneid[fpkm_per_sample$ZC152 > 1], 
                                                      fpkm_per_sample$Geneid[fpkm_per_sample$ZC153 > 1])) %in% introns$Geneid)))


#total expr genes 4 dpf: 19596
#total expr genes 10 dpf: 19421
#total expr genes 15 dpf: 19571

genes_by_cat$no_ir_genes <- genes_by_cat$w_introns - genes_by_cat$ir_genes
genes_by_cat$wo_introns <- genes_by_cat$expr_genes - genes_by_cat$no_ir_genes - genes_by_cat$ir_genes

genes_by_cat <- pivot_longer(genes_by_cat, 
                             cols = c("ir_genes", "no_ir_genes", "wo_introns"), 
                             names_to = "Genes", 
                             values_to = "number", 
                             values_drop_na = T)

#assign factors
genes_by_cat$Genes <- factor(genes_by_cat$Genes, levels = rev(c("ir_genes", "no_ir_genes", "wo_introns")))
levels(genes_by_cat$Genes) <- rev(c("IR", "NO IR", "ONE EXON"))

genes_by_cat$age <- factor(genes_by_cat$age, levels = c("4 dpf", "10 dpf", "15 dpf"))

#calculate percentages
genes_by_cat$percentage <- (genes_by_cat$number * 100) / genes_by_cat$expr_genes

#plot
genes_prop_plot <- ggplot(data = genes_by_cat, aes(x = age, y = percentage, fill = Genes)) + 
  ylab("Expressed genes (%)") + 
  geom_bar(stat = "identity", position = "stack", color = "black") + 
  theme_classic() + 
  theme(axis.title = element_text(size = rel(1.2), face = "bold"), 
        axis.text = element_text(size = rel(1)), 
        axis.title.x = element_blank(), 
        axis.text.x = element_text(angle = 45, hjust = 1), 
        legend.title = element_blank()) + 
  scale_fill_brewer(palette = "Set2")

#save plots
#ggsave("D:/PhD thesis/My data/Zebrafish/Paper/IR/Figures/Zebrafish-genes-by-category.pdf", genes_prop_plot, width = 3.5, height = 3.2, units = "in")
#ggsave("D:/PhD thesis/My data/Zebrafish/Paper/IR/Figures/Zebrafish-genes-by-category.png", genes_prop_plot, width = 3.5, height = 3.2, units = "in", dpi = 600)

#save table containing the number of genes for each category
#write.table(genes_by_cat, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/Figures/Zebrafish-genes-by-category.txt", quote = F, sep = "\t", row.names = F)

