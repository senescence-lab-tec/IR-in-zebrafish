#differential IR analysis
#zebrafish 10 dpf HFD vs 4 dpf

library(tidyverse)
library(DESeq2)


# load IR data ------------------------------------------------------------

#4 dpf
ZC41 <- read.delim("D:/PhD thesis/My data/Zebrafish/irfinder/ZC41_S29/IRFinder-IR-dir.txt", header = TRUE, sep = "\t")
ZC42 <- read.delim("D:/PhD thesis/My data/Zebrafish/irfinder/ZC42_S35/IRFinder-IR-dir.txt", header = TRUE, sep = "\t")
ZC43 <- read.delim("D:/PhD thesis/My data/Zebrafish/irfinder/ZC43_S41/IRFinder-IR-dir.txt", header = TRUE, sep = "\t")

#10 dpf HFD
ZHF101 <- read.delim("D:/PhD thesis/My data/Zebrafish/irfinder/ZHF101_S36/IRFinder-IR-dir.txt", header = TRUE, sep = "\t")
ZHF102 <- read.delim("D:/PhD thesis/My data/Zebrafish/irfinder/ZHF102_S42/IRFinder-IR-dir.txt", header = TRUE, sep = "\t")
ZHF103 <- read.delim("D:/PhD thesis/My data/Zebrafish/irfinder/ZHF103_S48/IRFinder-IR-dir.txt", header = TRUE, sep = "\t")


# filter introns ----------------------------------------------------------

#keep only "clean" introns
ZC41 <- ZC41[grepl("clean", ZC41$Name), ]
ZC42 <- ZC42[grepl("clean", ZC42$Name), ]
ZC43 <- ZC43[grepl("clean", ZC43$Name), ]

ZHF101 <- ZHF101[grepl("clean", ZHF101$Name), ]
ZHF102 <- ZHF102[grepl("clean", ZHF102$Name), ]
ZHF103 <- ZHF103[grepl("clean", ZHF103$Name), ]

#keep introns that meet the following criteria in all replicates of each group:
#coverage >= 0.8, intron depth >= 5 and exon-exon junction reads >=5
ZC41_ir <- subset(ZC41, Coverage >= 0.8 & IntronDepth >= 5 & SpliceExact >= 5)
ZC42_ir <- subset(ZC42, Coverage >= 0.8 & IntronDepth >= 5 & SpliceExact >= 5)
ZC43_ir <- subset(ZC43, Coverage >= 0.8 & IntronDepth >= 5 & SpliceExact >= 5)

ZHF101_ir <- subset(ZHF101, Coverage >= 0.8 & IntronDepth >= 5 & SpliceExact >= 5)
ZHF102_ir <- subset(ZHF102, Coverage >= 0.8 & IntronDepth >= 5 & SpliceExact >= 5)
ZHF103_ir <- subset(ZHF103, Coverage >= 0.8 & IntronDepth >= 5 & SpliceExact >= 5)

#select introns for differential analysis

#4 dpf
ZC4_ir <- purrr::reduce(list(ZC41_ir, ZC42_ir, ZC43_ir), inner_join, by = c("Chr", "Start", "End", "Name", "Null", "Strand"))

#10 dpf HFD
ZHF10_ir <- purrr::reduce(list(ZHF101_ir, ZHF102_ir, ZHF103_ir), inner_join, by = c("Chr", "Start", "End", "Name", "Null", "Strand"))

ir <- rbind(ZC4_ir, ZHF10_ir)

selected_ir <- lapply(list(a=ZC41, b=ZC42, c=ZC43, d=ZHF101, e=ZHF102, f=ZHF103), 
                      semi_join, 
                      ir, 
                      by = c("Chr", "Start", "End", "Name", "Null", "Strand"))

ZC41_ir <- as.data.frame(selected_ir$a)
ZC42_ir <- as.data.frame(selected_ir$b)
ZC43_ir <- as.data.frame(selected_ir$c)
ZHF101_ir <- as.data.frame(selected_ir$d)
ZHF102_ir <- as.data.frame(selected_ir$e)
ZHF103_ir <- as.data.frame(selected_ir$f)

#12314 introns to be tested in the differential analysis

#write final tables
write.table(ZC41_ir, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/Differential IR/10 dpf HFD vs 4 dpf/ZC41.txt", quote = F, sep = "\t", row.names = F)
write.table(ZC42_ir, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/Differential IR/10 dpf HFD vs 4 dpf/ZC42.txt", quote = F, sep = "\t", row.names = F)
write.table(ZC43_ir, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/Differential IR/10 dpf HFD vs 4 dpf/ZC43.txt", quote = F, sep = "\t", row.names = F)

write.table(ZHF101_ir, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/Differential IR/10 dpf HFD vs 4 dpf/ZHF101.txt", quote = F, sep = "\t", row.names = F)
write.table(ZHF102_ir, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/Differential IR/10 dpf HFD vs 4 dpf/ZHF102.txt", quote = F, sep = "\t", row.names = F)
write.table(ZHF103_ir, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/Differential IR/10 dpf HFD vs 4 dpf/ZHF103.txt", quote = F, sep = "\t", row.names = F)


# differential IR analysis ------------------------------------------------

source("D:/PhD thesis/DESeq2 IRFinder/DESeq2Constructor.R")

paths <- c("D:/PhD thesis/My data/Zebrafish/Paper/IR/Differential IR/10 dpf HFD vs 4 dpf/ZC41.txt", 
           "D:/PhD thesis/My data/Zebrafish/Paper/IR/Differential IR/10 dpf HFD vs 4 dpf/ZC42.txt", 
           "D:/PhD thesis/My data/Zebrafish/Paper/IR/Differential IR/10 dpf HFD vs 4 dpf/ZC43.txt", 
           "D:/PhD thesis/My data/Zebrafish/Paper/IR/Differential IR/10 dpf HFD vs 4 dpf/ZHF101.txt", 
           "D:/PhD thesis/My data/Zebrafish/Paper/IR/Differential IR/10 dpf HFD vs 4 dpf/ZHF102.txt", 
           "D:/PhD thesis/My data/Zebrafish/Paper/IR/Differential IR/10 dpf HFD vs 4 dpf/ZHF103.txt")

experiment <- data.frame(SampleNames = c("ZC41", "ZC42", "ZC43", "ZHF101", "ZHF102", "ZHF103"), 
                         grp = c(rep("4dpf", 3), rep("10dpfHF", 3)))

experiment$grp <- factor(experiment$grp, levels = c("4dpf", "10dpfHF"))

rownames(experiment) <- NULL

metaList <- DESeqDataSetFromIRFinder(filePaths = paths, 
                                     designMatrix = experiment, 
                                     designFormula = ~1)

dds_ir <- metaList$DESeq2Object

colData(dds_ir)

design(dds_ir) <- ~grp + grp:IRFinder

#run DESeq2
dds_ir <- DESeq(dds_ir, 
                test = "LRT", 
                reduced = ~1)

resultsNames(dds_ir)

#obtain DESeq2 estimated IR ratio values

#4 dpf
res_4dpf <- results(dds_ir, name = "grp4dpf.IRFinderIR")
ir_vs_splice_4dpf <- 2^res_4dpf$log2FoldChange
IRratio_4dpf <- ir_vs_splice_4dpf/(1+ir_vs_splice_4dpf)

#10 dpf HFD
res_10dpfHF <- results(dds_ir, name = "grp10dpfHF.IRFinderIR")
ir_vs_splice_10dpfHF <- 2^res_10dpfHF$log2FoldChange
IRratio_10dpfHF <- ir_vs_splice_10dpfHF/(1+ir_vs_splice_10dpfHF)

#differential IR analysis results
res_diff <- results(dds_ir, contrast = list("grp10dpfHF.IRFinderIR", "grp4dpf.IRFinderIR"))

res_diff <- as.data.frame(res_diff)

res_diff$IntronID <- rownames(res_diff)
res_diff$Geneid <- str_match(res_diff$IntronID, "/\\s*(.*?)\\s*/")[, 2]
res_diff$GeneName <- sub("\\/.*", "", res_diff$IntronID)

#DESeq2 derived delta IR ratio values
res_diff$deltaIR.DESeq2 <- IRratio_10dpfHF - IRratio_4dpf

res_diff <- res_diff %>% 
  mutate(threshold = (abs(deltaIR.DESeq2) > 0.1 & padj < 0.05))

res_diff <- res_diff[, c(7:9, 1:6, 10, 11)]

# generate final list of differentially retained introns ------------------

#load IR events identified for the 4 dpf and 10 dpf HFD groups
ZC4_ir <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/IR events/Zebrafish 4dpf-ZC4 ALL retained introns.txt", header = TRUE, sep = "\t")
ZHF10_ir <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/IR events/Zebrafish 10dpf-HFD-ZHF10 ALL retained introns.txt", header = TRUE, sep = "\t")

#list of retained introns
ir <- unique(c(ZC4_ir$IntronID, ZHF10_ir$IntronID)) #6065

#load table containing gene FPKM values
fpkm_per_group <- read.delim("D:/PhD thesis/My data/Zebrafish/Analyses/DESeq2/FPKM/Zebrafish-FPKM-values-all-genes.txt", header = TRUE, sep = "\t")

#calculate mean FPKM values

#4 dpf
fpkm_per_group$ZC4 <- rowMeans(fpkm_per_group[, c(2:4)])

#10 dpf (HFD)
fpkm_per_group$ZHF10 <- rowMeans(fpkm_per_group[, c(11:13)])

#filter the results of the differential IR analysis
res_diff <- res_diff[res_diff$IntronID %in% ir, ]
res_diff <- res_diff[res_diff$Geneid %in% unique(c(fpkm_per_group$Geneid[fpkm_per_group$ZC4 > 1], fpkm_per_group$Geneid[fpkm_per_group$ZHF10 > 1])), ]

#note: some DESeq2 delta IR ratio values do not match the IRFinder delta IR ratio estimates, identify and remove them:

#first, calculate the IR ratio mean values per group

#4 dpf
ZC4_all <- purrr::reduce(list(ZC41, ZC42, ZC43), inner_join, by = c("Chr", "Start", "End", "Name", "Null", "Strand"))
ZC4_all$IRratio.mean <- rowMeans(ZC4_all[, c(20, 35, 50)])

#generate Intron ID column
ZC4_all$IntronID <- paste(ZC4_all$Name, ZC4_all$Chr, sep = "/")
ZC4_all$IntronID <- paste(ZC4_all$IntronID, ZC4_all$Start, sep = ":")
ZC4_all$IntronID <- paste(ZC4_all$IntronID, ZC4_all$End, sep = "-")
ZC4_all$IntronID <- paste(ZC4_all$IntronID, ZC4_all$Strand, sep = ":")

ZC4_all <- ZC4_all[, c(53, 1:6, 52)]

#10 dpf HFD
ZHF10_all <- purrr::reduce(list(ZHF101, ZHF102, ZHF103), inner_join, by = c("Chr", "Start", "End", "Name", "Null", "Strand"))
ZHF10_all$IRratio.mean <- rowMeans(ZHF10_all[, c(20, 35, 50)])

#generate Intron ID column
ZHF10_all$IntronID <- paste(ZHF10_all$Name, ZHF10_all$Chr, sep = "/")
ZHF10_all$IntronID <- paste(ZHF10_all$IntronID, ZHF10_all$Start, sep = ":")
ZHF10_all$IntronID <- paste(ZHF10_all$IntronID, ZHF10_all$End, sep = "-")
ZHF10_all$IntronID <- paste(ZHF10_all$IntronID, ZHF10_all$Strand, sep = ":")

ZHF10_all <- ZHF10_all[, c(53, 1:6, 52)]

#IRFinder delta IR ratio mean values
res_diff$IRratio.4dpf <- ZC4_all$IRratio.mean[match(res_diff$IntronID, ZC4_all$IntronID)]
res_diff$IRratio.10dpfHF <- ZHF10_all$IRratio.mean[match(res_diff$IntronID, ZHF10_all$IntronID)]
res_diff$deltaIR.IRFinder <- res_diff$IRratio.10dpfHF - res_diff$IRratio.4dpf

#keep introns with IR ratio > 0.1 in at least one condition
res_diff <- res_diff[res_diff$IRratio.4dpf > 0.1 | res_diff$IRratio.10dpfHF > 0.1, ]

#remove introns that show opposite trends between DESeq2 and IRFinder delta IR ratio estimates
res_diff <- res_diff[!(sign(res_diff$deltaIR.DESeq2) != sign(res_diff$deltaIR.IRFinder)), ] #3566

#differentially retained introns (based on DESeq2 derived delta IR ratio estimates)
res_diff_sig <- subset(res_diff, threshold == "TRUE") #543 differentially retained introns (10 dpf HFD vs 4dpf)

#keep only introns that meet the established delta IR ratio cutoff for both DESeq2 and IRFinder estimates
res_diff_sig <- res_diff_sig[!(res_diff_sig$deltaIR.IRFinder > -0.1 & res_diff_sig$deltaIR.IRFinder < 0.1), ] #524 differentially retained introns (10 dpf HFD vs 4 dpf)

#final results
res_diff <- res_diff %>% 
  mutate(threshold = IntronID %in% res_diff_sig$IntronID)

#add gene description
ensembl102 <- biomaRt::useEnsembl(biomart = "genes", 
                                  dataset = "drerio_gene_ensembl",
                                  version = 102)

#set the filter type and values
filterType <- "ensembl_gene_id"
filterValues <- unique(res_diff$Geneid)

#set the list of attributes
attributeNames <- c("ensembl_gene_id", "description")

#run the query
annotation <- biomaRt::getBM(attributes = attributeNames, 
                             filters = filterType, 
                             values = filterValues, 
                             mart = ensembl102)

res_diff$Description <- annotation$description[match(res_diff$Geneid, annotation$ensembl_gene_id)]

#final table
res_diff <- res_diff[, c(1:3, 15, 4:9, 12:14, 11)]
names(res_diff)[13] <- "deltaIRratio"

#subset the differential IR events from the final table
res_diff_sig <- subset(res_diff, threshold == "TRUE") #524 differentially retained introns
res_diff_sig <- res_diff_sig[, c(1:4, 11:13, 10, 14)]

#save the results
write.table(res_diff, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/Differential IR/Results/Zebrafish full diff IR 10 dpf HFD vs 4 dpf.txt", quote = F, sep = "\t", row.names = F)
write.table(res_diff_sig, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/Differential IR/Results/Zebrafish sig diff IR 10 dpf HFD vs 4 dpf.txt", quote = F, sep = "\t", row.names = F)

