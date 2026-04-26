#differential IR analysis
#zebrafish 15 dpf vs 4 dpf

library(tidyverse)
library(DESeq2)


# load IR data ------------------------------------------------------------

#4 dpf
ZC41 <- read.delim("D:/PhD thesis/My data/Zebrafish/irfinder/ZC41_S29/IRFinder-IR-dir.txt", header = TRUE, sep = "\t")
ZC42 <- read.delim("D:/PhD thesis/My data/Zebrafish/irfinder/ZC42_S35/IRFinder-IR-dir.txt", header = TRUE, sep = "\t")
ZC43 <- read.delim("D:/PhD thesis/My data/Zebrafish/irfinder/ZC43_S41/IRFinder-IR-dir.txt", header = TRUE, sep = "\t")

#15 dpf
ZC151 <- read.delim("D:/PhD thesis/My data/Zebrafish/irfinder/ZC151_S18/IRFinder-IR-dir.txt", header = TRUE, sep = "\t")
ZC152 <- read.delim("D:/PhD thesis/My data/Zebrafish/irfinder/ZC152_S24/IRFinder-IR-dir.txt", header = TRUE, sep = "\t")
ZC153 <- read.delim("D:/PhD thesis/My data/Zebrafish/irfinder/ZC153_S30/IRFinder-IR-dir.txt", header = TRUE, sep = "\t")


# filter introns ----------------------------------------------------------

#keep only "clean" introns
ZC41 <- ZC41[grepl("clean", ZC41$Name), ]
ZC42 <- ZC42[grepl("clean", ZC42$Name), ]
ZC43 <- ZC43[grepl("clean", ZC43$Name), ]

ZC151 <- ZC151[grepl("clean", ZC151$Name), ]
ZC152 <- ZC152[grepl("clean", ZC152$Name), ]
ZC153 <- ZC153[grepl("clean", ZC153$Name), ]

#keep introns that meet the following criteria in all replicates of each group:
#coverage >= 0.8, intron depth >= 5 and exon-exon junction reads >=5
ZC41_ir <- subset(ZC41, Coverage >= 0.8 & IntronDepth >= 5 & SpliceExact >= 5)
ZC42_ir <- subset(ZC42, Coverage >= 0.8 & IntronDepth >= 5 & SpliceExact >= 5)
ZC43_ir <- subset(ZC43, Coverage >= 0.8 & IntronDepth >= 5 & SpliceExact >= 5)

ZC151_ir <- subset(ZC151, Coverage >= 0.8 & IntronDepth >= 5 & SpliceExact >= 5)
ZC152_ir <- subset(ZC152, Coverage >= 0.8 & IntronDepth >= 5 & SpliceExact >= 5)
ZC153_ir <- subset(ZC153, Coverage >= 0.8 & IntronDepth >= 5 & SpliceExact >= 5)

#select introns for differential analysis

#4 dpf
ZC4_ir <- purrr::reduce(list(ZC41_ir, ZC42_ir, ZC43_ir), inner_join, by = c("Chr", "Start", "End", "Name", "Null", "Strand"))

#15 dpf
ZC15_ir <- purrr::reduce(list(ZC151_ir, ZC152_ir, ZC153_ir), inner_join, by = c("Chr", "Start", "End", "Name", "Null", "Strand"))

ir <- rbind(ZC4_ir, ZC15_ir)

selected_ir <- lapply(list(a=ZC41, b=ZC42, c=ZC43, d=ZC151, e=ZC152, f=ZC153), 
                      semi_join, 
                      ir, 
                      by = c("Chr", "Start", "End", "Name", "Null", "Strand"))

ZC41_ir <- as.data.frame(selected_ir$a)
ZC42_ir <- as.data.frame(selected_ir$b)
ZC43_ir <- as.data.frame(selected_ir$c)
ZC151_ir <- as.data.frame(selected_ir$d)
ZC152_ir <- as.data.frame(selected_ir$e)
ZC153_ir <- as.data.frame(selected_ir$f)

#14623 introns to be tested in the differential analysis

#write final tables
write.table(ZC41_ir, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/Differential IR/15 dpf vs 4 dpf/ZC41.txt", quote = F, sep = "\t", row.names = F)
write.table(ZC42_ir, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/Differential IR/15 dpf vs 4 dpf/ZC42.txt", quote = F, sep = "\t", row.names = F)
write.table(ZC43_ir, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/Differential IR/15 dpf vs 4 dpf/ZC43.txt", quote = F, sep = "\t", row.names = F)

write.table(ZC151_ir, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/Differential IR/15 dpf vs 4 dpf/ZC151.txt", quote = F, sep = "\t", row.names = F)
write.table(ZC152_ir, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/Differential IR/15 dpf vs 4 dpf/ZC152.txt", quote = F, sep = "\t", row.names = F)
write.table(ZC153_ir, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/Differential IR/15 dpf vs 4 dpf/ZC153.txt", quote = F, sep = "\t", row.names = F)


# differential IR analysis ------------------------------------------------

source("D:/PhD thesis/DESeq2 IRFinder/DESeq2Constructor.R")

paths <- c("D:/PhD thesis/My data/Zebrafish/Paper/IR/Differential IR/15 dpf vs 4 dpf/ZC41.txt", 
           "D:/PhD thesis/My data/Zebrafish/Paper/IR/Differential IR/15 dpf vs 4 dpf/ZC42.txt", 
           "D:/PhD thesis/My data/Zebrafish/Paper/IR/Differential IR/15 dpf vs 4 dpf/ZC43.txt", 
           "D:/PhD thesis/My data/Zebrafish/Paper/IR/Differential IR/15 dpf vs 4 dpf/ZC151.txt", 
           "D:/PhD thesis/My data/Zebrafish/Paper/IR/Differential IR/15 dpf vs 4 dpf/ZC152.txt", 
           "D:/PhD thesis/My data/Zebrafish/Paper/IR/Differential IR/15 dpf vs 4 dpf/ZC153.txt")

experiment <- data.frame(SampleNames = c("ZC41", "ZC42", "ZC43", "ZC151", "ZC152", "ZC153"), 
                         grp = c(rep("4dpf", 3), rep("15dpf", 3)))

experiment$grp <- factor(experiment$grp, levels = c("4dpf", "15dpf"))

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

#15 dpf
res_15dpf <- results(dds_ir, name = "grp15dpf.IRFinderIR")
ir_vs_splice_15dpf <- 2^res_15dpf$log2FoldChange
IRratio_15dpf <- ir_vs_splice_15dpf/(1+ir_vs_splice_15dpf)

#differential IR analysis results
res_diff <- results(dds_ir, contrast = list("grp15dpf.IRFinderIR", "grp4dpf.IRFinderIR"))

res_diff <- as.data.frame(res_diff)

res_diff$IntronID <- rownames(res_diff)
res_diff$Geneid <- str_match(res_diff$IntronID, "/\\s*(.*?)\\s*/")[, 2]
res_diff$GeneName <- sub("\\/.*", "", res_diff$IntronID)

#DESeq2 derived delta IR ratio values
res_diff$deltaIR.DESeq2 <- IRratio_15dpf - IRratio_4dpf

res_diff <- res_diff %>% 
  mutate(threshold = (abs(deltaIR.DESeq2) > 0.1 & padj < 0.05))

res_diff <- res_diff[, c(7:9, 1:6, 10, 11)]

# generate final list of differentially retained introns ------------------

#load IR events identified for the 4 dpf and 15 dpf groups
ZC4_ir <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/IR events/Zebrafish 4dpf-ZC4 ALL retained introns.txt", header = TRUE, sep = "\t")
ZC15_ir <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/IR events/Zebrafish 15dpf-ZC15 ALL retained introns.txt", header = TRUE, sep = "\t")

#list of retained introns
ir <- unique(c(ZC4_ir$IntronID, ZC15_ir$IntronID)) #6485

#load table containing gene FPKM values
fpkm_per_group <- read.delim("D:/PhD thesis/My data/Zebrafish/Analyses/DESeq2/FPKM/Zebrafish-FPKM-values-all-genes.txt", header = TRUE, sep = "\t")

#calculate mean FPKM values

#4 dpf
fpkm_per_group$ZC4 <- rowMeans(fpkm_per_group[, c(2:4)])

#15 dpf
fpkm_per_group$ZC15 <- rowMeans(fpkm_per_group[, c(8:10)])

#filter the results of the differential IR analysis
res_diff <- res_diff[res_diff$IntronID %in% ir, ]
res_diff <- res_diff[res_diff$Geneid %in% unique(c(fpkm_per_group$Geneid[fpkm_per_group$ZC4 > 1], fpkm_per_group$Geneid[fpkm_per_group$ZC15 > 1])), ]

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

#15 dpf
ZC15_all <- purrr::reduce(list(ZC151, ZC152, ZC153), inner_join, by = c("Chr", "Start", "End", "Name", "Null", "Strand"))
ZC15_all$IRratio.mean <- rowMeans(ZC15_all[, c(20, 35, 50)])

#generate Intron ID column
ZC15_all$IntronID <- paste(ZC15_all$Name, ZC15_all$Chr, sep = "/")
ZC15_all$IntronID <- paste(ZC15_all$IntronID, ZC15_all$Start, sep = ":")
ZC15_all$IntronID <- paste(ZC15_all$IntronID, ZC15_all$End, sep = "-")
ZC15_all$IntronID <- paste(ZC15_all$IntronID, ZC15_all$Strand, sep = ":")

ZC15_all <- ZC15_all[, c(53, 1:6, 52)]

#IRFinder delta IR ratio mean values
res_diff$IRratio.4dpf <- ZC4_all$IRratio.mean[match(res_diff$IntronID, ZC4_all$IntronID)]
res_diff$IRratio.15dpf <- ZC15_all$IRratio.mean[match(res_diff$IntronID, ZC15_all$IntronID)]
res_diff$deltaIR.IRFinder <- res_diff$IRratio.15dpf - res_diff$IRratio.4dpf

#keep introns with IR ratio > 0.1 in at least one condition
res_diff <- res_diff[res_diff$IRratio.4dpf > 0.1 | res_diff$IRratio.15dpf > 0.1, ]

#remove introns that show opposite trends between DESeq2 and IRFinder delta IR ratio estimates
res_diff <- res_diff[!(sign(res_diff$deltaIR.DESeq2) != sign(res_diff$deltaIR.IRFinder)), ] #3838

#differentially retained introns (based on DESeq2 derived delta IR ratio estimates)
res_diff_sig <- subset(res_diff, threshold == "TRUE") #975 differentially retained introns (10 dpf vs 4dpf)

#keep only introns that meet the established delta IR ratio cutoff for both DESeq2 and IRFinder estimates
res_diff_sig <- res_diff_sig[!(res_diff_sig$deltaIR.IRFinder > -0.1 & res_diff_sig$deltaIR.IRFinder < 0.1), ] #936 differentially retained introns (15 dpf vs 4 dpf)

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
res_diff_sig <- subset(res_diff, threshold == "TRUE") #936 differentially retained introns
res_diff_sig <- res_diff_sig[, c(1:4, 11:13, 10, 14)]

#save the results
write.table(res_diff, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/Differential IR/Results/Zebrafish full diff IR 15 dpf vs 4 dpf.txt", quote = F, sep = "\t", row.names = F)
write.table(res_diff_sig, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/Differential IR/Results/Zebrafish sig diff IR 15 dpf vs 4 dpf.txt", quote = F, sep = "\t", row.names = F)

