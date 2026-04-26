#identify retained introns
#zebrafish data

library(tidyverse)


# load IR data ------------------------------------------------------------

#4 dpf
ZC41 <- read.delim("D:/PhD thesis/My data/Zebrafish/irfinder/ZC41_S29/IRFinder-IR-dir.txt", header = TRUE, sep = "\t")
ZC42 <- read.delim("D:/PhD thesis/My data/Zebrafish/irfinder/ZC42_S35/IRFinder-IR-dir.txt", header = TRUE, sep = "\t")
ZC43 <- read.delim("D:/PhD thesis/My data/Zebrafish/irfinder/ZC43_S41/IRFinder-IR-dir.txt", header = TRUE, sep = "\t")

#10 dpf
ZC101 <- read.delim("D:/PhD thesis/My data/Zebrafish/irfinder/ZC101_S47/IRFinder-IR-dir.txt", header = TRUE, sep = "\t")
ZC102 <- read.delim("D:/PhD thesis/My data/Zebrafish/irfinder/ZC102_S6/IRFinder-IR-dir.txt", header = TRUE, sep = "\t")
ZC103 <- read.delim("D:/PhD thesis/My data/Zebrafish/irfinder/ZC103_S12/IRFinder-IR-dir.txt", header = TRUE, sep = "\t")

#15 dpf
ZC151 <- read.delim("D:/PhD thesis/My data/Zebrafish/irfinder/ZC151_S18/IRFinder-IR-dir.txt", header = TRUE, sep = "\t")
ZC152 <- read.delim("D:/PhD thesis/My data/Zebrafish/irfinder/ZC152_S24/IRFinder-IR-dir.txt", header = TRUE, sep = "\t")
ZC153 <- read.delim("D:/PhD thesis/My data/Zebrafish/irfinder/ZC153_S30/IRFinder-IR-dir.txt", header = TRUE, sep = "\t")

#10 dpf (HFD)
ZHF101 <- read.delim("D:/PhD thesis/My data/Zebrafish/irfinder/ZHF101_S36/IRFinder-IR-dir.txt", header = TRUE, sep = "\t")
ZHF102 <- read.delim("D:/PhD thesis/My data/Zebrafish/irfinder/ZHF102_S42/IRFinder-IR-dir.txt", header = TRUE, sep = "\t")
ZHF103 <- read.delim("D:/PhD thesis/My data/Zebrafish/irfinder/ZHF103_S48/IRFinder-IR-dir.txt", header = TRUE, sep = "\t")

#222049 introns were analyzed by IRFinder


# load gene expression data -----------------------------------------------

fpkm_per_sample <- read.delim("D:/PhD thesis/My data/Zebrafish/Analyses/DESeq2/FPKM/Zebrafish-FPKM-values-all-genes.txt", header = TRUE, sep = "\t")


# identify retained introns -----------------------------------------------

#keep only "clean" introns

#4 dpf
ZC41 <- ZC41[grepl("clean", ZC41$Name), ]
ZC42 <- ZC42[grepl("clean", ZC42$Name), ]
ZC43 <- ZC43[grepl("clean", ZC43$Name), ]

#10 dpf
ZC101 <- ZC101[grepl("clean", ZC101$Name), ]
ZC102 <- ZC102[grepl("clean", ZC102$Name), ]
ZC103 <- ZC103[grepl("clean", ZC103$Name), ]

#15 dpf
ZC151 <- ZC151[grepl("clean", ZC151$Name), ]
ZC152 <- ZC152[grepl("clean", ZC152$Name), ]
ZC153 <- ZC153[grepl("clean", ZC153$Name), ]

#10 dpf (HFD)
ZHF101 <- ZHF101[grepl("clean", ZHF101$Name), ]
ZHF102 <- ZHF102[grepl("clean", ZHF102$Name), ]
ZHF103 <- ZHF103[grepl("clean", ZHF103$Name), ]

#219347 "clean" introns


#identify retained introns (coverage >= 0.8, intron depth >= 5, exon-exon junction reads >=5 and IR ratio > 0.1)
#note: this filter ensures that introns with the flags LowCover and LowSplicing are discarded

#4 dpf

#4dpf_1
ZC41_ir <- subset(ZC41, Coverage >= 0.8 & IntronDepth >= 5 & SpliceExact >= 5 & IRratio > 0.1) #2625

ZC41_ir$Geneid <- str_match(ZC41_ir$Name, "/\\s*(.*?)\\s*/")[, 2]
ZC41_ir$GeneName <- sub("\\/.*", "", ZC41_ir$Name)
ZC41_ir <- ZC41_ir[ZC41_ir$Geneid %in% fpkm_per_sample$Geneid[fpkm_per_sample$ZC41 > 1], ] #2587

#generate Intron ID column
ZC41_ir$IntronID <- paste0(ZC41_ir$Name, "/", ZC41_ir$Chr, ":", ZC41_ir$Start, "-", ZC41_ir$End, ":", ZC41_ir$Strand)

ZC41_ir <- ZC41_ir[, c(24, 22, 23, 1:6, 20)]

#4dpf_2
ZC42_ir <- subset(ZC42, Coverage >= 0.8 & IntronDepth >= 5 & SpliceExact >= 5 & IRratio > 0.1) #2723

ZC42_ir$Geneid <- str_match(ZC42_ir$Name, "/\\s*(.*?)\\s*/")[, 2]
ZC42_ir$GeneName <- sub("\\/.*", "", ZC42_ir$Name)
ZC42_ir <- ZC42_ir[ZC42_ir$Geneid %in% fpkm_per_sample$Geneid[fpkm_per_sample$ZC42 > 1], ] #2682

#generate Intron ID column
ZC42_ir$IntronID <- paste0(ZC42_ir$Name, "/", ZC42_ir$Chr, ":", ZC42_ir$Start, "-", ZC42_ir$End, ":", ZC42_ir$Strand)

ZC42_ir <- ZC42_ir[, c(24, 22, 23, 1:6, 20)]

#4dpf_3
ZC43_ir <- subset(ZC43, Coverage >= 0.8 & IntronDepth >= 5 & SpliceExact >= 5 & IRratio > 0.1) #2731

ZC43_ir$Geneid <- str_match(ZC43_ir$Name, "/\\s*(.*?)\\s*/")[, 2]
ZC43_ir$GeneName <- sub("\\/.*", "", ZC43_ir$Name)
ZC43_ir <- ZC43_ir[ZC43_ir$Geneid %in% fpkm_per_sample$Geneid[fpkm_per_sample$ZC43 > 1], ] #2682

#generate Intron ID column
ZC43_ir$IntronID <- paste0(ZC43_ir$Name, "/", ZC43_ir$Chr, ":", ZC43_ir$Start, "-", ZC43_ir$End, ":", ZC43_ir$Strand)

ZC43_ir <- ZC43_ir[, c(24, 22, 23, 1:6, 20)]

#list of retained introns identified across all replicates
ZC4_ir <- do.call("rbind", list(ZC41_ir, ZC42_ir, ZC43_ir)) %>% 
  select(IntronID, Geneid, GeneName, Chr, Start, End, Strand) %>% 
  distinct() #3541


#10 dpf

#10dpf_1
ZC101_ir <- subset(ZC101, Coverage >= 0.8 & IntronDepth >= 5 & SpliceExact >= 5 & IRratio > 0.1) #4121

ZC101_ir$Geneid <- str_match(ZC101_ir$Name, "/\\s*(.*?)\\s*/")[, 2]
ZC101_ir$GeneName <- sub("\\/.*", "", ZC101_ir$Name)
ZC101_ir <- ZC101_ir[ZC101_ir$Geneid %in% fpkm_per_sample$Geneid[fpkm_per_sample$ZC101 > 1], ] #3966

#generate Intron ID column
ZC101_ir$IntronID <- paste0(ZC101_ir$Name, "/", ZC101_ir$Chr, ":", ZC101_ir$Start, "-", ZC101_ir$End, ":", ZC101_ir$Strand)

ZC101_ir <- ZC101_ir[, c(24, 22, 23, 1:6, 20)]

#10dpf_2
ZC102_ir <- subset(ZC102, Coverage >= 0.8 & IntronDepth >= 5 & SpliceExact >= 5 & IRratio > 0.1) #3894

ZC102_ir$Geneid <- str_match(ZC102_ir$Name, "/\\s*(.*?)\\s*/")[, 2]
ZC102_ir$GeneName <- sub("\\/.*", "", ZC102_ir$Name)
ZC102_ir <- ZC102_ir[ZC102_ir$Geneid %in% fpkm_per_sample$Geneid[fpkm_per_sample$ZC102 > 1], ] #3763

#generate Intron ID column
ZC102_ir$IntronID <- paste0(ZC102_ir$Name, "/", ZC102_ir$Chr, ":", ZC102_ir$Start, "-", ZC102_ir$End, ":", ZC102_ir$Strand)

ZC102_ir <- ZC102_ir[, c(24, 22, 23, 1:6, 20)]

#10dpf_3
ZC103_ir <- subset(ZC103, Coverage >= 0.8 & IntronDepth >= 5 & SpliceExact >= 5 & IRratio > 0.1) #4173

ZC103_ir$Geneid <- str_match(ZC103_ir$Name, "/\\s*(.*?)\\s*/")[, 2]
ZC103_ir$GeneName <- sub("\\/.*", "", ZC103_ir$Name)
ZC103_ir <- ZC103_ir[ZC103_ir$Geneid %in% fpkm_per_sample$Geneid[fpkm_per_sample$ZC103 > 1], ] #4106

#generate Intron ID column
ZC103_ir$IntronID <- paste0(ZC103_ir$Name, "/", ZC103_ir$Chr, ":", ZC103_ir$Start, "-", ZC103_ir$End, ":", ZC103_ir$Strand)

ZC103_ir <- ZC103_ir[, c(24, 22, 23, 1:6, 20)]

#list of retained introns identified across all replicates
ZC10_ir <- do.call("rbind", list(ZC101_ir, ZC102_ir, ZC103_ir)) %>% 
  select(IntronID, Geneid, GeneName, Chr, Start, End, Strand) %>% 
  distinct() #5778


#15 dpf

#15dpf_1
ZC151_ir <- subset(ZC151, Coverage >= 0.8 & IntronDepth >= 5 & SpliceExact >= 5 & IRratio > 0.1) #4042

ZC151_ir$Geneid <- str_match(ZC151_ir$Name, "/\\s*(.*?)\\s*/")[, 2]
ZC151_ir$GeneName <- sub("\\/.*", "", ZC151_ir$Name)
ZC151_ir <- ZC151_ir[ZC151_ir$Geneid %in% fpkm_per_sample$Geneid[fpkm_per_sample$ZC151 > 1], ] #3902

#generate Intron ID column
ZC151_ir$IntronID <- paste0(ZC151_ir$Name, "/", ZC151_ir$Chr, ":", ZC151_ir$Start, "-", ZC151_ir$End, ":", ZC151_ir$Strand)

ZC151_ir <- ZC151_ir[, c(24, 22, 23, 1:6, 20)]

#15dpf_2
ZC152_ir <- subset(ZC152, Coverage >= 0.8 & IntronDepth >= 5 & SpliceExact >= 5 & IRratio > 0.1) #4330

ZC152_ir$Geneid <- str_match(ZC152_ir$Name, "/\\s*(.*?)\\s*/")[, 2]
ZC152_ir$GeneName <- sub("\\/.*", "", ZC152_ir$Name)
ZC152_ir <- ZC152_ir[ZC152_ir$Geneid %in% fpkm_per_sample$Geneid[fpkm_per_sample$ZC152 > 1], ] #4151

#generate Intron ID column
ZC152_ir$IntronID <- paste0(ZC152_ir$Name, "/", ZC152_ir$Chr, ":", ZC152_ir$Start, "-", ZC152_ir$End, ":", ZC152_ir$Strand)

ZC152_ir <- ZC152_ir[, c(24, 22, 23, 1:6, 20)]

#15dpf_3
ZC153_ir <- subset(ZC153, Coverage >= 0.8 & IntronDepth >= 5 & SpliceExact >= 5 & IRratio > 0.1) #4055

ZC153_ir$Geneid <- str_match(ZC153_ir$Name, "/\\s*(.*?)\\s*/")[, 2]
ZC153_ir$GeneName <- sub("\\/.*", "", ZC153_ir$Name)
ZC153_ir <- ZC153_ir[ZC153_ir$Geneid %in% fpkm_per_sample$Geneid[fpkm_per_sample$ZC153 > 1], ] #3921

#generate Intron ID column
ZC153_ir$IntronID <- paste0(ZC153_ir$Name, "/", ZC153_ir$Chr, ":", ZC153_ir$Start, "-", ZC153_ir$End, ":", ZC153_ir$Strand)

ZC153_ir <- ZC153_ir[, c(24, 22, 23, 1:6, 20)]

#list of retained introns identified across all replicates
ZC15_ir <- do.call("rbind", list(ZC151_ir, ZC152_ir, ZC153_ir)) %>% 
  select(IntronID, Geneid, GeneName, Chr, Start, End, Strand) %>% 
  distinct() #5656


#10 dpf (HFD)

#10dpf_1 (HFD)
ZHF101_ir <- subset(ZHF101, Coverage >= 0.8 & IntronDepth >= 5 & SpliceExact >= 5 & IRratio > 0.1) #3792

ZHF101_ir$Geneid <- str_match(ZHF101_ir$Name, "/\\s*(.*?)\\s*/")[, 2]
ZHF101_ir$GeneName <- sub("\\/.*", "", ZHF101_ir$Name)
ZHF101_ir <- ZHF101_ir[ZHF101_ir$Geneid %in% fpkm_per_sample$Geneid[fpkm_per_sample$ZHF101 > 1], ] #3659

#generate Intron ID column
ZHF101_ir$IntronID <- paste0(ZHF101_ir$Name, "/", ZHF101_ir$Chr, ":", ZHF101_ir$Start, "-", ZHF101_ir$End, ":", ZHF101_ir$Strand)

ZHF101_ir <- ZHF101_ir[, c(24, 22, 23, 1:6, 20)]

#10dpf_2 (HFD)
ZHF102_ir <- subset(ZHF102, Coverage >= 0.8 & IntronDepth >= 5 & SpliceExact >= 5 & IRratio > 0.1) #4226

ZHF102_ir$Geneid <- str_match(ZHF102_ir$Name, "/\\s*(.*?)\\s*/")[, 2]
ZHF102_ir$GeneName <- sub("\\/.*", "", ZHF102_ir$Name)
ZHF102_ir <- ZHF102_ir[ZHF102_ir$Geneid %in% fpkm_per_sample$Geneid[fpkm_per_sample$ZHF102 > 1], ] #4145

#generate Intron ID column
ZHF102_ir$IntronID <- paste0(ZHF102_ir$Name, "/", ZHF102_ir$Chr, ":", ZHF102_ir$Start, "-", ZHF102_ir$End, ":", ZHF102_ir$Strand)

ZHF102_ir <- ZHF102_ir[, c(24, 22, 23, 1:6, 20)]

#10dpf_3 (HFD)
ZHF103_ir <- subset(ZHF103, Coverage >= 0.8 & IntronDepth >= 5 & SpliceExact >= 5 & IRratio > 0.1) #3943

ZHF103_ir$Geneid <- str_match(ZHF103_ir$Name, "/\\s*(.*?)\\s*/")[, 2]
ZHF103_ir$GeneName <- sub("\\/.*", "", ZHF103_ir$Name)
ZHF103_ir <- ZHF103_ir[ZHF103_ir$Geneid %in% fpkm_per_sample$Geneid[fpkm_per_sample$ZHF103 > 1], ] #3814

#generate Intron ID column
ZHF103_ir$IntronID <- paste0(ZHF103_ir$Name, "/", ZHF103_ir$Chr, ":", ZHF103_ir$Start, "-", ZHF103_ir$End, ":", ZHF103_ir$Strand)

ZHF103_ir <- ZHF103_ir[, c(24, 22, 23, 1:6, 20)]

#list of retained introns identified across all replicates
ZHF10_ir <- do.call("rbind", list(ZHF101_ir, ZHF102_ir, ZHF103_ir)) %>% 
  select(IntronID, Geneid, GeneName, Chr, Start, End, Strand) %>% 
  distinct() #5468


#save tables

#4 dpf
write.table(ZC41_ir, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/IR events/Zebrafish 4dpf_1-ZC41 retained introns.txt", quote = F, sep = "\t", row.names = F)
write.table(ZC42_ir, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/IR events/Zebrafish 4dpf_2-ZC42 retained introns.txt", quote = F, sep = "\t", row.names = F)
write.table(ZC43_ir, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/IR events/Zebrafish 4dpf_3-ZC43 retained introns.txt", quote = F, sep = "\t", row.names = F)

write.table(ZC4_ir, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/IR events/Zebrafish 4dpf-ZC4 ALL retained introns.txt", quote = F, sep = "\t", row.names = F)

#10 dpf
write.table(ZC101_ir, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/IR events/Zebrafish 10dpf_1-ZC101 retained introns.txt", quote = F, sep = "\t", row.names = F)
write.table(ZC102_ir, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/IR events/Zebrafish 10dpf_2-ZC102 retained introns.txt", quote = F, sep = "\t", row.names = F)
write.table(ZC103_ir, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/IR events/Zebrafish 10dpf_3-ZC103 retained introns.txt", quote = F, sep = "\t", row.names = F)

write.table(ZC10_ir, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/IR events/Zebrafish 10dpf-ZC10 ALL retained introns.txt", quote = F, sep = "\t", row.names = F)

#15 dpf
write.table(ZC151_ir, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/IR events/Zebrafish 15dpf_1-ZC151 retained introns.txt", quote = F, sep = "\t", row.names = F)
write.table(ZC152_ir, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/IR events/Zebrafish 15dpf_2-ZC152 retained introns.txt", quote = F, sep = "\t", row.names = F)
write.table(ZC153_ir, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/IR events/Zebrafish 15dpf_3-ZC153 retained introns.txt", quote = F, sep = "\t", row.names = F)

write.table(ZC15_ir, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/IR events/Zebrafish 15dpf-ZC15 ALL retained introns.txt", quote = F, sep = "\t", row.names = F)

#10 dpf (HFD)
write.table(ZHF101_ir, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/IR events/Zebrafish 10dpf_1-HFD-ZHF101 retained introns.txt", quote = F, sep = "\t", row.names = F)
write.table(ZHF102_ir, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/IR events/Zebrafish 10dpf_2-HFD-ZHF102 retained introns.txt", quote = F, sep = "\t", row.names = F)
write.table(ZHF103_ir, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/IR events/Zebrafish 10dpf_3-HFD-ZHF103 retained introns.txt", quote = F, sep = "\t", row.names = F)

write.table(ZHF10_ir, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/IR events/Zebrafish 10dpf-HFD-ZHF10 ALL retained introns.txt", quote = F, sep = "\t", row.names = F)


# identify non-retained introns -------------------------------------------

#4 dpf

#4dpf_1
ZC41_no_ir <- subset(ZC41, IntronDepth < 5 & IRratio < 0.01)

ZC41_no_ir$Geneid <- str_match(ZC41_no_ir$Name, "/\\s*(.*?)\\s*/")[, 2]
ZC41_no_ir$GeneName <- sub("\\/.*", "", ZC41_no_ir$Name)
ZC41_no_ir <- ZC41_no_ir[ZC41_no_ir$Geneid %in% fpkm_per_sample$Geneid[fpkm_per_sample$ZC41 > 1], ]

#generate Intron ID column
ZC41_no_ir$IntronID <- paste0(ZC41_no_ir$Name, "/", ZC41_no_ir$Chr, ":", ZC41_no_ir$Start, "-", ZC41_no_ir$End, ":", ZC41_no_ir$Strand)

#4dpf_2
ZC42_no_ir <- subset(ZC42, IntronDepth < 5 & IRratio < 0.01)

ZC42_no_ir$Geneid <- str_match(ZC42_no_ir$Name, "/\\s*(.*?)\\s*/")[, 2]
ZC42_no_ir$GeneName <- sub("\\/.*", "", ZC42_no_ir$Name)
ZC42_no_ir <- ZC42_no_ir[ZC42_no_ir$Geneid %in% fpkm_per_sample$Geneid[fpkm_per_sample$ZC42 > 1], ]

#generate Intron ID column
ZC42_no_ir$IntronID <- paste0(ZC42_no_ir$Name, "/", ZC42_no_ir$Chr, ":", ZC42_no_ir$Start, "-", ZC42_no_ir$End, ":", ZC42_no_ir$Strand)

#4dpf_3
ZC43_no_ir <- subset(ZC43, IntronDepth < 5 & IRratio < 0.01)

ZC43_no_ir$Geneid <- str_match(ZC43_no_ir$Name, "/\\s*(.*?)\\s*/")[, 2]
ZC43_no_ir$GeneName <- sub("\\/.*", "", ZC43_no_ir$Name)
ZC43_no_ir <- ZC43_no_ir[ZC43_no_ir$Geneid %in% fpkm_per_sample$Geneid[fpkm_per_sample$ZC43 > 1], ]

#generate Intron ID column
ZC43_no_ir$IntronID <- paste0(ZC43_no_ir$Name, "/", ZC43_no_ir$Chr, ":", ZC43_no_ir$Start, "-", ZC43_no_ir$End, ":", ZC43_no_ir$Strand)

#final list of non-retained introns
ZC4_no_ir <- do.call("rbind", list(ZC41_no_ir, ZC42_no_ir, ZC43_no_ir)) %>% 
  select(IntronID, Geneid, GeneName, Chr, Start, End, Strand) %>% 
  distinct() #164111

ZC4_no_ir <- ZC4_no_ir[!ZC4_no_ir$IntronID %in% ZC4_ir$IntronID, ] #164060


#10 dpf

#10dpf_1
ZC101_no_ir <- subset(ZC101, IntronDepth < 5 & IRratio < 0.01)

ZC101_no_ir$Geneid <- str_match(ZC101_no_ir$Name, "/\\s*(.*?)\\s*/")[, 2]
ZC101_no_ir$GeneName <- sub("\\/.*", "", ZC101_no_ir$Name)
ZC101_no_ir <- ZC101_no_ir[ZC101_no_ir$Geneid %in% fpkm_per_sample$Geneid[fpkm_per_sample$ZC101 > 1], ]

#generate Intron ID column
ZC101_no_ir$IntronID <- paste0(ZC101_no_ir$Name, "/", ZC101_no_ir$Chr, ":", ZC101_no_ir$Start, "-", ZC101_no_ir$End, ":", ZC101_no_ir$Strand)

#10dpf_2
ZC102_no_ir <- subset(ZC102, IntronDepth < 5 & IRratio < 0.01)

ZC102_no_ir$Geneid <- str_match(ZC102_no_ir$Name, "/\\s*(.*?)\\s*/")[, 2]
ZC102_no_ir$GeneName <- sub("\\/.*", "", ZC102_no_ir$Name)
ZC102_no_ir <- ZC102_no_ir[ZC102_no_ir$Geneid %in% fpkm_per_sample$Geneid[fpkm_per_sample$ZC102 > 1], ]

#generate Intron ID column
ZC102_no_ir$IntronID <- paste0(ZC102_no_ir$Name, "/", ZC102_no_ir$Chr, ":", ZC102_no_ir$Start, "-", ZC102_no_ir$End, ":", ZC102_no_ir$Strand)

#10dpf_3
ZC103_no_ir <- subset(ZC103, IntronDepth < 5 & IRratio < 0.01)

ZC103_no_ir$Geneid <- str_match(ZC103_no_ir$Name, "/\\s*(.*?)\\s*/")[, 2]
ZC103_no_ir$GeneName <- sub("\\/.*", "", ZC103_no_ir$Name)
ZC103_no_ir <- ZC103_no_ir[ZC103_no_ir$Geneid %in% fpkm_per_sample$Geneid[fpkm_per_sample$ZC103 > 1], ]

#generate Intron ID column
ZC103_no_ir$IntronID <- paste0(ZC103_no_ir$Name, "/", ZC103_no_ir$Chr, ":", ZC103_no_ir$Start, "-", ZC103_no_ir$End, ":", ZC103_no_ir$Strand)

#final list of non-retained introns
ZC10_no_ir <- do.call("rbind", list(ZC101_no_ir, ZC102_no_ir, ZC103_no_ir)) %>% 
  select(IntronID, Geneid, GeneName, Chr, Start, End, Strand) %>% 
  distinct() #157176

ZC10_no_ir <- ZC10_no_ir[!ZC10_no_ir$IntronID %in% ZC10_ir$IntronID, ] #156995


#15 dpf

#15dpf_1
ZC151_no_ir <- subset(ZC151, IntronDepth < 5 & IRratio < 0.01)

ZC151_no_ir$Geneid <- str_match(ZC151_no_ir$Name, "/\\s*(.*?)\\s*/")[, 2]
ZC151_no_ir$GeneName <- sub("\\/.*", "", ZC151_no_ir$Name)
ZC151_no_ir <- ZC151_no_ir[ZC151_no_ir$Geneid %in% fpkm_per_sample$Geneid[fpkm_per_sample$ZC151 > 1], ]

#generate Intron ID column
ZC151_no_ir$IntronID <- paste0(ZC151_no_ir$Name, "/", ZC151_no_ir$Chr, ":", ZC151_no_ir$Start, "-", ZC151_no_ir$End, ":", ZC151_no_ir$Strand)

#15dpf_2
ZC152_no_ir <- subset(ZC152, IntronDepth < 5 & IRratio < 0.01)

ZC152_no_ir$Geneid <- str_match(ZC152_no_ir$Name, "/\\s*(.*?)\\s*/")[, 2]
ZC152_no_ir$GeneName <- sub("\\/.*", "", ZC152_no_ir$Name)
ZC152_no_ir <- ZC152_no_ir[ZC152_no_ir$Geneid %in% fpkm_per_sample$Geneid[fpkm_per_sample$ZC152 > 1], ]

#generate Intron ID column
ZC152_no_ir$IntronID <- paste0(ZC152_no_ir$Name, "/", ZC152_no_ir$Chr, ":", ZC152_no_ir$Start, "-", ZC152_no_ir$End, ":", ZC152_no_ir$Strand)

#15dpf_3
ZC153_no_ir <- subset(ZC153, IntronDepth < 5 & IRratio < 0.01)

ZC153_no_ir$Geneid <- str_match(ZC153_no_ir$Name, "/\\s*(.*?)\\s*/")[, 2]
ZC153_no_ir$GeneName <- sub("\\/.*", "", ZC153_no_ir$Name)
ZC153_no_ir <- ZC153_no_ir[ZC153_no_ir$Geneid %in% fpkm_per_sample$Geneid[fpkm_per_sample$ZC153 > 1], ]

#generate Intron ID column
ZC153_no_ir$IntronID <- paste0(ZC153_no_ir$Name, "/", ZC153_no_ir$Chr, ":", ZC153_no_ir$Start, "-", ZC153_no_ir$End, ":", ZC153_no_ir$Strand)

#final list of non-retained introns
ZC15_no_ir <- do.call("rbind", list(ZC151_no_ir, ZC152_no_ir, ZC153_no_ir)) %>% 
  select(IntronID, Geneid, GeneName, Chr, Start, End, Strand) %>% 
  distinct() #153665

ZC15_no_ir <- ZC15_no_ir[!ZC15_no_ir$IntronID %in% ZC15_ir$IntronID, ] #153520


#10 dpf (HFD)

#10dpf_1 (HFD)
ZHF101_no_ir <- subset(ZHF101, IntronDepth < 5 & IRratio < 0.01)

ZHF101_no_ir$Geneid <- str_match(ZHF101_no_ir$Name, "/\\s*(.*?)\\s*/")[, 2]
ZHF101_no_ir$GeneName <- sub("\\/.*", "", ZHF101_no_ir$Name)
ZHF101_no_ir <- ZHF101_no_ir[ZHF101_no_ir$Geneid %in% fpkm_per_sample$Geneid[fpkm_per_sample$ZHF101 > 1], ]

#generate Intron ID column
ZHF101_no_ir$IntronID <- paste0(ZHF101_no_ir$Name, "/", ZHF101_no_ir$Chr, ":", ZHF101_no_ir$Start, "-", ZHF101_no_ir$End, ":", ZHF101_no_ir$Strand)

#10dpf_2 (HFD)
ZHF102_no_ir <- subset(ZHF102, IntronDepth < 5 & IRratio < 0.01)

ZHF102_no_ir$Geneid <- str_match(ZHF102_no_ir$Name, "/\\s*(.*?)\\s*/")[, 2]
ZHF102_no_ir$GeneName <- sub("\\/.*", "", ZHF102_no_ir$Name)
ZHF102_no_ir <- ZHF102_no_ir[ZHF102_no_ir$Geneid %in% fpkm_per_sample$Geneid[fpkm_per_sample$ZHF102 > 1], ]

#generate Intron ID column
ZHF102_no_ir$IntronID <- paste0(ZHF102_no_ir$Name, "/", ZHF102_no_ir$Chr, ":", ZHF102_no_ir$Start, "-", ZHF102_no_ir$End, ":", ZHF102_no_ir$Strand)

#10dpf_3 (HFD)
ZHF103_no_ir <- subset(ZHF103, IntronDepth < 5 & IRratio < 0.01)

ZHF103_no_ir$Geneid <- str_match(ZHF103_no_ir$Name, "/\\s*(.*?)\\s*/")[, 2]
ZHF103_no_ir$GeneName <- sub("\\/.*", "", ZHF103_no_ir$Name)
ZHF103_no_ir <- ZHF103_no_ir[ZHF103_no_ir$Geneid %in% fpkm_per_sample$Geneid[fpkm_per_sample$ZHF103 > 1], ]

#generate Intron ID column
ZHF103_no_ir$IntronID <- paste0(ZHF103_no_ir$Name, "/", ZHF103_no_ir$Chr, ":", ZHF103_no_ir$Start, "-", ZHF103_no_ir$End, ":", ZHF103_no_ir$Strand)

#final list of non-retained introns
ZHF10_no_ir <- do.call("rbind", list(ZHF101_no_ir, ZHF102_no_ir, ZHF103_no_ir)) %>% 
  select(IntronID, Geneid, GeneName, Chr, Start, End, Strand) %>% 
  distinct() #158416

ZHF10_no_ir <- ZHF10_no_ir[!ZHF10_no_ir$IntronID %in% ZHF10_ir$IntronID, ] #158307


#save tables

#4 dpf
write.table(ZC4_no_ir, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/IR events/Zebrafish 4dpf-ZC4 non-retained introns.txt", quote = F, sep = "\t", row.names = F)

#10 dpf
write.table(ZC10_no_ir, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/IR events/Zebrafish 10dpf-ZC10 non-retained introns.txt", quote = F, sep = "\t", row.names = F)

#15 dpf
write.table(ZC15_no_ir, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/IR events/Zebrafish 15dpf-ZC15 non-retained introns.txt", quote = F, sep = "\t", row.names = F)

#10 dpf (HFD)
write.table(ZHF10_no_ir, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/IR events/Zebrafish 10dpf-HFD-ZHF10 non-retained introns.txt", quote = F, sep = "\t", row.names = F)

