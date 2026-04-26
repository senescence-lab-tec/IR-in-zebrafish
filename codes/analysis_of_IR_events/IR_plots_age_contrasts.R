#this code includes:

#heatmap of the differentially retained introns identified during development

library(tidyverse)
library(pheatmap)
library(RColorBrewer)
library(viridis)


# heatmap of the differentially retained introns --------------------------


#load the tables containing the differentially retained introns
diffIR_10vs4dpf <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Differential IR/Results/Zebrafish sig diff IR 10 dpf vs 4 dpf.txt", header = TRUE, sep = "\t")
diffIR_15vs4dpf <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Differential IR/Results/Zebrafish sig diff IR 15 dpf vs 4 dpf.txt", header = TRUE, sep = "\t")
diffIR_15vs10dpf <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Differential IR/Results/Zebrafish sig diff IR 15 dpf vs 10 dpf.txt", header = TRUE, sep = "\t")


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

#15 dpf
ZC151 <- read.delim("D:/PhD thesis/My data/Zebrafish/irfinder/ZC151_S18/IRFinder-IR-dir.txt", header = TRUE, sep = "\t")
ZC152 <- read.delim("D:/PhD thesis/My data/Zebrafish/irfinder/ZC152_S24/IRFinder-IR-dir.txt", header = TRUE, sep = "\t")
ZC153 <- read.delim("D:/PhD thesis/My data/Zebrafish/irfinder/ZC153_S30/IRFinder-IR-dir.txt", header = TRUE, sep = "\t")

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

#15 dpf
ZC15_all <- purrr::reduce(list(ZC151, ZC152, ZC153), inner_join, by = c("Chr", "Start", "End", "Name", "Null", "Strand"))
ZC15_all$IRratio.mean <- rowMeans(ZC15_all[, c(20, 35, 50)])

#generate Intron ID column
ZC15_all$IntronID <- paste(ZC15_all$Name, ZC15_all$Chr, sep = "/")
ZC15_all$IntronID <- paste(ZC15_all$IntronID, ZC15_all$Start, sep = ":")
ZC15_all$IntronID <- paste(ZC15_all$IntronID, ZC15_all$End, sep = "-")
ZC15_all$IntronID <- paste(ZC15_all$IntronID, ZC15_all$Strand, sep = ":")

ZC15_all <- ZC15_all[, c(53, 52)]

#generate final table for heatmap

#identify the total number of differentially retained introns
diffIR_all <- data.frame(IntronID = unique(c(diffIR_10vs4dpf$IntronID, diffIR_15vs4dpf$IntronID, diffIR_15vs10dpf$IntronID))) #1382 differentially retained introns identified across the three contrasts

#add mean IR ratio values
diffIR_all <- diffIR_all %>% 
  left_join(ZC4_all, by = "IntronID")

names(diffIR_all)[2] <- "4 dpf"

diffIR_all <- diffIR_all %>% 
  left_join(ZC10_all, by = "IntronID")

names(diffIR_all)[3] <- "10 dpf"

diffIR_all <- diffIR_all %>% 
  left_join(ZC15_all, by = "IntronID")

names(diffIR_all)[4] <- "15 dpf"

rownames(diffIR_all) <- diffIR_all$IntronID
diffIR_all$IntronID <- NULL

#generate heatmap
my_colors <- rev(colorRampPalette(brewer.pal(9, "PuOr"))(50))

pheatmap(diffIR_all, 
         cluster_rows = T, 
         cluster_cols = F, 
         treeheight_row = F, 
         show_rownames = F, 
         scale = "row", 
         border_color = NA, 
         color = my_colors, 
         clustering_method = "centroid", 
         angle_col = 0)


