#analysis of splice sites strength in No IR, All IR, Diff IR
#contrasts: 10vs4 dpf, 15vs4 dpf, 15vs10 dpf, 10HFDvs4 dpf, 10HFDvs10 dpf


library(plyr)
library(tidyverse)


#load data (tables that were generated for Dr Silvia)
ZC10vsZC4 <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Files for Dr Silvia-Fig 4/Figure A/Final files/Zebrafish 10vs4 dpf introns with sequences.txt", header = TRUE, sep = "\t")
ZC15vsZC4 <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Files for Dr Silvia-Fig 4/Figure A/Final files/Zebrafish 15vs4 dpf introns with sequences.txt", header = TRUE, sep = "\t")
ZC15vsZC10 <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Files for Dr Silvia-Fig 4/Figure A/Final files/Zebrafish 15vs10 dpf introns with sequences.txt", header = TRUE, sep = "\t")
ZHF10vsZC4 <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Files for Dr Silvia-Fig 4/Figure A/Final files/Zebrafish 10HFDvs4 dpf introns with sequences.txt", header = TRUE, sep = "\t")
ZHF10vsZC10 <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Files for Dr Silvia-Fig 4/Figure A/Final files/Zebrafish 10HFDvs10 dpf introns with sequences.txt", header = TRUE, sep = "\t")


#remove the column containing intron sequences
ZC10vsZC4$Sequence <- NULL
ZC15vsZC4$Sequence <- NULL
ZC15vsZC10$Sequence <- NULL
ZHF10vsZC4$Sequence <- NULL
ZHF10vsZC10$Sequence <- NULL


#add intron length column
ZC10vsZC4$Length <- ZC10vsZC4$End - ZC10vsZC4$Start
ZC15vsZC4$Length <- ZC15vsZC4$End - ZC15vsZC4$Start
ZC15vsZC10$Length <- ZC15vsZC10$End - ZC15vsZC10$Start
ZHF10vsZC4$Length <- ZHF10vsZC4$End - ZHF10vsZC4$Start
ZHF10vsZC10$Length <- ZHF10vsZC10$End - ZHF10vsZC10$Start


#add Null column to later generate the bed files
ZC10vsZC4$Null <- 0
ZC15vsZC4$Null <- 0
ZC15vsZC10$Null <- 0
ZHF10vsZC4$Null <- 0
ZHF10vsZC10$Null <- 0


#generate bed files containing the coordinates for the 5´ and 3´ splice sites

#10vs4 dpf

#subset by category
ZC10vsZC4_NoIR <- subset(ZC10vsZC4, Category == "No IR")
ZC10vsZC4_AllIR <- subset(ZC10vsZC4, Category == "All IR")
ZC10vsZC4_DiffIR <- subset(ZC10vsZC4, Category == "Diff IR")


#coordinates for 5ss and 3ss

#No IR
ZC10vsZC4_NoIR_5ss <- ZC10vsZC4_NoIR %>% 
  mutate(Start_5ss = ifelse(Strand == "+", Start - 3, End - 6)) %>% 
  mutate(End_5ss = ifelse(Strand == "+", Start + 6, End + 3))

ZC10vsZC4_NoIR_3ss <- ZC10vsZC4_NoIR %>% 
  mutate(Start_3ss = ifelse(Strand == "+", End - 20, Start - 3)) %>% 
  mutate(End_3ss = ifelse(Strand == "+", End + 3, Start + 20))


#All IR
ZC10vsZC4_AllIR_5ss <- ZC10vsZC4_AllIR %>% 
  mutate(Start_5ss = ifelse(Strand == "+", Start - 3, End - 6)) %>% 
  mutate(End_5ss = ifelse(Strand == "+", Start + 6, End + 3))

ZC10vsZC4_AllIR_3ss <- ZC10vsZC4_AllIR %>% 
  mutate(Start_3ss = ifelse(Strand == "+", End - 20, Start - 3)) %>% 
  mutate(End_3ss = ifelse(Strand == "+", End + 3, Start + 20))


#Diff IR
ZC10vsZC4_DiffIR_5ss <- ZC10vsZC4_DiffIR %>% 
  mutate(Start_5ss = ifelse(Strand == "+", Start - 3, End - 6)) %>% 
  mutate(End_5ss = ifelse(Strand == "+", Start + 6, End + 3))

ZC10vsZC4_DiffIR_3ss <- ZC10vsZC4_DiffIR %>% 
  mutate(Start_3ss = ifelse(Strand == "+", End - 20, Start - 3)) %>% 
  mutate(End_3ss = ifelse(Strand == "+", End + 3, Start + 20))


#generate final bed for 5ss and 3ss coordinates

#No IR
ZC10vsZC4_NoIR_5ss <- ZC10vsZC4_NoIR_5ss[, c(4, 11, 12, 1, 10, 7)]
ZC10vsZC4_NoIR_3ss <- ZC10vsZC4_NoIR_3ss[, c(4, 11, 12, 1, 10, 7)]


#All IR
ZC10vsZC4_AllIR_5ss <- ZC10vsZC4_AllIR_5ss[, c(4, 11, 12, 1, 10, 7)]
ZC10vsZC4_AllIR_3ss <- ZC10vsZC4_AllIR_3ss[, c(4, 11, 12, 1, 10, 7)]


#Diff IR
ZC10vsZC4_DiffIR_5ss <- ZC10vsZC4_DiffIR_5ss[, c(4, 11, 12, 1, 10, 7)]
ZC10vsZC4_DiffIR_3ss <- ZC10vsZC4_DiffIR_3ss[, c(4, 11, 12, 1, 10, 7)]


#save tables

#No IR
#write.table(ZC10vsZC4_NoIR_5ss, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/SS strength final/bed/NoIR_5SS_10vs4dpf.bed", quote = F, sep = "\t", row.names = F, col.names = F)
#write.table(ZC10vsZC4_NoIR_3ss, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/SS strength final/bed/NoIR_3SS_10vs4dpf.bed", quote = F, sep = "\t", row.names = F, col.names = F)


#All IR
#write.table(ZC10vsZC4_AllIR_5ss, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/SS strength final/bed/AllIR_5SS_10vs4dpf.bed", quote = F, sep = "\t", row.names = F, col.names = F)
#write.table(ZC10vsZC4_AllIR_3ss, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/SS strength final/bed/AllIR_3SS_10vs4dpf.bed", quote = F, sep = "\t", row.names = F, col.names = F)


#Diff IR
#write.table(ZC10vsZC4_DiffIR_5ss, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/SS strength final/bed/DiffIR_5SS_10vs4dpf.bed", quote = F, sep = "\t", row.names = F, col.names = F)
#write.table(ZC10vsZC4_DiffIR_3ss, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/SS strength final/bed/DiffIR_3SS_10vs4dpf.bed", quote = F, sep = "\t", row.names = F, col.names = F)


#15vs4 dpf

#subset by category
ZC15vsZC4_NoIR <- subset(ZC15vsZC4, Category == "No IR")
ZC15vsZC4_AllIR <- subset(ZC15vsZC4, Category == "All IR")
ZC15vsZC4_DiffIR <- subset(ZC15vsZC4, Category == "Diff IR")


#coordinates for 5ss and 3ss

#No IR
ZC15vsZC4_NoIR_5ss <- ZC15vsZC4_NoIR %>% 
  mutate(Start_5ss = ifelse(Strand == "+", Start - 3, End - 6)) %>% 
  mutate(End_5ss = ifelse(Strand == "+", Start + 6, End + 3))

ZC15vsZC4_NoIR_3ss <- ZC15vsZC4_NoIR %>% 
  mutate(Start_3ss = ifelse(Strand == "+", End - 20, Start - 3)) %>% 
  mutate(End_3ss = ifelse(Strand == "+", End + 3, Start + 20))


#All IR
ZC15vsZC4_AllIR_5ss <- ZC15vsZC4_AllIR %>% 
  mutate(Start_5ss = ifelse(Strand == "+", Start - 3, End - 6)) %>% 
  mutate(End_5ss = ifelse(Strand == "+", Start + 6, End + 3))

ZC15vsZC4_AllIR_3ss <- ZC15vsZC4_AllIR %>% 
  mutate(Start_3ss = ifelse(Strand == "+", End - 20, Start - 3)) %>% 
  mutate(End_3ss = ifelse(Strand == "+", End + 3, Start + 20))


#Diff IR
ZC15vsZC4_DiffIR_5ss <- ZC15vsZC4_DiffIR %>% 
  mutate(Start_5ss = ifelse(Strand == "+", Start - 3, End - 6)) %>% 
  mutate(End_5ss = ifelse(Strand == "+", Start + 6, End + 3))

ZC15vsZC4_DiffIR_3ss <- ZC15vsZC4_DiffIR %>% 
  mutate(Start_3ss = ifelse(Strand == "+", End - 20, Start - 3)) %>% 
  mutate(End_3ss = ifelse(Strand == "+", End + 3, Start + 20))


#generate final bed for 5ss and 3ss coordinates

#No IR
ZC15vsZC4_NoIR_5ss <- ZC15vsZC4_NoIR_5ss[, c(4, 11, 12, 1, 10, 7)]
ZC15vsZC4_NoIR_3ss <- ZC15vsZC4_NoIR_3ss[, c(4, 11, 12, 1, 10, 7)]


#All IR
ZC15vsZC4_AllIR_5ss <- ZC15vsZC4_AllIR_5ss[, c(4, 11, 12, 1, 10, 7)]
ZC15vsZC4_AllIR_3ss <- ZC15vsZC4_AllIR_3ss[, c(4, 11, 12, 1, 10, 7)]


#Diff IR
ZC15vsZC4_DiffIR_5ss <- ZC15vsZC4_DiffIR_5ss[, c(4, 11, 12, 1, 10, 7)]
ZC15vsZC4_DiffIR_3ss <- ZC15vsZC4_DiffIR_3ss[, c(4, 11, 12, 1, 10, 7)]


#save tables

#No IR
#write.table(ZC15vsZC4_NoIR_5ss, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/SS strength final/bed/NoIR_5SS_15vs4dpf.bed", quote = F, sep = "\t", row.names = F, col.names = F)
#write.table(ZC15vsZC4_NoIR_3ss, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/SS strength final/bed/NoIR_3SS_15vs4dpf.bed", quote = F, sep = "\t", row.names = F, col.names = F)


#All IR
#write.table(ZC15vsZC4_AllIR_5ss, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/SS strength final/bed/AllIR_5SS_15vs4dpf.bed", quote = F, sep = "\t", row.names = F, col.names = F)
#write.table(ZC15vsZC4_AllIR_3ss, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/SS strength final/bed/AllIR_3SS_15vs4dpf.bed", quote = F, sep = "\t", row.names = F, col.names = F)


#Diff IR
#write.table(ZC15vsZC4_DiffIR_5ss, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/SS strength final/bed/DiffIR_5SS_15vs4dpf.bed", quote = F, sep = "\t", row.names = F, col.names = F)
#write.table(ZC15vsZC4_DiffIR_3ss, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/SS strength final/bed/DiffIR_3SS_15vs4dpf.bed", quote = F, sep = "\t", row.names = F, col.names = F)


#15vs10 dpf

#subset by category
ZC15vsZC10_NoIR <- subset(ZC15vsZC10, Category == "No IR")
ZC15vsZC10_AllIR <- subset(ZC15vsZC10, Category == "All IR")
ZC15vsZC10_DiffIR <- subset(ZC15vsZC10, Category == "Diff IR")


#coordinates for 5ss and 3ss

#No IR
ZC15vsZC10_NoIR_5ss <- ZC15vsZC10_NoIR %>% 
  mutate(Start_5ss = ifelse(Strand == "+", Start - 3, End - 6)) %>% 
  mutate(End_5ss = ifelse(Strand == "+", Start + 6, End + 3))

ZC15vsZC10_NoIR_3ss <- ZC15vsZC10_NoIR %>% 
  mutate(Start_3ss = ifelse(Strand == "+", End - 20, Start - 3)) %>% 
  mutate(End_3ss = ifelse(Strand == "+", End + 3, Start + 20))


#All IR
ZC15vsZC10_AllIR_5ss <- ZC15vsZC10_AllIR %>% 
  mutate(Start_5ss = ifelse(Strand == "+", Start - 3, End - 6)) %>% 
  mutate(End_5ss = ifelse(Strand == "+", Start + 6, End + 3))

ZC15vsZC10_AllIR_3ss <- ZC15vsZC10_AllIR %>% 
  mutate(Start_3ss = ifelse(Strand == "+", End - 20, Start - 3)) %>% 
  mutate(End_3ss = ifelse(Strand == "+", End + 3, Start + 20))


#Diff IR
ZC15vsZC10_DiffIR_5ss <- ZC15vsZC10_DiffIR %>% 
  mutate(Start_5ss = ifelse(Strand == "+", Start - 3, End - 6)) %>% 
  mutate(End_5ss = ifelse(Strand == "+", Start + 6, End + 3))

ZC15vsZC10_DiffIR_3ss <- ZC15vsZC10_DiffIR %>% 
  mutate(Start_3ss = ifelse(Strand == "+", End - 20, Start - 3)) %>% 
  mutate(End_3ss = ifelse(Strand == "+", End + 3, Start + 20))


#generate final bed for 5ss and 3ss coordinates

#No IR
ZC15vsZC10_NoIR_5ss <- ZC15vsZC10_NoIR_5ss[, c(4, 11, 12, 1, 10, 7)]
ZC15vsZC10_NoIR_3ss <- ZC15vsZC10_NoIR_3ss[, c(4, 11, 12, 1, 10, 7)]


#All IR
ZC15vsZC10_AllIR_5ss <- ZC15vsZC10_AllIR_5ss[, c(4, 11, 12, 1, 10, 7)]
ZC15vsZC10_AllIR_3ss <- ZC15vsZC10_AllIR_3ss[, c(4, 11, 12, 1, 10, 7)]


#Diff IR
ZC15vsZC10_DiffIR_5ss <- ZC15vsZC10_DiffIR_5ss[, c(4, 11, 12, 1, 10, 7)]
ZC15vsZC10_DiffIR_3ss <- ZC15vsZC10_DiffIR_3ss[, c(4, 11, 12, 1, 10, 7)]


#save tables

#No IR
#write.table(ZC15vsZC10_NoIR_5ss, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/SS strength final/bed/NoIR_5SS_15vs10dpf.bed", quote = F, sep = "\t", row.names = F, col.names = F)
#write.table(ZC15vsZC10_NoIR_3ss, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/SS strength final/bed/NoIR_3SS_15vs10dpf.bed", quote = F, sep = "\t", row.names = F, col.names = F)


#All IR
#write.table(ZC15vsZC10_AllIR_5ss, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/SS strength final/bed/AllIR_5SS_15vs10dpf.bed", quote = F, sep = "\t", row.names = F, col.names = F)
#write.table(ZC15vsZC10_AllIR_3ss, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/SS strength final/bed/AllIR_3SS_15vs10dpf.bed", quote = F, sep = "\t", row.names = F, col.names = F)


#Diff IR
#write.table(ZC15vsZC10_DiffIR_5ss, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/SS strength final/bed/DiffIR_5SS_15vs10dpf.bed", quote = F, sep = "\t", row.names = F, col.names = F)
#write.table(ZC15vsZC10_DiffIR_3ss, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/SS strength final/bed/DiffIR_3SS_15vs10dpf.bed", quote = F, sep = "\t", row.names = F, col.names = F)


#10HFDvs4 dpf

#subset by category
ZHF10vsZC4_NoIR <- subset(ZHF10vsZC4, Category == "No IR")
ZHF10vsZC4_AllIR <- subset(ZHF10vsZC4, Category == "All IR")
ZHF10vsZC4_DiffIR <- subset(ZHF10vsZC4, Category == "Diff IR")


#coordinates for 5ss and 3ss

#No IR
ZHF10vsZC4_NoIR_5ss <- ZHF10vsZC4_NoIR %>% 
  mutate(Start_5ss = ifelse(Strand == "+", Start - 3, End - 6)) %>% 
  mutate(End_5ss = ifelse(Strand == "+", Start + 6, End + 3))

ZHF10vsZC4_NoIR_3ss <- ZHF10vsZC4_NoIR %>% 
  mutate(Start_3ss = ifelse(Strand == "+", End - 20, Start - 3)) %>% 
  mutate(End_3ss = ifelse(Strand == "+", End + 3, Start + 20))


#All IR
ZHF10vsZC4_AllIR_5ss <- ZHF10vsZC4_AllIR %>% 
  mutate(Start_5ss = ifelse(Strand == "+", Start - 3, End - 6)) %>% 
  mutate(End_5ss = ifelse(Strand == "+", Start + 6, End + 3))

ZHF10vsZC4_AllIR_3ss <- ZHF10vsZC4_AllIR %>% 
  mutate(Start_3ss = ifelse(Strand == "+", End - 20, Start - 3)) %>% 
  mutate(End_3ss = ifelse(Strand == "+", End + 3, Start + 20))


#Diff IR
ZHF10vsZC4_DiffIR_5ss <- ZHF10vsZC4_DiffIR %>% 
  mutate(Start_5ss = ifelse(Strand == "+", Start - 3, End - 6)) %>% 
  mutate(End_5ss = ifelse(Strand == "+", Start + 6, End + 3))

ZHF10vsZC4_DiffIR_3ss <- ZHF10vsZC4_DiffIR %>% 
  mutate(Start_3ss = ifelse(Strand == "+", End - 20, Start - 3)) %>% 
  mutate(End_3ss = ifelse(Strand == "+", End + 3, Start + 20))


#generate final bed for 5ss and 3ss coordinates

#No IR
ZHF10vsZC4_NoIR_5ss <- ZHF10vsZC4_NoIR_5ss[, c(4, 11, 12, 1, 10, 7)]
ZHF10vsZC4_NoIR_3ss <- ZHF10vsZC4_NoIR_3ss[, c(4, 11, 12, 1, 10, 7)]


#All IR
ZHF10vsZC4_AllIR_5ss <- ZHF10vsZC4_AllIR_5ss[, c(4, 11, 12, 1, 10, 7)]
ZHF10vsZC4_AllIR_3ss <- ZHF10vsZC4_AllIR_3ss[, c(4, 11, 12, 1, 10, 7)]


#Diff IR
ZHF10vsZC4_DiffIR_5ss <- ZHF10vsZC4_DiffIR_5ss[, c(4, 11, 12, 1, 10, 7)]
ZHF10vsZC4_DiffIR_3ss <- ZHF10vsZC4_DiffIR_3ss[, c(4, 11, 12, 1, 10, 7)]


#save tables

#No IR
#write.table(ZHF10vsZC4_NoIR_5ss, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/SS strength final/bed/NoIR_5SS_10HFDvs4dpf.bed", quote = F, sep = "\t", row.names = F, col.names = F)
#write.table(ZHF10vsZC4_NoIR_3ss, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/SS strength final/bed/NoIR_3SS_10HFDvs4dpf.bed", quote = F, sep = "\t", row.names = F, col.names = F)


#All IR
#write.table(ZHF10vsZC4_AllIR_5ss, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/SS strength final/bed/AllIR_5SS_10HFDvs4dpf.bed", quote = F, sep = "\t", row.names = F, col.names = F)
#write.table(ZHF10vsZC4_AllIR_3ss, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/SS strength final/bed/AllIR_3SS_10HFDvs4dpf.bed", quote = F, sep = "\t", row.names = F, col.names = F)


#Diff IR
#write.table(ZHF10vsZC4_DiffIR_5ss, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/SS strength final/bed/DiffIR_5SS_10HFDvs4dpf.bed", quote = F, sep = "\t", row.names = F, col.names = F)
#write.table(ZHF10vsZC4_DiffIR_3ss, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/SS strength final/bed/DiffIR_3SS_10HFDvs4dpf.bed", quote = F, sep = "\t", row.names = F, col.names = F)


#10HFDvs10 dpf

#subset by category
ZHF10vsZC10_NoIR <- subset(ZHF10vsZC10, Category == "No IR")
ZHF10vsZC10_AllIR <- subset(ZHF10vsZC10, Category == "All IR")
ZHF10vsZC10_DiffIR <- subset(ZHF10vsZC10, Category == "Diff IR")


#coordinates for 5ss and 3ss

#No IR
ZHF10vsZC10_NoIR_5ss <- ZHF10vsZC10_NoIR %>% 
  mutate(Start_5ss = ifelse(Strand == "+", Start - 3, End - 6)) %>% 
  mutate(End_5ss = ifelse(Strand == "+", Start + 6, End + 3))

ZHF10vsZC10_NoIR_3ss <- ZHF10vsZC10_NoIR %>% 
  mutate(Start_3ss = ifelse(Strand == "+", End - 20, Start - 3)) %>% 
  mutate(End_3ss = ifelse(Strand == "+", End + 3, Start + 20))


#All IR
ZHF10vsZC10_AllIR_5ss <- ZHF10vsZC10_AllIR %>% 
  mutate(Start_5ss = ifelse(Strand == "+", Start - 3, End - 6)) %>% 
  mutate(End_5ss = ifelse(Strand == "+", Start + 6, End + 3))

ZHF10vsZC10_AllIR_3ss <- ZHF10vsZC10_AllIR %>% 
  mutate(Start_3ss = ifelse(Strand == "+", End - 20, Start - 3)) %>% 
  mutate(End_3ss = ifelse(Strand == "+", End + 3, Start + 20))


#Diff IR
ZHF10vsZC10_DiffIR_5ss <- ZHF10vsZC10_DiffIR %>% 
  mutate(Start_5ss = ifelse(Strand == "+", Start - 3, End - 6)) %>% 
  mutate(End_5ss = ifelse(Strand == "+", Start + 6, End + 3))

ZHF10vsZC10_DiffIR_3ss <- ZHF10vsZC10_DiffIR %>% 
  mutate(Start_3ss = ifelse(Strand == "+", End - 20, Start - 3)) %>% 
  mutate(End_3ss = ifelse(Strand == "+", End + 3, Start + 20))


#generate final bed for 5ss and 3ss coordinates

#No IR
ZHF10vsZC10_NoIR_5ss <- ZHF10vsZC10_NoIR_5ss[, c(4, 11, 12, 1, 10, 7)]
ZHF10vsZC10_NoIR_3ss <- ZHF10vsZC10_NoIR_3ss[, c(4, 11, 12, 1, 10, 7)]


#All IR
ZHF10vsZC10_AllIR_5ss <- ZHF10vsZC10_AllIR_5ss[, c(4, 11, 12, 1, 10, 7)]
ZHF10vsZC10_AllIR_3ss <- ZHF10vsZC10_AllIR_3ss[, c(4, 11, 12, 1, 10, 7)]


#Diff IR
ZHF10vsZC10_DiffIR_5ss <- ZHF10vsZC10_DiffIR_5ss[, c(4, 11, 12, 1, 10, 7)]
ZHF10vsZC10_DiffIR_3ss <- ZHF10vsZC10_DiffIR_3ss[, c(4, 11, 12, 1, 10, 7)]


#save tables

#No IR
#write.table(ZHF10vsZC10_NoIR_5ss, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/SS strength final/bed/NoIR_5SS_10HFDvs10dpf.bed", quote = F, sep = "\t", row.names = F, col.names = F)
#write.table(ZHF10vsZC10_NoIR_3ss, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/SS strength final/bed/NoIR_3SS_10HFDvs10dpf.bed", quote = F, sep = "\t", row.names = F, col.names = F)


#All IR
#write.table(ZHF10vsZC10_AllIR_5ss, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/SS strength final/bed/AllIR_5SS_10HFDvs10dpf.bed", quote = F, sep = "\t", row.names = F, col.names = F)
#write.table(ZHF10vsZC10_AllIR_3ss, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/SS strength final/bed/AllIR_3SS_10HFDvs10dpf.bed", quote = F, sep = "\t", row.names = F, col.names = F)


#Diff IR
#write.table(ZHF10vsZC10_DiffIR_5ss, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/SS strength final/bed/DiffIR_5SS_10HFDvs10dpf.bed", quote = F, sep = "\t", row.names = F, col.names = F)
#write.table(ZHF10vsZC10_DiffIR_3ss, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/SS strength final/bed/DiffIR_3SS_10HFDvs10dpf.bed", quote = F, sep = "\t", row.names = F, col.names = F)


#5SS and 3SS entropy analysis


#load the results from the MaxEntScan tool (maximum entropy model)


#10vs4 dpf


#5SS

#No IR
ZC10vsZC4_NoIR_5ss_MaxEnt <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/SS strength final/results/NoIR_5SS_10vs4dpf_woN.txt", header = F, sep = "\t")

ZC10vsZC4_NoIR_5ss_MaxEnt <- ZC10vsZC4_NoIR_5ss_MaxEnt[, 2]

ZC10vsZC4_NoIR_5ss_MaxEnt <- ZC10vsZC4_NoIR_5ss_MaxEnt[nzchar(ZC10vsZC4_NoIR_5ss_MaxEnt)]

ZC10vsZC4_NoIR_5ss_MaxEnt <-gsub(".*: ", "", ZC10vsZC4_NoIR_5ss_MaxEnt)

ZC10vsZC4_NoIR_5ss_MaxEnt <- data.frame(score = as.numeric(ZC10vsZC4_NoIR_5ss_MaxEnt), 
                                        SS = "5SS", 
                                        Category = "No IR", 
                                        Contrast = "10vs4 dpf")


#All IR
ZC10vsZC4_AllIR_5ss_MaxEnt <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/SS strength final/results/AllIR_5SS_10vs4dpf_woN.txt", header = F, sep = "\t")

ZC10vsZC4_AllIR_5ss_MaxEnt <- ZC10vsZC4_AllIR_5ss_MaxEnt[, 2]

ZC10vsZC4_AllIR_5ss_MaxEnt <- ZC10vsZC4_AllIR_5ss_MaxEnt[nzchar(ZC10vsZC4_AllIR_5ss_MaxEnt)]

ZC10vsZC4_AllIR_5ss_MaxEnt <-gsub(".*: ", "", ZC10vsZC4_AllIR_5ss_MaxEnt)

ZC10vsZC4_AllIR_5ss_MaxEnt <- data.frame(score = as.numeric(ZC10vsZC4_AllIR_5ss_MaxEnt), 
                                         SS = "5SS", 
                                         Category = "All IR", 
                                         Contrast = "10vs4 dpf")


#Diff IR
ZC10vsZC4_DiffIR_5ss_MaxEnt <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/SS strength final/results/DiffIR_5SS_10vs4dpf_woN.txt", header = F, sep = "\t")

ZC10vsZC4_DiffIR_5ss_MaxEnt <- ZC10vsZC4_DiffIR_5ss_MaxEnt[, 2]

ZC10vsZC4_DiffIR_5ss_MaxEnt <- ZC10vsZC4_DiffIR_5ss_MaxEnt[nzchar(ZC10vsZC4_DiffIR_5ss_MaxEnt)]

ZC10vsZC4_DiffIR_5ss_MaxEnt <-gsub(".*: ", "", ZC10vsZC4_DiffIR_5ss_MaxEnt)

ZC10vsZC4_DiffIR_5ss_MaxEnt <- data.frame(score = as.numeric(ZC10vsZC4_DiffIR_5ss_MaxEnt), 
                                          SS = "5SS", 
                                          Category = "Diff IR", 
                                          Contrast = "10vs4 dpf")


#3SS

#No IR
ZC10vsZC4_NoIR_3ss_MaxEnt <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/SS strength final/results/NoIR_3SS_10vs4dpf_woN.txt", header = F, sep = "\t")

ZC10vsZC4_NoIR_3ss_MaxEnt <- ZC10vsZC4_NoIR_3ss_MaxEnt[, 2]

ZC10vsZC4_NoIR_3ss_MaxEnt <- ZC10vsZC4_NoIR_3ss_MaxEnt[nzchar(ZC10vsZC4_NoIR_3ss_MaxEnt)]

ZC10vsZC4_NoIR_3ss_MaxEnt <-gsub(".*: ", "", ZC10vsZC4_NoIR_3ss_MaxEnt)

ZC10vsZC4_NoIR_3ss_MaxEnt <- data.frame(score = as.numeric(ZC10vsZC4_NoIR_3ss_MaxEnt), 
                                        SS = "3SS", 
                                        Category = "No IR", 
                                        Contrast = "10vs4 dpf")


#All IR
ZC10vsZC4_AllIR_3ss_MaxEnt <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/SS strength final/results/AllIR_3SS_10vs4dpf_woN.txt", header = F, sep = "\t")

ZC10vsZC4_AllIR_3ss_MaxEnt <- ZC10vsZC4_AllIR_3ss_MaxEnt[, 2]

ZC10vsZC4_AllIR_3ss_MaxEnt <- ZC10vsZC4_AllIR_3ss_MaxEnt[nzchar(ZC10vsZC4_AllIR_3ss_MaxEnt)]

ZC10vsZC4_AllIR_3ss_MaxEnt <-gsub(".*: ", "", ZC10vsZC4_AllIR_3ss_MaxEnt)

ZC10vsZC4_AllIR_3ss_MaxEnt <- data.frame(score = as.numeric(ZC10vsZC4_AllIR_3ss_MaxEnt), 
                                         SS = "3SS", 
                                         Category = "All IR", 
                                         Contrast = "10vs4 dpf")


#Diff IR
ZC10vsZC4_DiffIR_3ss_MaxEnt <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/SS strength final/results/DiffIR_3SS_10vs4dpf_woN.txt", header = F, sep = "\t")

ZC10vsZC4_DiffIR_3ss_MaxEnt <- ZC10vsZC4_DiffIR_3ss_MaxEnt[, 2]

ZC10vsZC4_DiffIR_3ss_MaxEnt <- ZC10vsZC4_DiffIR_3ss_MaxEnt[nzchar(ZC10vsZC4_DiffIR_3ss_MaxEnt)]

ZC10vsZC4_DiffIR_3ss_MaxEnt <-gsub(".*: ", "", ZC10vsZC4_DiffIR_3ss_MaxEnt)

ZC10vsZC4_DiffIR_3ss_MaxEnt <- data.frame(score = as.numeric(ZC10vsZC4_DiffIR_3ss_MaxEnt), 
                                          SS = "3SS", 
                                          Category = "Diff IR", 
                                          Contrast = "10vs4 dpf")


#15vs4 dpf


#5SS

#No IR
ZC15vsZC4_NoIR_5ss_MaxEnt <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/SS strength final/results/NoIR_5SS_15vs4dpf_woN.txt", header = F, sep = "\t")

ZC15vsZC4_NoIR_5ss_MaxEnt <- ZC15vsZC4_NoIR_5ss_MaxEnt[, 2]

ZC15vsZC4_NoIR_5ss_MaxEnt <- ZC15vsZC4_NoIR_5ss_MaxEnt[nzchar(ZC15vsZC4_NoIR_5ss_MaxEnt)]

ZC15vsZC4_NoIR_5ss_MaxEnt <-gsub(".*: ", "", ZC15vsZC4_NoIR_5ss_MaxEnt)

ZC15vsZC4_NoIR_5ss_MaxEnt <- data.frame(score = as.numeric(ZC15vsZC4_NoIR_5ss_MaxEnt), 
                                        SS = "5SS", 
                                        Category = "No IR", 
                                        Contrast = "15vs4 dpf")


#All IR
ZC15vsZC4_AllIR_5ss_MaxEnt <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/SS strength final/results/AllIR_5SS_15vs4dpf_woN.txt", header = F, sep = "\t")

ZC15vsZC4_AllIR_5ss_MaxEnt <- ZC15vsZC4_AllIR_5ss_MaxEnt[, 2]

ZC15vsZC4_AllIR_5ss_MaxEnt <- ZC15vsZC4_AllIR_5ss_MaxEnt[nzchar(ZC15vsZC4_AllIR_5ss_MaxEnt)]

ZC15vsZC4_AllIR_5ss_MaxEnt <-gsub(".*: ", "", ZC15vsZC4_AllIR_5ss_MaxEnt)

ZC15vsZC4_AllIR_5ss_MaxEnt <- data.frame(score = as.numeric(ZC15vsZC4_AllIR_5ss_MaxEnt), 
                                         SS = "5SS", 
                                         Category = "All IR", 
                                         Contrast = "15vs4 dpf")


#Diff IR
ZC15vsZC4_DiffIR_5ss_MaxEnt <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/SS strength final/results/DiffIR_5SS_15vs4dpf_woN.txt", header = F, sep = "\t")

ZC15vsZC4_DiffIR_5ss_MaxEnt <- ZC15vsZC4_DiffIR_5ss_MaxEnt[, 2]

ZC15vsZC4_DiffIR_5ss_MaxEnt <- ZC15vsZC4_DiffIR_5ss_MaxEnt[nzchar(ZC15vsZC4_DiffIR_5ss_MaxEnt)]

ZC15vsZC4_DiffIR_5ss_MaxEnt <-gsub(".*: ", "", ZC15vsZC4_DiffIR_5ss_MaxEnt)

ZC15vsZC4_DiffIR_5ss_MaxEnt <- data.frame(score = as.numeric(ZC15vsZC4_DiffIR_5ss_MaxEnt), 
                                          SS = "5SS", 
                                          Category = "Diff IR", 
                                          Contrast = "15vs4 dpf")


#3SS

#No IR
ZC15vsZC4_NoIR_3ss_MaxEnt <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/SS strength final/results/NoIR_3SS_15vs4dpf_woN.txt", header = F, sep = "\t")

ZC15vsZC4_NoIR_3ss_MaxEnt <- ZC15vsZC4_NoIR_3ss_MaxEnt[, 2]

ZC15vsZC4_NoIR_3ss_MaxEnt <- ZC15vsZC4_NoIR_3ss_MaxEnt[nzchar(ZC15vsZC4_NoIR_3ss_MaxEnt)]

ZC15vsZC4_NoIR_3ss_MaxEnt <-gsub(".*: ", "", ZC15vsZC4_NoIR_3ss_MaxEnt)

ZC15vsZC4_NoIR_3ss_MaxEnt <- data.frame(score = as.numeric(ZC15vsZC4_NoIR_3ss_MaxEnt), 
                                        SS = "3SS", 
                                        Category = "No IR", 
                                        Contrast = "15vs4 dpf")


#All IR
ZC15vsZC4_AllIR_3ss_MaxEnt <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/SS strength final/results/AllIR_3SS_15vs4dpf_woN.txt", header = F, sep = "\t")

ZC15vsZC4_AllIR_3ss_MaxEnt <- ZC15vsZC4_AllIR_3ss_MaxEnt[, 2]

ZC15vsZC4_AllIR_3ss_MaxEnt <- ZC15vsZC4_AllIR_3ss_MaxEnt[nzchar(ZC15vsZC4_AllIR_3ss_MaxEnt)]

ZC15vsZC4_AllIR_3ss_MaxEnt <-gsub(".*: ", "", ZC15vsZC4_AllIR_3ss_MaxEnt)

ZC15vsZC4_AllIR_3ss_MaxEnt <- data.frame(score = as.numeric(ZC15vsZC4_AllIR_3ss_MaxEnt), 
                                         SS = "3SS", 
                                         Category = "All IR", 
                                         Contrast = "15vs4 dpf")


#Diff IR
ZC15vsZC4_DiffIR_3ss_MaxEnt <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/SS strength final/results/DiffIR_3SS_15vs4dpf_woN.txt", header = F, sep = "\t")

ZC15vsZC4_DiffIR_3ss_MaxEnt <- ZC15vsZC4_DiffIR_3ss_MaxEnt[, 2]

ZC15vsZC4_DiffIR_3ss_MaxEnt <- ZC15vsZC4_DiffIR_3ss_MaxEnt[nzchar(ZC15vsZC4_DiffIR_3ss_MaxEnt)]

ZC15vsZC4_DiffIR_3ss_MaxEnt <-gsub(".*: ", "", ZC15vsZC4_DiffIR_3ss_MaxEnt)

ZC15vsZC4_DiffIR_3ss_MaxEnt <- data.frame(score = as.numeric(ZC15vsZC4_DiffIR_3ss_MaxEnt), 
                                          SS = "3SS", 
                                          Category = "Diff IR", 
                                          Contrast = "15vs4 dpf")


#15vs10 dpf


#5SS

#No IR
ZC15vsZC10_NoIR_5ss_MaxEnt <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/SS strength final/results/NoIR_5SS_15vs10dpf_woN.txt", header = F, sep = "\t")

ZC15vsZC10_NoIR_5ss_MaxEnt <- ZC15vsZC10_NoIR_5ss_MaxEnt[, 2]

ZC15vsZC10_NoIR_5ss_MaxEnt <- ZC15vsZC10_NoIR_5ss_MaxEnt[nzchar(ZC15vsZC10_NoIR_5ss_MaxEnt)]

ZC15vsZC10_NoIR_5ss_MaxEnt <-gsub(".*: ", "", ZC15vsZC10_NoIR_5ss_MaxEnt)

ZC15vsZC10_NoIR_5ss_MaxEnt <- data.frame(score = as.numeric(ZC15vsZC10_NoIR_5ss_MaxEnt), 
                                        SS = "5SS", 
                                        Category = "No IR", 
                                        Contrast = "15vs10 dpf")


#All IR
ZC15vsZC10_AllIR_5ss_MaxEnt <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/SS strength final/results/AllIR_5SS_15vs10dpf_woN.txt", header = F, sep = "\t")

ZC15vsZC10_AllIR_5ss_MaxEnt <- ZC15vsZC10_AllIR_5ss_MaxEnt[, 2]

ZC15vsZC10_AllIR_5ss_MaxEnt <- ZC15vsZC10_AllIR_5ss_MaxEnt[nzchar(ZC15vsZC10_AllIR_5ss_MaxEnt)]

ZC15vsZC10_AllIR_5ss_MaxEnt <-gsub(".*: ", "", ZC15vsZC10_AllIR_5ss_MaxEnt)

ZC15vsZC10_AllIR_5ss_MaxEnt <- data.frame(score = as.numeric(ZC15vsZC10_AllIR_5ss_MaxEnt), 
                                         SS = "5SS", 
                                         Category = "All IR", 
                                         Contrast = "15vs10 dpf")


#Diff IR
ZC15vsZC10_DiffIR_5ss_MaxEnt <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/SS strength final/results/DiffIR_5SS_15vs10dpf_woN.txt", header = F, sep = "\t")

ZC15vsZC10_DiffIR_5ss_MaxEnt <- ZC15vsZC10_DiffIR_5ss_MaxEnt[, 2]

ZC15vsZC10_DiffIR_5ss_MaxEnt <- ZC15vsZC10_DiffIR_5ss_MaxEnt[nzchar(ZC15vsZC10_DiffIR_5ss_MaxEnt)]

ZC15vsZC10_DiffIR_5ss_MaxEnt <-gsub(".*: ", "", ZC15vsZC10_DiffIR_5ss_MaxEnt)

ZC15vsZC10_DiffIR_5ss_MaxEnt <- data.frame(score = as.numeric(ZC15vsZC10_DiffIR_5ss_MaxEnt), 
                                          SS = "5SS", 
                                          Category = "Diff IR", 
                                          Contrast = "15vs10 dpf")


#3SS

#No IR
ZC15vsZC10_NoIR_3ss_MaxEnt <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/SS strength final/results/NoIR_3SS_15vs10dpf_woN.txt", header = F, sep = "\t")

ZC15vsZC10_NoIR_3ss_MaxEnt <- ZC15vsZC10_NoIR_3ss_MaxEnt[, 2]

ZC15vsZC10_NoIR_3ss_MaxEnt <- ZC15vsZC10_NoIR_3ss_MaxEnt[nzchar(ZC15vsZC10_NoIR_3ss_MaxEnt)]

ZC15vsZC10_NoIR_3ss_MaxEnt <-gsub(".*: ", "", ZC15vsZC10_NoIR_3ss_MaxEnt)

ZC15vsZC10_NoIR_3ss_MaxEnt <- data.frame(score = as.numeric(ZC15vsZC10_NoIR_3ss_MaxEnt), 
                                        SS = "3SS", 
                                        Category = "No IR", 
                                        Contrast = "15vs10 dpf")


#All IR
ZC15vsZC10_AllIR_3ss_MaxEnt <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/SS strength final/results/AllIR_3SS_15vs10dpf_woN.txt", header = F, sep = "\t")

ZC15vsZC10_AllIR_3ss_MaxEnt <- ZC15vsZC10_AllIR_3ss_MaxEnt[, 2]

ZC15vsZC10_AllIR_3ss_MaxEnt <- ZC15vsZC10_AllIR_3ss_MaxEnt[nzchar(ZC15vsZC10_AllIR_3ss_MaxEnt)]

ZC15vsZC10_AllIR_3ss_MaxEnt <-gsub(".*: ", "", ZC15vsZC10_AllIR_3ss_MaxEnt)

ZC15vsZC10_AllIR_3ss_MaxEnt <- data.frame(score = as.numeric(ZC15vsZC10_AllIR_3ss_MaxEnt), 
                                         SS = "3SS", 
                                         Category = "All IR", 
                                         Contrast = "15vs10 dpf")


#Diff IR
ZC15vsZC10_DiffIR_3ss_MaxEnt <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/SS strength final/results/DiffIR_3SS_15vs10dpf_woN.txt", header = F, sep = "\t")

ZC15vsZC10_DiffIR_3ss_MaxEnt <- ZC15vsZC10_DiffIR_3ss_MaxEnt[, 2]

ZC15vsZC10_DiffIR_3ss_MaxEnt <- ZC15vsZC10_DiffIR_3ss_MaxEnt[nzchar(ZC15vsZC10_DiffIR_3ss_MaxEnt)]

ZC15vsZC10_DiffIR_3ss_MaxEnt <-gsub(".*: ", "", ZC15vsZC10_DiffIR_3ss_MaxEnt)

ZC15vsZC10_DiffIR_3ss_MaxEnt <- data.frame(score = as.numeric(ZC15vsZC10_DiffIR_3ss_MaxEnt), 
                                          SS = "3SS", 
                                          Category = "Diff IR", 
                                          Contrast = "15vs10 dpf")


#10HFDvs4 dpf


#5SS

#No IR
ZHF10vsZC4_NoIR_5ss_MaxEnt <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/SS strength final/results/NoIR_5SS_10HFDvs4dpf_woN.txt", header = F, sep = "\t")

ZHF10vsZC4_NoIR_5ss_MaxEnt <- ZHF10vsZC4_NoIR_5ss_MaxEnt[, 2]

ZHF10vsZC4_NoIR_5ss_MaxEnt <- ZHF10vsZC4_NoIR_5ss_MaxEnt[nzchar(ZHF10vsZC4_NoIR_5ss_MaxEnt)]

ZHF10vsZC4_NoIR_5ss_MaxEnt <-gsub(".*: ", "", ZHF10vsZC4_NoIR_5ss_MaxEnt)

ZHF10vsZC4_NoIR_5ss_MaxEnt <- data.frame(score = as.numeric(ZHF10vsZC4_NoIR_5ss_MaxEnt), 
                                        SS = "5SS", 
                                        Category = "No IR", 
                                        Contrast = "10HFDvs4 dpf")


#All IR
ZHF10vsZC4_AllIR_5ss_MaxEnt <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/SS strength final/results/AllIR_5SS_10HFDvs4dpf_woN.txt", header = F, sep = "\t")

ZHF10vsZC4_AllIR_5ss_MaxEnt <- ZHF10vsZC4_AllIR_5ss_MaxEnt[, 2]

ZHF10vsZC4_AllIR_5ss_MaxEnt <- ZHF10vsZC4_AllIR_5ss_MaxEnt[nzchar(ZHF10vsZC4_AllIR_5ss_MaxEnt)]

ZHF10vsZC4_AllIR_5ss_MaxEnt <-gsub(".*: ", "", ZHF10vsZC4_AllIR_5ss_MaxEnt)

ZHF10vsZC4_AllIR_5ss_MaxEnt <- data.frame(score = as.numeric(ZHF10vsZC4_AllIR_5ss_MaxEnt), 
                                         SS = "5SS", 
                                         Category = "All IR", 
                                         Contrast = "10HFDvs4 dpf")


#Diff IR
ZHF10vsZC4_DiffIR_5ss_MaxEnt <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/SS strength final/results/DiffIR_5SS_10HFDvs4dpf_woN.txt", header = F, sep = "\t")

ZHF10vsZC4_DiffIR_5ss_MaxEnt <- ZHF10vsZC4_DiffIR_5ss_MaxEnt[, 2]

ZHF10vsZC4_DiffIR_5ss_MaxEnt <- ZHF10vsZC4_DiffIR_5ss_MaxEnt[nzchar(ZHF10vsZC4_DiffIR_5ss_MaxEnt)]

ZHF10vsZC4_DiffIR_5ss_MaxEnt <-gsub(".*: ", "", ZHF10vsZC4_DiffIR_5ss_MaxEnt)

ZHF10vsZC4_DiffIR_5ss_MaxEnt <- data.frame(score = as.numeric(ZHF10vsZC4_DiffIR_5ss_MaxEnt), 
                                          SS = "5SS", 
                                          Category = "Diff IR", 
                                          Contrast = "10HFDvs4 dpf")


#3SS

#No IR
ZHF10vsZC4_NoIR_3ss_MaxEnt <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/SS strength final/results/NoIR_3SS_10HFDvs4dpf_woN.txt", header = F, sep = "\t")

ZHF10vsZC4_NoIR_3ss_MaxEnt <- ZHF10vsZC4_NoIR_3ss_MaxEnt[, 2]

ZHF10vsZC4_NoIR_3ss_MaxEnt <- ZHF10vsZC4_NoIR_3ss_MaxEnt[nzchar(ZHF10vsZC4_NoIR_3ss_MaxEnt)]

ZHF10vsZC4_NoIR_3ss_MaxEnt <-gsub(".*: ", "", ZHF10vsZC4_NoIR_3ss_MaxEnt)

ZHF10vsZC4_NoIR_3ss_MaxEnt <- data.frame(score = as.numeric(ZHF10vsZC4_NoIR_3ss_MaxEnt), 
                                        SS = "3SS", 
                                        Category = "No IR", 
                                        Contrast = "10HFDvs4 dpf")


#All IR
ZHF10vsZC4_AllIR_3ss_MaxEnt <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/SS strength final/results/AllIR_3SS_10HFDvs4dpf_woN.txt", header = F, sep = "\t")

ZHF10vsZC4_AllIR_3ss_MaxEnt <- ZHF10vsZC4_AllIR_3ss_MaxEnt[, 2]

ZHF10vsZC4_AllIR_3ss_MaxEnt <- ZHF10vsZC4_AllIR_3ss_MaxEnt[nzchar(ZHF10vsZC4_AllIR_3ss_MaxEnt)]

ZHF10vsZC4_AllIR_3ss_MaxEnt <-gsub(".*: ", "", ZHF10vsZC4_AllIR_3ss_MaxEnt)

ZHF10vsZC4_AllIR_3ss_MaxEnt <- data.frame(score = as.numeric(ZHF10vsZC4_AllIR_3ss_MaxEnt), 
                                         SS = "3SS", 
                                         Category = "All IR", 
                                         Contrast = "10HFDvs4 dpf")


#Diff IR
ZHF10vsZC4_DiffIR_3ss_MaxEnt <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/SS strength final/results/DiffIR_3SS_10HFDvs4dpf_woN.txt", header = F, sep = "\t")

ZHF10vsZC4_DiffIR_3ss_MaxEnt <- ZHF10vsZC4_DiffIR_3ss_MaxEnt[, 2]

ZHF10vsZC4_DiffIR_3ss_MaxEnt <- ZHF10vsZC4_DiffIR_3ss_MaxEnt[nzchar(ZHF10vsZC4_DiffIR_3ss_MaxEnt)]

ZHF10vsZC4_DiffIR_3ss_MaxEnt <-gsub(".*: ", "", ZHF10vsZC4_DiffIR_3ss_MaxEnt)

ZHF10vsZC4_DiffIR_3ss_MaxEnt <- data.frame(score = as.numeric(ZHF10vsZC4_DiffIR_3ss_MaxEnt), 
                                          SS = "3SS", 
                                          Category = "Diff IR", 
                                          Contrast = "10HFDvs4 dpf")


#10HFDvs10 dpf


#5SS

#No IR
ZHF10vsZC10_NoIR_5ss_MaxEnt <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/SS strength final/results/NoIR_5SS_10HFDvs10dpf_woN.txt", header = F, sep = "\t")

ZHF10vsZC10_NoIR_5ss_MaxEnt <- ZHF10vsZC10_NoIR_5ss_MaxEnt[, 2]

ZHF10vsZC10_NoIR_5ss_MaxEnt <- ZHF10vsZC10_NoIR_5ss_MaxEnt[nzchar(ZHF10vsZC10_NoIR_5ss_MaxEnt)]

ZHF10vsZC10_NoIR_5ss_MaxEnt <-gsub(".*: ", "", ZHF10vsZC10_NoIR_5ss_MaxEnt)

ZHF10vsZC10_NoIR_5ss_MaxEnt <- data.frame(score = as.numeric(ZHF10vsZC10_NoIR_5ss_MaxEnt), 
                                         SS = "5SS", 
                                         Category = "No IR", 
                                         Contrast = "10HFDvs10 dpf")


#All IR
ZHF10vsZC10_AllIR_5ss_MaxEnt <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/SS strength final/results/AllIR_5SS_10HFDvs10dpf_woN.txt", header = F, sep = "\t")

ZHF10vsZC10_AllIR_5ss_MaxEnt <- ZHF10vsZC10_AllIR_5ss_MaxEnt[, 2]

ZHF10vsZC10_AllIR_5ss_MaxEnt <- ZHF10vsZC10_AllIR_5ss_MaxEnt[nzchar(ZHF10vsZC10_AllIR_5ss_MaxEnt)]

ZHF10vsZC10_AllIR_5ss_MaxEnt <-gsub(".*: ", "", ZHF10vsZC10_AllIR_5ss_MaxEnt)

ZHF10vsZC10_AllIR_5ss_MaxEnt <- data.frame(score = as.numeric(ZHF10vsZC10_AllIR_5ss_MaxEnt), 
                                          SS = "5SS", 
                                          Category = "All IR", 
                                          Contrast = "10HFDvs10 dpf")


#Diff IR
ZHF10vsZC10_DiffIR_5ss_MaxEnt <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/SS strength final/results/DiffIR_5SS_10HFDvs10dpf_woN.txt", header = F, sep = "\t")

ZHF10vsZC10_DiffIR_5ss_MaxEnt <- ZHF10vsZC10_DiffIR_5ss_MaxEnt[, 2]

ZHF10vsZC10_DiffIR_5ss_MaxEnt <- ZHF10vsZC10_DiffIR_5ss_MaxEnt[nzchar(ZHF10vsZC10_DiffIR_5ss_MaxEnt)]

ZHF10vsZC10_DiffIR_5ss_MaxEnt <-gsub(".*: ", "", ZHF10vsZC10_DiffIR_5ss_MaxEnt)

ZHF10vsZC10_DiffIR_5ss_MaxEnt <- data.frame(score = as.numeric(ZHF10vsZC10_DiffIR_5ss_MaxEnt), 
                                           SS = "5SS", 
                                           Category = "Diff IR", 
                                           Contrast = "10HFDvs10 dpf")


#3SS

#No IR
ZHF10vsZC10_NoIR_3ss_MaxEnt <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/SS strength final/results/NoIR_3SS_10HFDvs10dpf_woN.txt", header = F, sep = "\t")

ZHF10vsZC10_NoIR_3ss_MaxEnt <- ZHF10vsZC10_NoIR_3ss_MaxEnt[, 2]

ZHF10vsZC10_NoIR_3ss_MaxEnt <- ZHF10vsZC10_NoIR_3ss_MaxEnt[nzchar(ZHF10vsZC10_NoIR_3ss_MaxEnt)]

ZHF10vsZC10_NoIR_3ss_MaxEnt <-gsub(".*: ", "", ZHF10vsZC10_NoIR_3ss_MaxEnt)

ZHF10vsZC10_NoIR_3ss_MaxEnt <- data.frame(score = as.numeric(ZHF10vsZC10_NoIR_3ss_MaxEnt), 
                                         SS = "3SS", 
                                         Category = "No IR", 
                                         Contrast = "10HFDvs10 dpf")


#All IR
ZHF10vsZC10_AllIR_3ss_MaxEnt <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/SS strength final/results/AllIR_3SS_10HFDvs10dpf_woN.txt", header = F, sep = "\t")

ZHF10vsZC10_AllIR_3ss_MaxEnt <- ZHF10vsZC10_AllIR_3ss_MaxEnt[, 2]

ZHF10vsZC10_AllIR_3ss_MaxEnt <- ZHF10vsZC10_AllIR_3ss_MaxEnt[nzchar(ZHF10vsZC10_AllIR_3ss_MaxEnt)]

ZHF10vsZC10_AllIR_3ss_MaxEnt <-gsub(".*: ", "", ZHF10vsZC10_AllIR_3ss_MaxEnt)

ZHF10vsZC10_AllIR_3ss_MaxEnt <- data.frame(score = as.numeric(ZHF10vsZC10_AllIR_3ss_MaxEnt), 
                                          SS = "3SS", 
                                          Category = "All IR", 
                                          Contrast = "10HFDvs10 dpf")


#Diff IR
ZHF10vsZC10_DiffIR_3ss_MaxEnt <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron features/SS strength final/results/DiffIR_3SS_10HFDvs10dpf_woN.txt", header = F, sep = "\t")

ZHF10vsZC10_DiffIR_3ss_MaxEnt <- ZHF10vsZC10_DiffIR_3ss_MaxEnt[, 2]

ZHF10vsZC10_DiffIR_3ss_MaxEnt <- ZHF10vsZC10_DiffIR_3ss_MaxEnt[nzchar(ZHF10vsZC10_DiffIR_3ss_MaxEnt)]

ZHF10vsZC10_DiffIR_3ss_MaxEnt <-gsub(".*: ", "", ZHF10vsZC10_DiffIR_3ss_MaxEnt)

ZHF10vsZC10_DiffIR_3ss_MaxEnt <- data.frame(score = as.numeric(ZHF10vsZC10_DiffIR_3ss_MaxEnt), 
                                           SS = "3SS", 
                                           Category = "Diff IR", 
                                           Contrast = "10HFDvs10 dpf")


#join all tables to generate plot
all_MaxEnt <- do.call("rbind", list(ZC10vsZC4_NoIR_5ss_MaxEnt, 
                                    ZC10vsZC4_AllIR_5ss_MaxEnt, 
                                    ZC10vsZC4_DiffIR_5ss_MaxEnt, 
                                    ZC15vsZC4_NoIR_5ss_MaxEnt, 
                                    ZC15vsZC4_AllIR_5ss_MaxEnt, 
                                    ZC15vsZC4_DiffIR_5ss_MaxEnt, 
                                    ZHF10vsZC4_NoIR_5ss_MaxEnt, 
                                    ZHF10vsZC4_AllIR_5ss_MaxEnt, 
                                    ZHF10vsZC4_DiffIR_5ss_MaxEnt, 
                                    ZHF10vsZC10_NoIR_5ss_MaxEnt, 
                                    ZHF10vsZC10_AllIR_5ss_MaxEnt, 
                                    ZHF10vsZC10_DiffIR_5ss_MaxEnt, 
                                    ZC10vsZC4_NoIR_3ss_MaxEnt, 
                                    ZC10vsZC4_AllIR_3ss_MaxEnt, 
                                    ZC10vsZC4_DiffIR_3ss_MaxEnt, 
                                    ZC15vsZC4_NoIR_3ss_MaxEnt, 
                                    ZC15vsZC4_AllIR_3ss_MaxEnt, 
                                    ZC15vsZC4_DiffIR_3ss_MaxEnt, 
                                    ZHF10vsZC4_NoIR_3ss_MaxEnt, 
                                    ZHF10vsZC4_AllIR_3ss_MaxEnt, 
                                    ZHF10vsZC4_DiffIR_3ss_MaxEnt, 
                                    ZHF10vsZC10_NoIR_3ss_MaxEnt, 
                                    ZHF10vsZC10_AllIR_3ss_MaxEnt, 
                                    ZHF10vsZC10_DiffIR_3ss_MaxEnt))


#add factors
all_MaxEnt$SS <- factor(all_MaxEnt$SS, levels = unique(all_MaxEnt$SS))
all_MaxEnt$Category <- factor(all_MaxEnt$Category, levels = unique(all_MaxEnt$Category))
all_MaxEnt$Contrast <- factor(all_MaxEnt$Contrast, levels = unique(all_MaxEnt$Contrast))


#calculate stats
all_MaxEnt_stat <- ddply(all_MaxEnt, c("Category", 
                                       "Contrast", 
                                       "SS"), 
                         summarise, 
                         mean = mean(score))


#statistical analysis


#10vs4 dpf

#5SS

#No IR vs All IR
wilcox.test(score ~ Category, 
            data = rbind(ZC10vsZC4_NoIR_5ss_MaxEnt, 
                         ZC10vsZC4_AllIR_5ss_MaxEnt), 
            exact = FALSE) #p-value < 2.2e-16


#No IR vs Diff IR
wilcox.test(score ~ Category, 
            data = rbind(ZC10vsZC4_NoIR_5ss_MaxEnt, 
                         ZC10vsZC4_DiffIR_5ss_MaxEnt), 
            exact = FALSE) #p-value = 0.005255


#All IR vs Diff IR
wilcox.test(score ~ Category, 
            data = rbind(ZC10vsZC4_AllIR_5ss_MaxEnt, 
                         ZC10vsZC4_DiffIR_5ss_MaxEnt), 
            exact = FALSE) #p-value = 0.1801


#3SS

#No IR vs All IR
wilcox.test(score ~ Category, 
            data = rbind(ZC10vsZC4_NoIR_3ss_MaxEnt, 
                         ZC10vsZC4_AllIR_3ss_MaxEnt), 
            exact = FALSE) #p-value < 2.2e-16


#No IR vs Diff IR
wilcox.test(score ~ Category, 
            data = rbind(ZC10vsZC4_NoIR_3ss_MaxEnt, 
                         ZC10vsZC4_DiffIR_3ss_MaxEnt), 
            exact = FALSE) #p-value = 8.09e-12


#All IR vs Diff IR
wilcox.test(score ~ Category, 
            data = rbind(ZC10vsZC4_AllIR_3ss_MaxEnt, 
                         ZC10vsZC4_DiffIR_3ss_MaxEnt), 
            exact = FALSE) #p-value = 0.9938


#15vs4 dpf

#5SS

#No IR vs All IR
wilcox.test(score ~ Category, 
            data = rbind(ZC15vsZC4_NoIR_5ss_MaxEnt, 
                         ZC15vsZC4_AllIR_5ss_MaxEnt), 
            exact = FALSE) #p-value < 2.2e-16


#No IR vs Diff IR
wilcox.test(score ~ Category, 
            data = rbind(ZC15vsZC4_NoIR_5ss_MaxEnt, 
                         ZC15vsZC4_DiffIR_5ss_MaxEnt), 
            exact = FALSE) #p-value = 0.03692


#All IR vs Diff IR
wilcox.test(score ~ Category, 
            data = rbind(ZC15vsZC4_AllIR_5ss_MaxEnt, 
                         ZC15vsZC4_DiffIR_5ss_MaxEnt), 
            exact = FALSE) #p-value = 0.105


#3SS

#No IR vs All IR
wilcox.test(score ~ Category, 
            data = rbind(ZC15vsZC4_NoIR_3ss_MaxEnt, 
                         ZC15vsZC4_AllIR_3ss_MaxEnt), 
            exact = FALSE) #p-value < 2.2e-16


#No IR vs Diff IR
wilcox.test(score ~ Category, 
            data = rbind(ZC15vsZC4_NoIR_3ss_MaxEnt, 
                         ZC15vsZC4_DiffIR_3ss_MaxEnt), 
            exact = FALSE) #p-value < 2.2e-16


#All IR vs Diff IR
wilcox.test(score ~ Category, 
            data = rbind(ZC15vsZC4_AllIR_3ss_MaxEnt, 
                         ZC15vsZC4_DiffIR_3ss_MaxEnt), 
            exact = FALSE) #p-value = 0.08428


#10HFDvs4 dpf

#5SS

#No IR vs All IR
wilcox.test(score ~ Category, 
            data = rbind(ZHF10vsZC4_NoIR_5ss_MaxEnt, 
                         ZHF10vsZC4_AllIR_5ss_MaxEnt), 
            exact = FALSE) #p-value < 2.2e-16


#No IR vs Diff IR
wilcox.test(score ~ Category, 
            data = rbind(ZHF10vsZC4_NoIR_5ss_MaxEnt, 
                         ZHF10vsZC4_DiffIR_5ss_MaxEnt), 
            exact = FALSE) #p-value = 0.0002975


#All IR vs Diff IR
wilcox.test(score ~ Category, 
            data = rbind(ZHF10vsZC4_AllIR_5ss_MaxEnt, 
                         ZHF10vsZC4_DiffIR_5ss_MaxEnt), 
            exact = FALSE) #p-value = 0.9468


#3SS

#No IR vs All IR
wilcox.test(score ~ Category, 
            data = rbind(ZHF10vsZC4_NoIR_3ss_MaxEnt, 
                         ZHF10vsZC4_AllIR_3ss_MaxEnt), 
            exact = FALSE) #p-value < 2.2e-16


#No IR vs Diff IR
wilcox.test(score ~ Category, 
            data = rbind(ZHF10vsZC4_NoIR_3ss_MaxEnt, 
                         ZHF10vsZC4_DiffIR_3ss_MaxEnt), 
            exact = FALSE) #p-value = 1.367e-14


#All IR vs Diff IR
wilcox.test(score ~ Category, 
            data = rbind(ZHF10vsZC4_AllIR_3ss_MaxEnt, 
                         ZHF10vsZC4_DiffIR_3ss_MaxEnt), 
            exact = FALSE) #p-value = 0.02368


#10HFDvs10 dpf

#5SS

#No IR vs All IR
wilcox.test(score ~ Category, 
            data = rbind(ZHF10vsZC10_NoIR_5ss_MaxEnt, 
                         ZHF10vsZC10_AllIR_5ss_MaxEnt), 
            exact = FALSE) #p-value < 2.2e-16


#No IR vs Diff IR
wilcox.test(score ~ Category, 
            data = rbind(ZHF10vsZC10_NoIR_5ss_MaxEnt, 
                         ZHF10vsZC10_DiffIR_5ss_MaxEnt), 
            exact = FALSE) #p-value = 0.003228


#All IR vs Diff IR
wilcox.test(score ~ Category, 
            data = rbind(ZHF10vsZC10_AllIR_5ss_MaxEnt, 
                         ZHF10vsZC10_DiffIR_5ss_MaxEnt), 
            exact = FALSE) #p-value = 0.3195


#3SS

#No IR vs All IR
wilcox.test(score ~ Category, 
            data = rbind(ZHF10vsZC10_NoIR_3ss_MaxEnt, 
                         ZHF10vsZC10_AllIR_3ss_MaxEnt), 
            exact = FALSE) #p-value < 2.2e-16


#No IR vs Diff IR
wilcox.test(score ~ Category, 
            data = rbind(ZHF10vsZC10_NoIR_3ss_MaxEnt, 
                         ZHF10vsZC10_DiffIR_3ss_MaxEnt), 
            exact = FALSE) #p-value = 0.0007375


#All IR vs Diff IR
wilcox.test(score ~ Category, 
            data = rbind(ZHF10vsZC10_AllIR_3ss_MaxEnt, 
                         ZHF10vsZC10_DiffIR_3ss_MaxEnt), 
            exact = FALSE) #p-value = 0.8205


#generate plot
all_MaxEnt_plot <- ggplot(data = all_MaxEnt, aes(x = Category, y = score, fill = Category)) + 
  geom_boxplot(outlier.shape = NA, alpha = 1, lwd = 0.3) + 
  facet_grid(SS ~ Contrast) + 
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
        strip.text = element_text(size = rel(1.5)), 
        panel.spacing = unit(5, "mm")) + 
  ylab("Splice site strength (max entropy)") + 
  scale_fill_manual(values = c("#868686", "#0073C2", "sienna2")) + 
  ylim(-3, 16)


#save plots
#ggsave("D:/PhD thesis/My data/Zebrafish/Paper/IR/Figures/Zebrafish-splice-site-strength-NoIR-AllIR-DiffIR.pdf", all_MaxEnt_plot, width = 7.9, height = 4.7, units = "in")
#ggsave("D:/PhD thesis/My data/Zebrafish/Paper/IR/Figures/Zebrafish-splice-site-strength-NoIR-AllIR-DiffIR.png", all_MaxEnt_plot, width = 7.9, height = 4.7, units = "in", dpi = 600)


#generate plot (2nd version)
all_MaxEnt_plotV2 <- ggplot(data = all_MaxEnt, aes(x = Category, y = score, fill = Category)) + 
  geom_boxplot(outlier.shape = NA, alpha = 1, lwd = 0.3) + 
  facet_grid(Contrast ~ SS) + 
  theme_bw() + 
  theme(panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(), 
        panel.background = element_blank(), 
        axis.line = element_blank(), 
        axis.title = element_text(size = rel(1.2), face = "bold"), 
        axis.text = element_text(size = rel(1)), 
        axis.text.x = element_text(angle = 45, 
                                   vjust = 1, 
                                   hjust = 1), 
        axis.title.x = element_blank(), 
        strip.background = element_blank(), 
        strip.placement = "outside", 
        strip.text.x = element_text(size = rel(1.5)), 
        strip.text.y = element_text(size = rel(1.5)), 
        panel.spacing.x = unit(5, "mm"), 
        panel.spacing.y = unit(5, "mm"), 
        legend.position = "none") + 
  ylab("Splice site strength (max entropy)") + 
  scale_fill_manual(values = c("#868686", "#0073C2", "sienna2")) + 
  ylim(-3, 20)


#save plots
ggsave("D:/PhD thesis/My data/Zebrafish/Paper/IR/Figures/Zebrafish-splice-site-strength-NoIR-AllIR-DiffIR-V2.pdf", all_MaxEnt_plotV2, width = 3, height = 9, units = "in")
ggsave("D:/PhD thesis/My data/Zebrafish/Paper/IR/Figures/Zebrafish-splice-site-strength-NoIR-AllIR-DiffIR-V2.png", all_MaxEnt_plotV2, width = 3, height = 9, units = "in", dpi = 600)

