#generate bed files for AME analysis
#full intron length


library(tidyverse)


#(1) load tables containing introns by category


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


#generate bed files


#10vs4 dpf


#Diff IR

introns_ZC10vsZC4_DiffIR <- introns_ZC10vsZC4 %>% 
  subset(Category == "Diff IR") %>% 
  mutate(Null = 0) %>% 
  select(Chr, Start, End, IntronID, Null, Strand)


#save bed files

write.table(introns_ZC10vsZC4_DiffIR, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/motif_enrichment/ame_myData_zebrafish_RNA_alphabet/full intron length/input_bed/ZC10vsZC4_DiffIR_fullIntronLength.bed", 
            quote = F, 
            sep = "\t", 
            row.names = F, 
            col.names = F)


#15vs4 dpf


#Diff IR

introns_ZC15vsZC4_DiffIR <- introns_ZC15vsZC4 %>% 
  subset(Category == "Diff IR") %>% 
  mutate(Null = 0) %>% 
  select(Chr, Start, End, IntronID, Null, Strand)


#save bed files

write.table(introns_ZC15vsZC4_DiffIR, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/motif_enrichment/ame_myData_zebrafish_RNA_alphabet/full intron length/input_bed/ZC15vsZC4_DiffIR_fullIntronLength.bed", 
            quote = F, 
            sep = "\t", 
            row.names = F, 
            col.names = F)


#10HFDvs4 dpf


#Diff IR

introns_ZHF10vsZC4_DiffIR <- introns_ZHF10vsZC4 %>% 
  subset(Category == "Diff IR") %>% 
  mutate(Null = 0) %>% 
  select(Chr, Start, End, IntronID, Null, Strand)


#save bed files

write.table(introns_ZHF10vsZC4_DiffIR, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/motif_enrichment/ame_myData_zebrafish_RNA_alphabet/full intron length/input_bed/ZHF10vsZC4_DiffIR_fullIntronLength.bed", 
            quote = F, 
            sep = "\t", 
            row.names = F, 
            col.names = F)


#10HFDvs10 dpf


#Diff IR

introns_ZHF10vsZC10_DiffIR <- introns_ZHF10vsZC10 %>% 
  subset(Category == "Diff IR") %>% 
  mutate(Null = 0) %>% 
  select(Chr, Start, End, IntronID, Null, Strand)


#save bed files

write.table(introns_ZHF10vsZC10_DiffIR, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/motif_enrichment/ame_myData_zebrafish_RNA_alphabet/full intron length/input_bed/ZHF10vsZC10_DiffIR_fullIntronLength.bed", 
            quote = F, 
            sep = "\t", 
            row.names = F, 
            col.names = F)

