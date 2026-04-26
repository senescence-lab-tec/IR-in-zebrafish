#generate bed files for AME analysis
#100 bp around the splice sites (5SS and 3SS) of retained introns


#various considerations and rules are taken into account for this analysis

#5SS: 50 bp exon + 50 bp intron
#3SS: 50 bp intron + 50 bp exon

#introns < 100 bp: intron length is divided by 2 and rounded down to the nearest whole number
#exons < 50 bp: available length is used


library(tidyverse)


#(1) generate txdb object using a gtf gene annotation

txdb <- GenomicFeatures::makeTxDbFromGFF("D:/PhD thesis/My data/Zebrafish/GTF ENSEMBL 102/Danio_rerio.GRCz11.102.gtf")


#(2) extract data of exons


#exons per transcript

exons <- GenomicFeatures::exonsBy(txdb, 
                                  by = "tx", 
                                  use.names = T) %>% 
  as.data.frame() #484123 exons in 59876 transcripts


#discard one-exon transcripts

exons <- exons %>% 
  group_by(group_name) %>% 
  filter(n() > 1) #479023 exons in 54776 transcripts


#(3) extract data of introns


#introns per transcript

introns <- GenomicFeatures::intronsByTranscript(txdb, 
                                                use.names = T) %>% 
  as.data.frame() #424247 introns in 54776 transcripts


#add intron numbers to each transcript

introns_plus <- subset(introns, strand == "+")

introns_plus <- introns_plus %>% 
  group_by(group_name) %>% 
  mutate(intron_number = 1:n())

introns_minus <- subset(introns, strand == "-")

introns_minus <- introns_minus %>% 
  group_by(group_name) %>% 
  arrange(desc(start)) %>% 
  mutate(intron_number = 1:n())

introns <- rbind(introns_plus, introns_minus)


#(4) load my data


#Diff IR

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


#all Diff IR events

all_diffIR <- data.frame(intron_id = unique(c(diffIR_ZC10vsZC4$IntronID, 
                                              diffIR_ZC15vsZC4$IntronID, 
                                              diffIR_ZHF10vsZC4$IntronID, 
                                              diffIR_ZHF10vsZC10$IntronID)))


#create table containing intron ID, chr, start, end and strand

all_diffIR <- all_diffIR %>% 
  separate(intron_id, into = c("gene_name", "gene_id", "tag", "coord"), sep = "/", remove = F) %>% 
  separate(coord, into = c("chr", "pos", "strand"), sep = ":", remove = F) %>% 
  separate(pos, into = c("start", "end"), sep = "-", convert = T) %>% 
  select(intron_id, chr, start, end, strand) %>% 
  mutate(start = start + 1)


#(5) work only with Diff IR events

introns <- introns %>% 
  inner_join(all_diffIR, by = c("seqnames" = "chr", 
                                "start", 
                                "end", 
                                "strand"))


#one retained intron can be associated to multiple transcripts
#keep only the transcript with the highest expression level across all groups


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


#create summary table for transcript TPM values

all_tpm <- ZC4_tpm %>% 
  select(target_id, mean_tpm) %>% 
  rename(ZC4 = mean_tpm) %>% 
  left_join(ZC10_tpm %>% 
              select(target_id, mean_tpm) %>% 
              rename(ZC10 = mean_tpm), by = "target_id") %>% 
  left_join(ZHF10_tpm %>% 
              select(target_id, mean_tpm) %>% 
              rename(ZHF10 = mean_tpm), by = "target_id") %>% 
  left_join(ZC15_tpm %>% 
              select(target_id, mean_tpm) %>% 
              rename(ZC15 = mean_tpm), by = "target_id") %>% 
  mutate(mean_tpm = rowMeans(across(c(ZC4, ZC10, ZHF10, ZC15))))


#filter based on transcript TPM and remove duplicates

introns <- introns %>% 
  left_join(all_tpm %>% 
              select(target_id, mean_tpm), by = c("group_name" = "target_id")) %>% 
  group_by(intron_id) %>% 
  slice_max(mean_tpm) %>% 
  ungroup() %>% 
  distinct(intron_id, .keep_all = T)


#(6) create long table containing exon-intron-exon combinations


#create function

make_features <- function(intron_numbers) {
  intron_nums <- sort(intron_numbers)
  
  out <- character(0)
  
  for (j in seq_along(intron_nums)) {
    i_num <- intron_nums[j]
    
    #add local exon-intron-exon structure
    if (j == 1) {
      out <- c(out, paste0("e", i_num))
    }
    
    out <- c(out, paste0("i", i_num), paste0("e", i_num + 1))
    
    #duplicate exon only if the next intron is consecutive
    if (j < length(intron_nums) && intron_nums[j + 1] == i_num + 1) {
      out <- c(out, paste0("e", i_num + 1))
    }
    
    #if the next intron is not consecutive, start its own local block later
    if (j < length(intron_nums) && intron_nums[j + 1] != i_num + 1) {
      out <- c(out, paste0("e", intron_nums[j + 1]))
    }
  }
  
  return(out)
}


#create table

result <- introns %>%
  group_by(group_name) %>%
  group_modify(~ data.frame(feature = make_features(.x$intron_number))) %>%
  ungroup()

result <- as.data.frame(result)


#add exon and intron coordinates

introns$feature <- paste0("i", introns$intron_number)

exons$feature <- paste0("e", exons$exon_rank)


result <- result %>% 
  left_join(introns, by = c("group_name", "feature")) %>% 
  left_join(exons, by = c("group_name", "feature")) %>% 
  mutate(chr = coalesce(seqnames.x, seqnames.y), 
         start = coalesce(start.x, start.y), 
         end = coalesce(end.x, end.y), 
         strand = coalesce(strand.x, strand.y), 
         length = coalesce(width.x, width.y)) %>% 
  select(group_name, feature, chr, start, end, strand, length)


#(7) build coordinates for 5SS and 3SS sequences that will be used in the AME analysis


#build splice-site windows for each intron using the adjacent exon rows

splice_windows <- result %>%
  group_by(group_name) %>%
  mutate(
    row_id = row_number(),
    
    #previous row information (upstream in transcript order)
    prev_feature = lag(feature),
    prev_chr     = lag(chr),
    prev_start   = lag(start),
    prev_end     = lag(end),
    prev_strand  = lag(strand),
    prev_length  = lag(length),
    
    #next row information (downstream in transcript order)
    next_feature = lead(feature),
    next_chr     = lead(chr),
    next_start   = lead(start),
    next_end     = lead(end),
    next_strand  = lead(strand),
    next_length  = lead(length)
  ) %>%
  
  #keep only intron rows that are flanked by exons
  filter(
    grepl("^i", feature),
    grepl("^e", prev_feature),
    grepl("^e", next_feature)
  ) %>%
  
  #define the number of intron bases to use on each side
  mutate(
    intron_chunk = ifelse(length < 100, floor(length / 2), 50),
    
    #exon bases used: up to 50, depending on exon length
    exon5_chunk = pmin(prev_length, 50),
    exon3_chunk = pmin(next_length, 50)
  ) %>%
  
  #compute genomic coordinates for the 5SS and 3SS windows
  mutate(
    #5SS window
    five_start = case_when(
      strand == "+" ~ prev_end - exon5_chunk + 1,
      strand == "-" ~ end - intron_chunk + 1
    ),
    five_end = case_when(
      strand == "+" ~ start + intron_chunk - 1,
      strand == "-" ~ prev_start + exon5_chunk - 1
    ),
    
    #3SS window
    three_start = case_when(
      strand == "+" ~ end - intron_chunk + 1,
      strand == "-" ~ next_end - exon3_chunk + 1
    ),
    three_end = case_when(
      strand == "+" ~ next_start + exon3_chunk - 1,
      strand == "-" ~ start + intron_chunk - 1
    )
  ) %>%
  
  ungroup()


#build final table: one row for 5SS and one row for 3SS per intron

final_splice_table <- bind_rows(
  splice_windows %>%
    transmute(
      group_name,
      feature,
      chr,
      start = five_start,
      end = five_end,
      strand,
      splice_site = "5SS",
      intron_bases_used = intron_chunk,
      exon_bases_used = exon5_chunk
    ),
  
  splice_windows %>%
    transmute(
      group_name,
      feature,
      chr,
      start = three_start,
      end = three_end,
      strand,
      splice_site = "3SS",
      intron_bases_used = intron_chunk,
      exon_bases_used = exon3_chunk
    )
) %>%
  arrange(group_name, feature, splice_site)


final_splice_table <- as.data.frame(final_splice_table)


#add intron IDs

final_splice_table <- final_splice_table %>% 
  left_join(introns %>% 
              select(group_name, feature, intron_id), by = c("group_name", "feature"))


#(8) generate bed files


#10vs4 dpf


#5SS

introns_10vs4dpf_5SS <- final_splice_table %>% 
  inner_join(diffIR_ZC10vsZC4 %>% 
               select(IntronID), by = c("intron_id" = "IntronID")) %>% 
  subset(splice_site == "5SS") %>% 
  mutate(null = 0) %>% 
  select(chr, start, end, intron_id, null, strand) %>% 
  mutate(start = start - 1)


#3SS

introns_10vs4dpf_3SS <- final_splice_table %>% 
  inner_join(diffIR_ZC10vsZC4 %>% 
               select(IntronID), by = c("intron_id" = "IntronID")) %>% 
  subset(splice_site == "3SS") %>% 
  mutate(null = 0) %>% 
  select(chr, start, end, intron_id, null, strand) %>% 
  mutate(start = start - 1)


#15vs4 dpf


#5SS

introns_15vs4dpf_5SS <- final_splice_table %>% 
  inner_join(diffIR_ZC15vsZC4 %>% 
               select(IntronID), by = c("intron_id" = "IntronID")) %>% 
  subset(splice_site == "5SS") %>% 
  mutate(null = 0) %>% 
  select(chr, start, end, intron_id, null, strand) %>% 
  mutate(start = start - 1)


#3SS

introns_15vs4dpf_3SS <- final_splice_table %>% 
  inner_join(diffIR_ZC15vsZC4 %>% 
               select(IntronID), by = c("intron_id" = "IntronID")) %>% 
  subset(splice_site == "3SS") %>% 
  mutate(null = 0) %>% 
  select(chr, start, end, intron_id, null, strand) %>% 
  mutate(start = start - 1)


#10HFDvs4 dpf


#5SS

introns_10HFDvs4dpf_5SS <- final_splice_table %>% 
  inner_join(diffIR_ZHF10vsZC4 %>% 
               select(IntronID), by = c("intron_id" = "IntronID")) %>% 
  subset(splice_site == "5SS") %>% 
  mutate(null = 0) %>% 
  select(chr, start, end, intron_id, null, strand) %>% 
  mutate(start = start - 1)


#3SS

introns_10HFDvs4dpf_3SS <- final_splice_table %>% 
  inner_join(diffIR_ZHF10vsZC4 %>% 
               select(IntronID), by = c("intron_id" = "IntronID")) %>% 
  subset(splice_site == "3SS") %>% 
  mutate(null = 0) %>% 
  select(chr, start, end, intron_id, null, strand) %>% 
  mutate(start = start - 1)


#10HFDvs10 dpf


#5SS

introns_10HFDvs10dpf_5SS <- final_splice_table %>% 
  inner_join(diffIR_ZHF10vsZC10 %>% 
               select(IntronID), by = c("intron_id" = "IntronID")) %>% 
  subset(splice_site == "5SS") %>% 
  mutate(null = 0) %>% 
  select(chr, start, end, intron_id, null, strand) %>% 
  mutate(start = start - 1)


#3SS

introns_10HFDvs10dpf_3SS <- final_splice_table %>% 
  inner_join(diffIR_ZHF10vsZC10 %>% 
               select(IntronID), by = c("intron_id" = "IntronID")) %>% 
  subset(splice_site == "3SS") %>% 
  mutate(null = 0) %>% 
  select(chr, start, end, intron_id, null, strand) %>% 
  mutate(start = start - 1)


#save bed files

write.table(introns_10vs4dpf_5SS, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/motif_enrichment/ame_myData_zebrafish_RNA_alphabet/100bp around SS/input_bed/ZC10vsZC4_DiffIR_5SS.bed", quote = F, sep = "\t", row.names = F, col.names = F)
write.table(introns_10vs4dpf_3SS, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/motif_enrichment/ame_myData_zebrafish_RNA_alphabet/100bp around SS/input_bed/ZC10vsZC4_DiffIR_3SS.bed", quote = F, sep = "\t", row.names = F, col.names = F)

write.table(introns_15vs4dpf_5SS, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/motif_enrichment/ame_myData_zebrafish_RNA_alphabet/100bp around SS/input_bed/ZC15vsZC4_DiffIR_5SS.bed", quote = F, sep = "\t", row.names = F, col.names = F)
write.table(introns_15vs4dpf_3SS, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/motif_enrichment/ame_myData_zebrafish_RNA_alphabet/100bp around SS/input_bed/ZC15vsZC4_DiffIR_3SS.bed", quote = F, sep = "\t", row.names = F, col.names = F)

write.table(introns_10HFDvs4dpf_5SS, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/motif_enrichment/ame_myData_zebrafish_RNA_alphabet/100bp around SS/input_bed/ZHF10vsZC4_DiffIR_5SS.bed", quote = F, sep = "\t", row.names = F, col.names = F)
write.table(introns_10HFDvs4dpf_3SS, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/motif_enrichment/ame_myData_zebrafish_RNA_alphabet/100bp around SS/input_bed/ZHF10vsZC4_DiffIR_3SS.bed", quote = F, sep = "\t", row.names = F, col.names = F)

write.table(introns_10HFDvs10dpf_5SS, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/motif_enrichment/ame_myData_zebrafish_RNA_alphabet/100bp around SS/input_bed/ZHF10vsZC10_DiffIR_5SS.bed", quote = F, sep = "\t", row.names = F, col.names = F)
write.table(introns_10HFDvs10dpf_3SS, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/motif_enrichment/ame_myData_zebrafish_RNA_alphabet/100bp around SS/input_bed/ZHF10vsZC10_DiffIR_3SS.bed", quote = F, sep = "\t", row.names = F, col.names = F)

