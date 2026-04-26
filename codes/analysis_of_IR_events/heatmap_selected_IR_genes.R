#generate heatmap for selected IR genes

library(tidyverse)
library(pheatmap)
library(viridis)


#load the diff IR results
diffIR_ZC10vsZC4 <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Differential IR/Results/Zebrafish sig diff IR 10 dpf vs 4 dpf.txt", header = TRUE, sep = "\t")
diffIR_ZC15vsZC4 <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Differential IR/Results/Zebrafish sig diff IR 15 dpf vs 4 dpf.txt", header = TRUE, sep = "\t")
diffIR_ZC15vsZC10 <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Differential IR/Results/Zebrafish sig diff IR 15 dpf vs 10 dpf.txt", header = TRUE, sep = "\t")
diffIR_ZHF10vsZC4 <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Differential IR/Results/Zebrafish sig diff IR 10 dpf HFD vs 4 dpf.txt", header = TRUE, sep = "\t")
diffIR_ZHF10vsZC10 <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Differential IR/Results/Zebrafish sig diff IR 10 dpf HFD vs CTRL.txt", header = TRUE, sep = "\t")

#label diff IR tables
diffIR_ZC10vsZC4$contrast <- "10 dpf vs 4 dpf"
diffIR_ZC15vsZC4$contrast <- "15 dpf vs 4 dpf"
diffIR_ZC15vsZC10$contrast <- "15 dpf vs 10 dpf"
diffIR_ZHF10vsZC4$contrast <- "10 HFD vs 4 dpf"
diffIR_ZHF10vsZC10$contrast <- "10 HFD vs 10 dpf"

#join all diff IR tables
diffIR_all <- do.call("rbind", list(diffIR_ZC10vsZC4[, c(1:4, 7:10)], 
                                    diffIR_ZC15vsZC4[, c(1:4, 7:10)], 
                                    diffIR_ZC15vsZC10[, c(1:4, 7:10)], 
                                    diffIR_ZHF10vsZC4[, c(1:4, 7:10)], 
                                    diffIR_ZHF10vsZC10[, c(1:4, 7:10)]))


#load the diff IR GO results

#10 dpf vs 4 dpf
DAVID_ZC10vsZC4 <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/GO/10 dpf vs 4 dpf/GO BP diff IR 10 dpf vs 4 dpf.txt", header = TRUE, sep = "\t")
REVIGO_ZC10vsZC4 <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/GO/10 dpf vs 4 dpf/GO BP diff IR 10 dpf vs 4 dpf Revigo.tsv", header = TRUE, sep = "\t")

#15 dpf vs 4 dpf
DAVID_ZC15vsZC4 <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/GO/15 dpf vs 4 dpf/GO BP diff IR 15 dpf vs 4 dpf.txt", header = TRUE, sep = "\t")
REVIGO_ZC15vsZC4 <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/GO/15 dpf vs 4 dpf/GO BP diff IR 15 dpf vs 4 dpf Revigo.tsv", header = TRUE, sep = "\t")

#15 dpf vs 10 dpf
DAVID_ZC15vsZC10 <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/GO/15 dpf vs 10 dpf/GO BP diff IR 15 dpf vs 10 dpf.txt", header = TRUE, sep = "\t")
REVIGO_ZC15vsZC10 <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/GO/15 dpf vs 10 dpf/GO BP diff IR 15 dpf vs 10 dpf Revigo.tsv", header = TRUE, sep = "\t")


#integrate DAVID and REVIGO analyses

#keep only representative terms
REVIGO_ZC10vsZC4 <- subset(REVIGO_ZC10vsZC4, Representative == "null")

REVIGO_ZC15vsZC4 <- subset(REVIGO_ZC15vsZC4, Representative == "null")

REVIGO_ZC15vsZC10 <- subset(REVIGO_ZC15vsZC10, Representative == "null")


#join the GO term ID and name
REVIGO_ZC10vsZC4$Term <- paste(REVIGO_ZC10vsZC4$TermID, REVIGO_ZC10vsZC4$Name, sep = "~")

REVIGO_ZC15vsZC4$Term <- paste(REVIGO_ZC15vsZC4$TermID, REVIGO_ZC15vsZC4$Name, sep = "~")

REVIGO_ZC15vsZC10$Term <- paste(REVIGO_ZC15vsZC10$TermID, REVIGO_ZC15vsZC10$Name, sep = "~")


#subset the GO BP DAVID analysis
REVIGO_ZC10vsZC4 <- DAVID_ZC10vsZC4[DAVID_ZC10vsZC4$Term %in% REVIGO_ZC10vsZC4$Term, ]

REVIGO_ZC15vsZC4 <- DAVID_ZC15vsZC4[DAVID_ZC15vsZC4$Term %in% REVIGO_ZC15vsZC4$Term, ]

REVIGO_ZC15vsZC10 <- DAVID_ZC15vsZC10[DAVID_ZC15vsZC10$Term %in% REVIGO_ZC15vsZC10$Term, ]


#subset the significant terms (p-value < 0.05 & fold enrichment > 2) and unlist comma-separated gene ids

#10 dpf vs 4 dpf
REVIGO_ZC10vsZC4$Genes <- gsub(" ", "", REVIGO_ZC10vsZC4$Genes)

REVIGO_ZC10vsZC4_sig <- REVIGO_ZC10vsZC4 %>% 
  subset(PValue < 0.05 & Fold.Enrichment > 2) %>% 
  mutate(Genes = strsplit(as.character(Genes), ",")) %>% 
  unnest(Genes)

#15 dpf vs 4 dpf
REVIGO_ZC15vsZC4$Genes <- gsub(" ", "", REVIGO_ZC15vsZC4$Genes)

REVIGO_ZC15vsZC4_sig <- REVIGO_ZC15vsZC4 %>% 
  subset(PValue < 0.05 & Fold.Enrichment > 2) %>% 
  mutate(Genes = strsplit(as.character(Genes), ",")) %>% 
  unnest(Genes)

#15 dpf vs 10 dpf
REVIGO_ZC15vsZC10$Genes <- gsub(" ", "", REVIGO_ZC15vsZC10$Genes)

REVIGO_ZC15vsZC10_sig <- REVIGO_ZC15vsZC10 %>% 
  subset(PValue < 0.05 & Fold.Enrichment > 2) %>% 
  mutate(Genes = strsplit(as.character(Genes), ",")) %>% 
  unnest(Genes)


#join all GO tables
REVIGO_all <- do.call("rbind", list(REVIGO_ZC10vsZC4_sig, 
                                    REVIGO_ZC15vsZC4_sig, 
                                    REVIGO_ZC15vsZC10_sig))


#lists of selected IR genes

#development
development_ZC10vsZC4 <- c("gli1", "dlc", "mib1", "numb", "fgf12a", "hes2.2", "pax6a", "pax8", "hbp1")
development_ZC15vsZC4 <- c("dlc", "pax8", "irx3a", "irx4a", "nkx3-2", "hmga1b", "fgfr1a")
development_ZC15vsZC10 <- c("gli1")

development <- unique(c(development_ZC10vsZC4, development_ZC15vsZC4, development_ZC15vsZC10))


#immune and stress response
stress_ZC10vsZC4 <- c("mdm4", "ifngr2", "traf2a", "crp3", "il12rb2l", "hsph1", "c4b", "c8b", "hdc", "usp8")
stress_ZC15vsZC4 <- c("traf2a", "crp3", "c4b", "c6", "c7a", "c8b", "ccl44", "hsph1", "opn6b", "baxa", "tyk2", "mdm1", "irak3")
stress_ZC15vsZC10 <- c("c7a", "baxa", "ifngr2")

stress <- unique(c(stress_ZC10vsZC4, stress_ZC15vsZC4, stress_ZC15vsZC10))


#DNA damage and repair
dd_ZC10vsZC4 <- c("neil1", "ercc8", "fan1", "recql", "men1", "rev1", "prkdc", "parp2", "xpa")
dd_ZC15vsZC4 <- c("neil1", "ctc1", "recql5", "prkdc", "pold2", "xpa", "ercc5", "ercc8", "fance")
dd_ZC15vsZC10 <- c("parp8", "fancg", "fan1", "orc4")

dd <- unique(c(dd_ZC10vsZC4, dd_ZC15vsZC4, dd_ZC15vsZC10))

#metabolism
metabolism_ZC10vsZC4 <- c("hdlbpb", "ldlrap1a", "lipea", "lipeb")
metabolism_ZC15vsZC4 <- c("lrp8", "hdlbpb", "ldlrap1a")

metabolism <- unique(c(metabolism_ZC10vsZC4, metabolism_ZC15vsZC4))


#RNA splicing (the GO lists will be used to obtain a list of RNA splicing genes)
splicing <- subset(REVIGO_all, Term == "GO:0008380~RNA splicing")

names(splicing)[6] <- "Geneid"

splicing <- splicing %>% 
  left_join(diffIR_all, by = "Geneid")

splicing <- unique(splicing$GeneName)


#synapsis (the GO lists will be used to obtain a list of synapsis genes)
synapsis <- subset(REVIGO_all, Term == "GO:0007268~chemical synaptic transmission" | Term == "GO:0099536~synaptic signaling")

names(synapsis)[6] <- "Geneid"

synapsis <- synapsis %>% 
  left_join(diffIR_all, by = "Geneid", relationship = "many-to-many")

synapsis <- unique(synapsis$GeneName)

#manually filtering synapsis genes for final plot
synapsis <- c("gria1a", "gria1b", "gria2a", "gria2b", "gria3b", "gria4b", "grid1b", "grin1a", "grin1b", "grm1a", "gabra6a", "GABRR1", "stx2b", "stx3a","drd3", "nrxn1a", "nrxn1b")


#final list of IR genes for heatmap
ir_genes <- data.frame(GeneName = c(development, stress, dd, metabolism, splicing, synapsis))

ir_genes <- ir_genes %>% 
  left_join(diffIR_all, by = "GeneName") %>% 
  select(Geneid, GeneName, IntronID) %>% 
  distinct()


#two tables will be created: IR ratio and gene FPKM

#IR ratio table

#first step: load the IRFinder data

#4 dpf
ZC41 <- read.delim("D:/PhD thesis/My data/Zebrafish/irfinder/ZC41_S29/IRFinder-IR-dir.txt", header = TRUE, sep = "\t")
ZC42 <- read.delim("D:/PhD thesis/My data/Zebrafish/irfinder/ZC42_S35/IRFinder-IR-dir.txt", header = TRUE, sep = "\t")
ZC43 <- read.delim("D:/PhD thesis/My data/Zebrafish/irfinder/ZC43_S41/IRFinder-IR-dir.txt", header = TRUE, sep = "\t")

#10 dpf
ZC101 <- read.delim("D:/PhD thesis/My data/Zebrafish/irfinder/ZC101_S47/IRFinder-IR-dir.txt", header = TRUE, sep = "\t")
ZC102 <- read.delim("D:/PhD thesis/My data/Zebrafish/irfinder/ZC102_S6/IRFinder-IR-dir.txt", header = TRUE, sep = "\t")
ZC103 <- read.delim("D:/PhD thesis/My data/Zebrafish/irfinder/ZC103_S12/IRFinder-IR-dir.txt", header = TRUE, sep = "\t")

#10HFD
ZHF101 <- read.delim("D:/PhD thesis/My data/Zebrafish/irfinder/ZHF101_S36/IRFinder-IR-dir.txt", header = TRUE, sep = "\t")
ZHF102 <- read.delim("D:/PhD thesis/My data/Zebrafish/irfinder/ZHF102_S42/IRFinder-IR-dir.txt", header = TRUE, sep = "\t")
ZHF103 <- read.delim("D:/PhD thesis/My data/Zebrafish/irfinder/ZHF103_S48/IRFinder-IR-dir.txt", header = TRUE, sep = "\t")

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

#10HFD
ZHF10_all <- purrr::reduce(list(ZHF101, ZHF102, ZHF103), inner_join, by = c("Chr", "Start", "End", "Name", "Null", "Strand"))
ZHF10_all$IRratio.mean <- rowMeans(ZHF10_all[, c(20, 35, 50)])

#generate Intron ID column
ZHF10_all$IntronID <- paste(ZHF10_all$Name, ZHF10_all$Chr, sep = "/")
ZHF10_all$IntronID <- paste(ZHF10_all$IntronID, ZHF10_all$Start, sep = ":")
ZHF10_all$IntronID <- paste(ZHF10_all$IntronID, ZHF10_all$End, sep = "-")
ZHF10_all$IntronID <- paste(ZHF10_all$IntronID, ZHF10_all$Strand, sep = ":")

ZHF10_all <- ZHF10_all[, c(53, 52)]

#15 dpf
ZC15_all <- purrr::reduce(list(ZC151, ZC152, ZC153), inner_join, by = c("Chr", "Start", "End", "Name", "Null", "Strand"))
ZC15_all$IRratio.mean <- rowMeans(ZC15_all[, c(20, 35, 50)])

#generate Intron ID column
ZC15_all$IntronID <- paste(ZC15_all$Name, ZC15_all$Chr, sep = "/")
ZC15_all$IntronID <- paste(ZC15_all$IntronID, ZC15_all$Start, sep = ":")
ZC15_all$IntronID <- paste(ZC15_all$IntronID, ZC15_all$End, sep = "-")
ZC15_all$IntronID <- paste(ZC15_all$IntronID, ZC15_all$Strand, sep = ":")

ZC15_all <- ZC15_all[, c(53, 52)]


#add IR ratio values to the final IR table
genes_irRatio <- ir_genes

genes_irRatio$ZC4 <- ZC4_all$IRratio.mean[match(genes_irRatio$IntronID, ZC4_all$IntronID)]
genes_irRatio$ZC10 <- ZC10_all$IRratio.mean[match(genes_irRatio$IntronID, ZC10_all$IntronID)]
genes_irRatio$ZHF10 <- ZHF10_all$IRratio.mean[match(genes_irRatio$IntronID, ZHF10_all$IntronID)]
genes_irRatio$ZC15 <- ZC15_all$IRratio.mean[match(genes_irRatio$IntronID, ZC15_all$IntronID)]


#custom intron ID for final figure

#a custom intron ID will be generated for the final figure with the following nomenclature:
#gene name-intron number-most probable transcript to which the retained intron is associated

#first, retrieve all the transcripts reported in ENSEMBL for zebrafish (v102)

#set ENSEMBL version
biomaRt::listEnsembl(version = 102)

ensembl <- biomaRt::useEnsembl(biomart = "genes")

biomaRt::searchDatasets(mart = ensembl, pattern = "drerio") #drerio_gene_ensembl

ensembl102 <- biomaRt::useEnsembl(biomart = "genes", 
                                  dataset = "drerio_gene_ensembl",
                                  version = 102, 
                                  host = "www.ensembl.org")

#filter type
filterType <- "ensembl_gene_id"

#filter values
filterValues <- ir_genes$Geneid

#set the list of attributes
attributeNames <- c("ensembl_gene_id", "ensembl_transcript_id", "transcript_biotype", "transcript_appris")

#run the query
txs_appris <- biomaRt::getBM(attributes = attributeNames, 
                             filters = filterType, 
                             values = filterValues, 
                             mart = ensembl102)

#second, extract all the introns from the zebrafish ENSEMBL gene annotation 102

#generate TxDb object
gtf <- GenomicFeatures::makeTxDbFromGFF("D:/PhD thesis/My data/Zebrafish/GTF ENSEMBL 102/Danio_rerio.GRCz11.102.gtf")

#transcripts per gene
txs <- GenomicFeatures::transcriptsBy(gtf, by = "gene") %>% 
  as.data.frame()

#introns per transcript
introns <- GenomicFeatures::intronsByTranscript(gtf, use.names = T) %>% 
  as.data.frame()

#associate the transcripts with their respective genes
introns$Geneid <- txs$group_name[match(introns$group_name, txs$tx_name)]

#add intron number to each transcript (taking strand into consideration)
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

#generate final intron ID
introns <- introns[introns$group_name %in% txs_appris$ensembl_transcript_id, ]

introns$transcript_appris <- txs_appris$transcript_appris[match(introns$group_name, txs_appris$ensembl_transcript_id)]

introns$GeneName <- genes_irRatio$GeneName[match(introns$Geneid, genes_irRatio$Geneid)]

introns$IntronID <- paste0(introns$GeneName, "/", introns$Geneid, "/", "clean", "/", introns$seqnames, ":", introns$start-1, "-", introns$end, ":", introns$strand)

introns <- introns[introns$IntronID %in% genes_irRatio$IntronID, ]

introns <- introns[!duplicated(introns$IntronID), ]

introns$final_ID <- paste0(introns$GeneName, "-", "i", introns$intron_number, "/", introns$group_name)

genes_irRatio$final_ID <- introns$final_ID[match(genes_irRatio$IntronID, introns$IntronID)]

#generate heatmap
pheatmap(genes_irRatio[, c(4:7)], 
         cluster_rows = F, 
         cluster_cols = F, 
         treeheight_row = F, 
         show_rownames = T, 
         scale = "none", 
         border_color = NA, 
         color = viridis(n = 50, alpha = 1, begin = 1, end = 0, option = "magma"), 
         labels_row = genes_irRatio$final_ID, 
         labels_col = c("4 dpf", "10 dpf", "10HFD", "15 dpf"))


#generate the gene FPKM table

#load FPKM data per sample
fpkm_values <- read.delim("D:/PhD thesis/My data/Zebrafish/Analyses/DESeq2/FPKM/Zebrafish-FPKM-values-all-genes.txt", header = TRUE, sep = "\t")

#calculate FPKM values per group

#ZC4
fpkm_values$ZC4 <- rowMeans(fpkm_values[, c(2:4)])

#ZC10
fpkm_values$ZC10 <- rowMeans(fpkm_values[, c(5:7)])

#ZHF10
fpkm_values$ZHF10 <- rowMeans(fpkm_values[, c(11:13)])

#ZC15
fpkm_values$ZC15 <- rowMeans(fpkm_values[, c(8:10)])


#add FPKM values to the gene FPKM table
genes_fpkm <- data.frame(Geneid = ir_genes$Geneid)

genes_fpkm$ZC4 <- fpkm_values$ZC4[match(genes_fpkm$Geneid, fpkm_values$Geneid)]
genes_fpkm$ZC10 <- fpkm_values$ZC10[match(genes_fpkm$Geneid, fpkm_values$Geneid)]
genes_fpkm$ZHF10 <- fpkm_values$ZHF10[match(genes_fpkm$Geneid, fpkm_values$Geneid)]
genes_fpkm$ZC15 <- fpkm_values$ZC15[match(genes_fpkm$Geneid, fpkm_values$Geneid)]

#apply log2 + 1 transformation
genes_fpkm <- log2(genes_fpkm[, c(2:5)] + 1)

col <- colorRampPalette(RColorBrewer::brewer.pal(9, "Blues"))(50)

pheatmap(genes_fpkm, 
         cluster_rows = F, 
         cluster_cols = F, 
         treeheight_row = F, 
         show_rownames = T, 
         scale = "none", 
         border_color = NA, 
         color = col, 
         labels_col = c("4 dpf", "10 dpf", "10HFD", "15 dpf"))

