#code to analyze the position of retained introns
#zebrafish

library(tidyverse)
library(GenomicFeatures)
library(ggsci)

# load data ---------------------------------------------------------------

#load lists of retained introns per group

#4 dpf
ZC4_ir <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/IR events/Zebrafish 4dpf-ZC4 ALL retained introns.txt", header = TRUE, sep = "\t")

#10 dpf
ZC10_ir <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/IR events/Zebrafish 10dpf-ZC10 ALL retained introns.txt", header = TRUE, sep = "\t")

#15 dpf
ZC15_ir <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/IR events/Zebrafish 15dpf-ZC15 ALL retained introns.txt", header = TRUE, sep = "\t")


# analyze intron position -------------------------------------------------

#retrieve gene coordinates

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
filterValues_4dpf <- unique(ZC4_ir$Geneid)

#10 dpf
filterValues_10dpf <- unique(ZC10_ir$Geneid)

#15 dpf
filterValues_15dpf <- unique(ZC15_ir$Geneid)

#set the list of attributes
attributeNames <- c("ensembl_gene_id", "start_position", "end_position")

#run the query

#4 dpf
ir_genes_4dpf <- biomaRt::getBM(attributes = attributeNames, 
                                filters = filterType, 
                                values = filterValues_4dpf, 
                                mart = ensembl102)

#10 dpf
ir_genes_10dpf <- biomaRt::getBM(attributes = attributeNames, 
                                 filters = filterType, 
                                 values = filterValues_10dpf, 
                                 mart = ensembl102)

#15 dpf
ir_genes_15dpf <- biomaRt::getBM(attributes = attributeNames, 
                                 filters = filterType, 
                                 values = filterValues_15dpf, 
                                 mart = ensembl102)


#calculate the normalized intron position

#4 dpf

#add gene coordinates to the IR table
ZC4_ir$gene.start <- ir_genes_4dpf$start_position[match(ZC4_ir$Geneid, ir_genes_4dpf$ensembl_gene_id)]
ZC4_ir$gene.end <- ir_genes_4dpf$end_position[match(ZC4_ir$Geneid, ir_genes_4dpf$ensembl_gene_id)]

ZC4_ir$gene.length <- ZC4_ir$gene.end - ZC4_ir$gene.start

ZC4_ir <- ZC4_ir %>% 
  mutate(intron.position = ifelse(Strand == "+", End - gene.start, gene.end - Start))

ZC4_ir$intron.position <- ZC4_ir$intron.position / ZC4_ir$gene.length

#add tissue label
ZC4_ir$age <- "4 dpf"


#10 dpf

#add gene coordinates to the IR table
ZC10_ir$gene.start <- ir_genes_10dpf$start_position[match(ZC10_ir$Geneid, ir_genes_10dpf$ensembl_gene_id)]
ZC10_ir$gene.end <- ir_genes_10dpf$end_position[match(ZC10_ir$Geneid, ir_genes_10dpf$ensembl_gene_id)]

ZC10_ir$gene.length <- ZC10_ir$gene.end - ZC10_ir$gene.start

ZC10_ir <- ZC10_ir %>% 
  mutate(intron.position = ifelse(Strand == "+", End - gene.start, gene.end - Start))

ZC10_ir$intron.position <- ZC10_ir$intron.position / ZC10_ir$gene.length

#add tissue label
ZC10_ir$age <- "10 dpf"


#15 dpf

#add gene coordinates to the IR table
ZC15_ir$gene.start <- ir_genes_15dpf$start_position[match(ZC15_ir$Geneid, ir_genes_15dpf$ensembl_gene_id)]
ZC15_ir$gene.end <- ir_genes_15dpf$end_position[match(ZC15_ir$Geneid, ir_genes_15dpf$ensembl_gene_id)]

ZC15_ir$gene.length <- ZC15_ir$gene.end - ZC15_ir$gene.start

ZC15_ir <- ZC15_ir %>% 
  mutate(intron.position = ifelse(Strand == "+", End - gene.start, gene.end - Start))

ZC15_ir$intron.position <- ZC15_ir$intron.position / ZC15_ir$gene.length

#add tissue label
ZC15_ir$age <- "15 dpf"


#join all tables
all_ir <- do.call("rbind", list(ZC4_ir, ZC10_ir, ZC15_ir))

all_ir$age <- factor(all_ir$age, levels = c("4 dpf", "10 dpf", "15 dpf"))

#plot normalized intron positions
intron_position_plot <- ggplot(data = all_ir, aes(x = intron.position, color = age)) + 
  geom_density(lwd = 1, key_glyph = draw_key_path) + 
  theme_classic() + 
  theme(axis.title = element_text(size = rel(1.2), face = "bold"), 
        axis.text = element_text(size = rel(1)), 
        legend.title = element_blank(), 
        legend.position = "inside", 
        legend.position.inside = c(0.8, 0.2)) + 
  xlab("Normalized intron position") + 
  ylab("Density") + 
  scale_color_manual(values = c("#E08214", "#9970AB", "#5AAE61"))

#save plots
ggsave("D:/PhD thesis/My data/Zebrafish/Paper/IR/Figures/Zebrafish-normalized-position-of-retained-introns.pdf", intron_position_plot, width = 4, height = 3.2, units = "in")
ggsave("D:/PhD thesis/My data/Zebrafish/Paper/IR/Figures/Zebrafish-normalized-position-of-retained-introns.png", intron_position_plot, width = 4, height = 3.2, units = "in", dpi = 600)


# analyze whether IR events are in coding or non-coding regions -----------

#generate TxDb object
gtf <- makeTxDbFromGFF("D:/PhD thesis/My data/Zebrafish/GTF ENSEMBL 102/Danio_rerio.GRCz11.102.gtf")

#extract data of the 5 and 3 UTRs
fiveutrs <- fiveUTRsByTranscript(gtf, use.names = T) %>% 
  as.data.frame()

threeutrs <- threeUTRsByTranscript(gtf, use.names = T) %>% 
  as.data.frame()

#transcripts per gene
txs <- transcriptsBy(gtf, by = "gene") %>% 
  as.data.frame()

fiveutrs$gene.id <- txs$group_name[match(fiveutrs$group_name, txs$tx_name)]
threeutrs$gene.id <- txs$group_name[match(threeutrs$group_name, txs$tx_name)]


#coordinates for identifying retained introns within UTRs
fiveutrs <- fiveutrs %>% 
  arrange(gene.id, group_name, start, end) %>% 
  group_by(group_name) %>% 
  mutate(coordinates = paste0(gene.id, "/", seqnames, ":", end, "-", lead(start-1)))

threeutrs <- threeutrs %>% 
  arrange(gene.id, group_name, start, end) %>% 
  group_by(group_name) %>% 
  mutate(coordinates = paste0(gene.id, "/", seqnames, ":", end, "-", lead(start-1)))

#label introns
all_ir <- all_ir %>% 
  mutate(coordinates = paste0(Geneid, "/", Chr, ":", Start, "-", End)) %>% 
  mutate(location = ifelse(coordinates %in% fiveutrs$coordinates, "5UTR", "CDS")) %>% 
  mutate(location = ifelse(coordinates %in% threeutrs$coordinates, "3UTR", location))

#save table
#write.table(all_ir, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron position/Zebrafish all retained introns 4-10-15 dpf-intron location.txt", quote = F, sep = "\t", row.names = F)

#summary of intron locations
ir_location <- data.frame(age = c(rep("4 dpf", 3), rep("10 dpf", 3), rep("15 dpf", 3)), 
                          location = rep(c("5UTR", "CDS", "3UTR"), 3), 
                          count = c(length(all_ir$IntronID[all_ir$age == "4 dpf" & all_ir$location == "5UTR"]), 
                                    length(all_ir$IntronID[all_ir$age == "4 dpf" & all_ir$location == "CDS"]), 
                                    length(all_ir$IntronID[all_ir$age == "4 dpf" & all_ir$location == "3UTR"]), 
                                    length(all_ir$IntronID[all_ir$age == "10 dpf" & all_ir$location == "5UTR"]), 
                                    length(all_ir$IntronID[all_ir$age == "10 dpf" & all_ir$location == "CDS"]), 
                                    length(all_ir$IntronID[all_ir$age == "10 dpf" & all_ir$location == "3UTR"]), 
                                    length(all_ir$IntronID[all_ir$age == "15 dpf" & all_ir$location == "5UTR"]), 
                                    length(all_ir$IntronID[all_ir$age == "15 dpf" & all_ir$location == "CDS"]), 
                                    length(all_ir$IntronID[all_ir$age == "15 dpf" & all_ir$location == "3UTR"])), 
                          total = c(rep(length(all_ir$IntronID[all_ir$age == "4 dpf"]), 3), 
                                    rep(length(all_ir$IntronID[all_ir$age == "10 dpf"]), 3), 
                                    rep(length(all_ir$IntronID[all_ir$age == "15 dpf"]), 3)))

#calculate percentages
ir_location$percentage <- (ir_location$count * 100) / ir_location$total

#assign factors
ir_location$location <- factor(ir_location$location, levels = c("5UTR", "CDS", "3UTR"))
levels(ir_location$location) <- c("5' UTR", "CDS", "3' UTR")

ir_location$age <- factor(ir_location$age, levels = c("4 dpf", "10 dpf", "15 dpf"))

#plot
ir_location_plot <- ggplot(data = ir_location, aes(x = age, y = percentage, fill = location)) + 
  ylab("Retained introns (%)") + 
  geom_bar(stat = "identity", position = "stack", color = "black") + 
  theme_classic() + 
  theme(axis.title = element_text(size = rel(1.2), face = "bold"), 
        axis.text = element_text(size = rel(1)), 
        axis.title.x = element_blank(), 
        axis.text.x = element_text(angle = 45, hjust = 1), 
        legend.title = element_blank()) + 
  scale_fill_brewer(palette = "Accent")

#save plots
#ggsave("D:/PhD thesis/My data/Zebrafish/Paper/IR/Figures/Zebrafish-location-of-retained-introns.pdf", ir_location_plot, width = 3.23, height = 3.2, units = "in")
#ggsave("D:/PhD thesis/My data/Zebrafish/Paper/IR/Figures/Zebrafish-location-of-retained-introns.png", ir_location_plot, width = 3.23, height = 3.2, units = "in", dpi = 600)

#save table
#write.table(all_ir, file = "D:/PhD thesis/My data/Zebrafish/Paper/IR/Intron position/Zebrafish location of retained introns-summary.txt", quote = F, sep = "\t", row.names = F)

