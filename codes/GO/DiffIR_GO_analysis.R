#diff IR GO analysis
#zebrafish data

library(tidyverse)
library(viridis)
library(RColorBrewer)


# GO analysis -------------------------------------------------------------

#load GO analysis

#ZC10 vs ZC4
DAVID_ZC10vsZC4 <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/GO/10 dpf vs 4 dpf/GO BP diff IR 10 dpf vs 4 dpf.txt", header = TRUE, sep = "\t")
REVIGO_ZC10vsZC4 <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/GO/10 dpf vs 4 dpf/GO BP diff IR 10 dpf vs 4 dpf Revigo.tsv", header = TRUE, sep = "\t")

#ZC15 vs ZC4
DAVID_ZC15vsZC4 <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/GO/15 dpf vs 4 dpf/GO BP diff IR 15 dpf vs 4 dpf.txt", header = TRUE, sep = "\t")
REVIGO_ZC15vsZC4 <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/GO/15 dpf vs 4 dpf/GO BP diff IR 15 dpf vs 4 dpf Revigo.tsv", header = TRUE, sep = "\t")

#ZC15 vs ZC10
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


#subset the significant terms (p-value < 0.05 & fold enrichment > 2)
REVIGO_ZC10vsZC4_sig <- REVIGO_ZC10vsZC4 %>% 
  subset(PValue < 0.05 & Fold.Enrichment > 2) %>% 
  arrange(desc(X.))

REVIGO_ZC15vsZC4_sig <- REVIGO_ZC15vsZC4 %>% 
  subset(PValue < 0.05 & Fold.Enrichment > 2) %>% 
  arrange(desc(X.))

REVIGO_ZC15vsZC10_sig <- REVIGO_ZC15vsZC10 %>% 
  subset(PValue < 0.05 & Fold.Enrichment > 2) %>% 
  arrange(desc(X.))


#subset the top 10 terms per contrast and add contrast column
REVIGO_ZC10vsZC4_sig <- REVIGO_ZC10vsZC4_sig[c(1:10), ] %>% 
  mutate(contrast = "10 dpf vs 4 dpf")

REVIGO_ZC15vsZC4_sig <- REVIGO_ZC15vsZC4_sig[c(1:10), ] %>% 
  mutate(contrast = "15 dpf vs 4 dpf")

REVIGO_ZC15vsZC10_sig <- REVIGO_ZC15vsZC10_sig[c(1:10), ] %>% 
  mutate(contrast = "15 dpf vs 10 dpf")


#join tables
REVIGO_all <- do.call("rbind", list(REVIGO_ZC10vsZC4_sig, 
                                    REVIGO_ZC15vsZC4_sig, 
                                    REVIGO_ZC15vsZC10_sig))

#add a number (from 1 to 30)
REVIGO_all$Order <- c(1:30)

#create a column containing the GO term name
REVIGO_all$Term <- gsub(".*~", "", REVIGO_all$Term)

#factor for ordering
REVIGO_all$Term <- paste(REVIGO_all$Order, REVIGO_all$Term, sep = "-")
REVIGO_all$Term <- factor(REVIGO_all$Term, levels = rev(unique(REVIGO_all$Term)))

#convert % to proportion
REVIGO_all$X. <- REVIGO_all$X. / 100


#generate plot
GO_diffIR_plot <- ggplot(REVIGO_all, aes(x = X., y = Term, color = PValue, size = Count)) + 
  geom_point() + 
  scale_color_viridis(direction = 1, option = "magma", begin = 0.2, end = 0.8) + 
  facet_wrap(~factor(contrast, levels = c("10 dpf vs 4 dpf", "15 dpf vs 4 dpf", "15 dpf vs 10 dpf")), strip.position = "top", nrow = 3, scales = "free") + 
  theme_bw() + 
  theme(axis.title = element_text(size = rel(1), face = "bold"), 
        axis.text = element_text(size = rel(0.8)), 
        axis.title.y = element_blank(), 
        strip.background = element_blank(), 
        strip.placement = "outside", 
        strip.text.x.top = element_text(size = rel(1.2)), 
        panel.spacing.x = unit(5, "mm")) + 
  xlab("Gene Ratio")


#save plots
#ggsave("D:/PhD thesis/My data/Zebrafish/Paper/IR/Figures/Zebrafish-GO-diff-IR.pdf", GO_diffIR_plot, width = 5.6, height = 7.6, units = "in")
#ggsave("D:/PhD thesis/My data/Zebrafish/Paper/IR/Figures/Zebrafish-GO-diff-IR.png", GO_diffIR_plot, width = 5.6, height = 7.6, units = "in", dpi = 600)


# integrate GO analysis with diff IR --------------------------------------

#load diff IR data
diffIR_ZC10vsZC4 <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Differential IR/Results/Zebrafish sig diff IR 10 dpf vs 4 dpf.txt", header = TRUE, sep = "\t")
diffIR_ZC15vsZC4 <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Differential IR/Results/Zebrafish sig diff IR 15 dpf vs 4 dpf.txt", header = TRUE, sep = "\t")
diffIR_ZC15vsZC10 <- read.delim("D:/PhD thesis/My data/Zebrafish/Paper/IR/Differential IR/Results/Zebrafish sig diff IR 15 dpf vs 10 dpf.txt", header = TRUE, sep = "\t")


#unlist the Genes column in the GO tables

#10 dpf vs 4 dpf

#add numbers for ordering (from 1 to 10)
REVIGO_ZC10vsZC4_sig$Order <- c(1:10)

#create a column containing the GO term name
REVIGO_ZC10vsZC4_sig$Term <- gsub(".*~", "", REVIGO_ZC10vsZC4_sig$Term)

#name for ordering
REVIGO_ZC10vsZC4_sig$Term <- paste(REVIGO_ZC10vsZC4_sig$Order, REVIGO_ZC10vsZC4_sig$Term, sep = "-")

#unlist genes
REVIGO_ZC10vsZC4_sig$Genes <- gsub(" ", "", REVIGO_ZC10vsZC4_sig$Genes)

REVIGO_ZC10vsZC4_sig <- REVIGO_ZC10vsZC4_sig %>% 
  mutate(Genes = strsplit(as.character(Genes), ",")) %>% 
  unnest(Genes)

names(REVIGO_ZC10vsZC4_sig)[6] <- "Geneid"


#15 dpf vs 4 dpf

#add a number for ordering (from 11 to 20)
REVIGO_ZC15vsZC4_sig$Order <- c(11:20)

#create a column containing the GO term name
REVIGO_ZC15vsZC4_sig$Term <- gsub(".*~", "", REVIGO_ZC15vsZC4_sig$Term)

#name for ordering
REVIGO_ZC15vsZC4_sig$Term <- paste(REVIGO_ZC15vsZC4_sig$Order, REVIGO_ZC15vsZC4_sig$Term, sep = "-")

#unlist genes
REVIGO_ZC15vsZC4_sig$Genes <- gsub(" ", "", REVIGO_ZC15vsZC4_sig$Genes)

REVIGO_ZC15vsZC4_sig <- REVIGO_ZC15vsZC4_sig %>% 
  mutate(Genes = strsplit(as.character(Genes), ",")) %>% 
  unnest(Genes)

names(REVIGO_ZC15vsZC4_sig)[6] <- "Geneid"


#15 dpf vs 10 dpf

#add a number for ordering (from 21 to 30)
REVIGO_ZC15vsZC10_sig$Order <- c(21:30)

#create a column containing the GO term name
REVIGO_ZC15vsZC10_sig$Term <- gsub(".*~", "", REVIGO_ZC15vsZC10_sig$Term)

#name for ordering
REVIGO_ZC15vsZC10_sig$Term <- paste(REVIGO_ZC15vsZC10_sig$Order, REVIGO_ZC15vsZC10_sig$Term, sep = "-")

#unlist genes
REVIGO_ZC15vsZC10_sig$Genes <- gsub(" ", "", REVIGO_ZC15vsZC10_sig$Genes)

REVIGO_ZC15vsZC10_sig <- REVIGO_ZC15vsZC10_sig %>% 
  mutate(Genes = strsplit(as.character(Genes), ",")) %>% 
  unnest(Genes)

names(REVIGO_ZC15vsZC10_sig)[6] <- "Geneid"


#add diff IR info for genes in the GO terms

#10 dpf vs 4 dpf
REVIGO_ZC10vsZC4_sig <- REVIGO_ZC10vsZC4_sig %>% 
  left_join(diffIR_ZC10vsZC4, by = "Geneid", relationship = "many-to-many")

#15 dpf vs 4 dpf
REVIGO_ZC15vsZC4_sig <- REVIGO_ZC15vsZC4_sig %>% 
  left_join(diffIR_ZC15vsZC4, by = "Geneid", relationship = "many-to-many")

#15 dpf vs 10 dpf
REVIGO_ZC15vsZC10_sig <- REVIGO_ZC15vsZC10_sig %>% 
  left_join(diffIR_ZC15vsZC10, by = "Geneid", relationship = "many-to-many")


#join all tables
GO_diffIR_all <- do.call("rbind", list(REVIGO_ZC10vsZC4_sig[, c(1:18, 21:23)], 
                                       REVIGO_ZC15vsZC4_sig[, c(1:18, 21:23)], 
                                       REVIGO_ZC15vsZC10_sig[, c(1:18, 21:23)]))

#add factor
GO_diffIR_all$Term <- factor(GO_diffIR_all$Term, levels = rev(unique(GO_diffIR_all$Term)))

#label introns (UP and DOWN)
GO_diffIR_all <- GO_diffIR_all %>% 
  mutate(IR = ifelse(deltaIRratio > 0.1, "Increased", "Decreased"))

GO_diffIR_all$IR <- factor(GO_diffIR_all$IR, levels = c("Increased", "Decreased"))


#plot
diffIR_plot <- ggplot(GO_diffIR_all, aes(x = deltaIRratio, y = Term, color = IR)) + 
  geom_violin(lwd = 0.5, color = "dodgerblue", width = 0.8) + 
  geom_jitter(height = 0.1, alpha = 0.7, size = 0.5) + 
  facet_wrap(~factor(contrast, levels = c("10 dpf vs 4 dpf", "15 dpf vs 4 dpf", "15 dpf vs 10 dpf")), strip.position = "top", nrow = 3, scales = "free") + 
  theme_classic() + 
  theme(axis.line.y = element_blank(), 
        axis.ticks.y = element_blank(), 
        axis.text.y = element_blank(), 
        axis.title = element_text(size = rel(1), face = "bold"), 
        axis.text = element_text(size = rel(0.8)), 
        axis.title.y = element_blank(), 
        strip.background = element_blank(), 
        strip.placement = "outside", 
        strip.text.x.top = element_text(size = rel(1.2)), 
        panel.spacing.x = unit(5, "mm")) + 
  xlab(expression(bold(Delta*"IR ratio"))) + 
  geom_vline(xintercept = 0, linetype = "dashed") + 
  scale_color_manual(values = c("#B35806", "#542788"))


#save plots
#ggsave("D:/PhD thesis/My data/Zebrafish/Paper/IR/Figures/Zebrafish-GO-diff-IR-pt2.pdf", diffIR_plot, width = 3.6, height = 7.6, units = "in")
#ggsave("D:/PhD thesis/My data/Zebrafish/Paper/IR/Figures/Zebrafish-GO-diff-IR-pt2.png", diffIR_plot, width = 3.6, height = 7.6, units = "in", dpi = 600)

