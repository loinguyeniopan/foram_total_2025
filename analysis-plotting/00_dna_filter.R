# Purpose: Filter representative 37F-41F ASVs by primer motif, putative chimera motif, length, occurrence, and read count.
# Outputs: only_foram.csv, foram_final.csv, foram_final.fasta, and sequence-length summaries.

# ============================
# Load Required Packages
# ============================
library(tidyverse)
library(magrittr)
library(Biostrings)
library(scales)

# ============================
# 1. Filter Foraminifera Sequences (s14–17)
# ============================

# Load sequences
sequences <- readDNAStringSet("total_representative_sequences.fasta")

# Define motifs
pattern <- "GACAG(.*)GGTGGT"   # Long fragment 37F GACAG and 41F GGTGGT
chim1   <- "GACAG(.*)GACAG"
chim2   <- "GGTGGT(.*)GGTGGT"

# Filter sequences by motif and remove chimeras
filtered_sequences <- sequences[grepl(pattern, sequences)] %>%
  .[!grepl(chim1, .)] %>%
  .[!grepl(chim2, .)] %>%
  .[width(.) >= 68]  # keep only sequences ≥ 68 bp

# Save filtered fasta
writeXStringSet(filtered_sequences, "only_foram.fasta")

# ============================
# 2. Filter ASV Table
# ============================

# Load ASV table and keep only IDs present in filtered fasta
asv_table <- read.table("total_ASV_table.tsv", header = TRUE, sep = "\t")
asv_table_filtered <- asv_table %>% 
  filter(ASV_ID %in% names(filtered_sequences))

write.csv(asv_table_filtered, "only_foram.csv", row.names = FALSE)

# Keep ASVs occurring in at least two samples and with at least 10 total reads
min_sample_occurrence <- 2
min_total_reads <- 10

df <- read.csv("only_foram.csv", header = TRUE, row.names = 1) %>%
  .[rowSums(. > 0) >= min_sample_occurrence, ] %>%
  .[rowSums(.) >= min_total_reads, ] %>%
  .[, colSums(.) > 0]           # remove samples with 0 reads

write.csv(df, "foram_final.csv")

# Final fasta
final_asv   <- rownames(df)
final_fasta <- filtered_sequences[final_asv]
writeXStringSet(final_fasta, "foram_final.fasta")

# Save ASV → sequence mapping
fasta_df <- tibble(ASV = names(final_fasta),
                   sequence = as.character(final_fasta))
write.csv(fasta_df, "final_asv_sequences.csv", row.names = FALSE)


# ======================
# 3. Pre-filtering sequence analysis
# ======================

# Load sequences and get lengths
seqs <- readDNAStringSet("total_representative_sequences.fasta")
seqs_df <- data.frame(ASV_ID = names(seqs), seqs_length = width(seqs))

# Load ASV table (has ASV_ID column already)
asv_table <- read.table("total_ASV_table.tsv", header = TRUE, sep = "\t", stringsAsFactors = FALSE)

# Calculate read counts
asv_table$read <- rowSums(asv_table[, -1])  # all but ASV_ID
reads <- sum(asv_table$read)
ASVs  <- nrow(asv_table)

# Merge ASV table with sequence lengths
merged_df <- merge(asv_table, seqs_df, by = "ASV_ID")

# Summary
summary(merged_df$seqs_length)

# Plots
ggplot(merged_df, aes(x = seqs_length)) + 
  geom_histogram(binwidth = 10, color = "black", fill = "darkorange") +
  labs(x = "Sequence length", y = "Number of ASVs",
       title = paste0("ASVs length distribution of 37F-41F sequence reads\n",
                      "Total: ", comma(reads), " reads and ", comma(ASVs), " ASVs"))

ggplot(merged_df, aes(x = seqs_length, y = read)) + 
  geom_line(color = "red", size = 1) +
  labs(x = "Sequence length", y = "Number of reads",
       title = paste0("ASVs length distribution of 37F-41F sequence reads\n",
                      "Total: ", comma(reads), " reads and ", comma(ASVs), " ASVs"))


# ======================
# 4. Post-filtering sequence analysis
# ======================

# Load filtered sequences
seqs <- readDNAStringSet("foram_final.fasta")
seqs_df <- data.frame(ASV_ID = names(seqs), seqs_length = width(seqs))

# Load filtered ASV table (ASV IDs are rownames → move them into a column)
asv_table <- read.csv("foram_final.csv", header = TRUE, row.names = 1) %>%
  tibble::rownames_to_column("ASV_ID")

# Calculate read counts
asv_table$read <- rowSums(asv_table[, -1])
reads <- sum(asv_table$read)
ASVs  <- nrow(asv_table)

# Merge ASV table with sequence lengths
merged_df <- merge(asv_table, seqs_df, by = "ASV_ID")

# Summary
summary(merged_df$seqs_length)

# Plots
ggplot(merged_df, aes(x = seqs_length)) + 
  geom_histogram(binwidth = 10, color = "black", fill = "darkorange") +
  labs(x = "Sequence length", y = "Number of ASVs",
       title = paste0("ASVs length distribution of 37F-41F sequence reads\n",
                      "Total: ", comma(reads), " reads and ", comma(ASVs), " ASVs"))

ggplot(merged_df, aes(x = seqs_length, y = read)) + 
  geom_line(color = "red", size = 1) +
  labs(x = "Sequence length", y = "Number of reads",
       title = paste0("ASVs length distribution of 37F-41F sequence reads\n",
                      "Total: ", comma(reads), " reads and ", comma(ASVs), " ASVs"))


##########################
# END
##########################
