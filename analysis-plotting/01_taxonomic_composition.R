# Purpose: Summarize and plot read and ASV taxonomic composition across stations and platforms.
# Inputs: foram_final.csv, total_filter_stats.tsv, total_assigned-vsearch_80.tsv, and total_metadata.csv.

# ============================
# Load libraries
# ============================
library(Biostrings)
library(dplyr)
library(tidyr)
library(ggplot2)
library(scales)
library(tibble)

# ============================
# 1. Filter abundance table (again for make sure same dataset)
# ============================
asv_table <- read.csv("foram_final.csv", header = TRUE, row.names = 1)

# Create a new data frame and apply the final ASV filtering thresholds
min_sample_occurrence <- 2
min_total_reads <- 10

df <- asv_table
df <- df[rowSums(df > 0) >= min_sample_occurrence, ]
df <- df[rowSums(df) >= min_total_reads, ]
df <- df[, colSums(df) > 0]

# ============================
# 2. Filtering stats
# ============================
filtering <- read.table("total_filter_stats.tsv", header = TRUE, sep = "\t")

final_reads <- colSums(df)
final_ASV   <- apply(df, 2, function(x) sum(x > 0))

final_summary <- data.frame(
  sample_ID   = names(final_reads),
  final_reads = as.numeric(final_reads),
  final_ASV   = as.numeric(final_ASV)
)

# Merge with filtering stats
filtering <- left_join(filtering, final_summary, by = "sample_ID")
head(filtering)

# Save the filtering summary
write.csv(filtering, "filter_stats.csv", row.names = FALSE)


# ============================
# 3. Taxonomic assignment
# ============================
taxon <- read.table("total_assigned-vsearch_80.tsv", header = TRUE, sep = "\t")

head(taxon)

# Replace blanks as unassigned
taxon$taxon1[taxon$taxon1 == ""] <- "unassigned"
taxon$taxon2[taxon$taxon2 == ""] <- "unassigned"
rownames(taxon) <- taxon$sequence

# Add taxon info to abundance table
df_asv <- df %>%
  rownames_to_column("ASV")

df_asv$taxon          <- taxon[df_asv$ASV, "taxon"]
df_asv$mean.similarity <- taxon[df_asv$ASV, "mean.similarity"]
df_asv$reference.ids   <- taxon[df_asv$ASV, "reference.ids"]

head(df_asv)

write.csv(df_asv, "foram_assigned.csv", row.names = FALSE)

# ============================
# 4. Relative abundance (by taxon class level
# ============================
# Convert to percentages
df_percent <- df %>%
              apply( 2, function(x) (x / sum(x)) * 100) %>%
              as.data.frame()

# Convert to long format for plot barplot
df_long <- df_percent %>%
  as.data.frame() %>%
  rownames_to_column(var = "ASV") %>%
  pivot_longer(cols = -ASV, names_to = "sample_id", values_to = "percentage")

# Add taxonomy for order and class levels
df_long$taxon1 <- taxon[df_long$ASV, "taxon1"]
df_long$taxon2 <- taxon[df_long$ASV, "taxon2"]

# Merge taxon
df_long$merge_taxon <- paste(df_long$taxon1, df_long$taxon2, sep = "_")

# Summarize at taxon level
df_summary <- df_long %>%
  group_by(sample_id, merge_taxon) %>%
  summarise(total_percentage = sum(percentage, na.rm = TRUE), .groups = "drop")

# Collapse rare groups (<2%)
df_summary <- df_summary %>%
  mutate(taxon = if_else(total_percentage < 2, "u_Others <2%", merge_taxon))


# ============================
# 5. Metadata join
# ============================
metadata <- read.csv("total_metadata.csv", header = TRUE, row.names = 1) %>%
  rownames_to_column("sample_id")

df_summary <- left_join(df_summary, 
                        metadata %>% select(sample_id, platform, year_station, station),
                        by = "sample_id")

# Add missing reference station
new_row <- df_summary[1, ]
new_row[,] <- NA
new_row$station <- "Z_RefSo"
new_row$total_percentage <- 0
new_row$platform <- "DANF21"
new_row$year_station <- "D21_RefSo"
df_summary <- rbind(df_summary, new_row)

# Show rows with NA values with missing value is corrected
df_summary[!complete.cases(df_summary), ]

# ============================
# 6. Average abundance by year
# ============================
df_avg <- df_summary %>%
  group_by(merge_taxon, year_station) %>%
  summarise(avg_percentage = mean(total_percentage, na.rm = TRUE), .groups = "drop") %>%
  arrange(desc(avg_percentage))

write.csv(df_avg, "foram_avg_abundance.csv", row.names = FALSE)

# ============================
# 7. Plot relative abundance
# ============================
colors <- c("#1F78B4", "#A6CEE3", 
            "#8B0000", "#B22222", "#D34F34",
            "#E86F43", "#F87F54", "#FF8A00",
            "#FFEB8F", "#FFDD33", "#FFB500",
            "#2a9d8f", 
            "gray", "#999999")

p1 <- ggplot(df_summary, aes(x = station, y = total_percentage, fill = taxon)) +
  geom_col(position = "fill", width = 0.8) +
  facet_wrap(~ platform, scales = "free_x", labeller = label_both, ncol = 1, switch = "y") +
  scale_fill_manual(values = colors) +
  scale_y_continuous(labels = percent_format(accuracy = 1)) +
  labs(x = "Station", y = "Read abundance", fill = "Taxon group") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))

p1


# ============================
# 8. ASV Richness (presence/absence)
# ============================
df_rich <- asv_table

# Convert to presence/absence
df_rich[df_rich > 0] <- 1

# Convert to percentages
df_percent_rich <- df_rich %>%
                   apply(2, function(x) (x / sum(x)) * 100) %>% 
                   as.data.frame()

# Long format + taxon annotation (order and class levels)
df_long_rich <- rownames_to_column(df_percent_rich, var = "ASV") %>%
  pivot_longer(cols = -ASV, names_to = "sample_id", values_to = "percentage")

df_long_rich$taxon1 <- taxon[df_long_rich$ASV, "taxon1"]
df_long_rich$taxon2 <- taxon[df_long_rich$ASV, "taxon2"]
df_long_rich$merge_taxon <- paste(df_long_rich$taxon1, df_long_rich$taxon2, sep = "_")

# Summarize by taxon
df_summary_rich <- df_long_rich %>%
  group_by(sample_id, merge_taxon) %>%
  summarise(total_percentage = sum(percentage, na.rm = TRUE), .groups = "drop") %>%
  mutate(taxon = if_else(total_percentage < 2, "u_Others <2%", merge_taxon))

# Join metadata
df_summary_rich <- left_join(df_summary_rich,
                             metadata %>% select(sample_id, platform, year_station, station),
                             by = "sample_id")

# Add missing reference row
new_row <- df_summary_rich[1, ]
new_row[,] <- NA
new_row$station <- "Z_RefSo"
new_row$total_percentage <- 0
new_row$platform <- "DANF21"
new_row$year_station <- "D21_RefSo"
df_summary_rich <- rbind(df_summary_rich, new_row)



# ============================
# 9. Plot ASV Richness
# ============================

# Define color palette 
colors <- c("#1F78B4", "#A6CEE3", 
            "#B22222", "#D34F34",
            "#E86F43", 
            "#FFEB8F", "#FFDD33",  "#FFB500",
            "#2a9d8f",
            "gray", "#999999", "red")

p2 <- ggplot(df_summary_rich, aes(x = station, y = total_percentage, fill = taxon)) +
  geom_col(position = "fill", width = 0.8) +
  facet_wrap(~ platform, scales = "free_x", labeller = label_both, ncol = 1, switch = "y") +
  scale_fill_manual(values = colors) +
  scale_y_continuous(labels = percent_format(accuracy = 1)) +
  labs(x = "Station", y = "ASV abundance", fill = "Taxon group") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))

p2



########################################
# END
########################################


