# Purpose: Derive foraminiferal ecological groups from the 2018 environmental gradient and calculate fgAMBI for 2018 and 2021 samples.
# Inputs: foram_final.csv and total_metadata.csv.
# Note: Ecological groups are trained on the 2018 gradient and then applied to both sampling years.

############################
# Load required libraries
############################
library(dplyr)
library(FactoMineR)
library(factoextra)
library(metagenomeSeq)
library(vegan)
library(Hmisc)
library(ggplot2)
library(reshape2)
library(tidyr)

####################################################
# 1. Load ASV table & metadata, filter abundances
####################################################

asv_table <- read.csv("foram_final.csv", header = TRUE, row.names = 1)

# Filter: keep ASVs occurring in at least two samples and total >= 1000
min_sample_occurrence <- 2
min_total_reads <- 1000

df <- asv_table
df <- df[rowSums(df > 0) >= min_sample_occurrence, ]
df <- df[rowSums(df) >= min_total_reads, ]
df <- df[, colSums(df) > 0]

metadata <- read.csv("total_metadata.csv", header = TRUE, row.names = 1)
metadata_id <- metadata[rownames(metadata) %in% colnames(df), ]

# Reorder metadata to match ASV table
metadata_id <- metadata_id[match(colnames(df), rownames(metadata_id)), ]

##########################################
# 2. CSS normalization and Split datasets
##########################################
ASV_read_count <- as.data.frame(df)
metaSeqObject <- newMRexperiment(ASV_read_count)
metaSeqObject_CSS <- cumNorm(metaSeqObject, p = cumNormStatFast(metaSeqObject))
com <- data.frame(MRcounts(metaSeqObject_CSS, norm = TRUE, log = TRUE))
m_com <- as.matrix(t(com))  

# Calculate Hill’s numbers
shannon <- diversity(m_com, index = "shannon")
metadata_id$exp_H <- exp(shannon)

# Split datasets (DANF18 / DANF21)

DANF18 <- metadata_id[metadata_id$platform == "DANF18", ]
DANF21 <- metadata_id[metadata_id$platform == "DANF21", ]

asv_table_DANF18 <- com[, colnames(com) %in% rownames(DANF18)]
asv_table_DANF18 <- asv_table_DANF18[rowSums(asv_table_DANF18) > 0, ]

asv_table_DANF21 <- com[, colnames(com) %in% rownames(DANF21)]
asv_table_DANF21 <- asv_table_DANF21[rowSums(asv_table_DANF21) > 0, ]


# Normalize exp_H within each platform and add to each dataset
DANF18$hill_eqs <- DANF18$exp_H / max(DANF18$exp_H)
DANF21$hill_eqs <- DANF21$exp_H / max(DANF21$exp_H)


#############################################
# 3. PCA for DANF18 environmental variables
#############################################

env18 <- DANF18 %>%
  distinct(year_station, .keep_all = TRUE)

rownames(env18) <- sub("_[0-9]+$", "", rownames(env18))
environmental_variables_18 <- c("Ba", "Cr", "Cu", "Pb", "Zn", "THC")
env18 <- env18[, intersect(environmental_variables_18, names(env18)), drop = FALSE]
env18 <- env18[, colSums(is.na(env18)) == 0]
env18_log <- env18 %>% mutate(across(where(is.numeric), ~ log10(1 + .)))

pca18 <- PCA(env18_log, scale.unit = TRUE, graph = FALSE)

# Variance explained by each principal component
fviz_eig(pca18, addlabels = TRUE, barfill = "steelblue", barcolor = "black")

# PCA variable contribution plot
fviz_pca_var(pca18, col.var = "contrib",
             gradient.cols = c("steelblue", "orange",  "red"), 
             repel = TRUE) 

fviz_pca_biplot(pca18, 
                repel = TRUE, 
                col.var = "red", 
                col.ind = "blue") 

fviz_contrib(pca18, choice = "var", axes = 1, top = 10)

# Extracted PC1 score as environmental stress
pca_scores18 <- as.data.frame(pca18$ind$coord)


# ==========================================================
# 4. Average ASVs by prefix (technical replicate collapse)
# ==========================================================
collapse_by_prefix <- function(asv_table) {
  sample_prefixes <- sub("_[0-9]+$", "", colnames(asv_table))
  asv_table_t <- as.data.frame(t(asv_table))
  asv_table_t$prefix <- sample_prefixes
  asv_avg <- asv_table_t %>%
    group_by(prefix) %>%
    summarise(across(where(is.numeric), mean, na.rm = TRUE))
  asv_avg <- as.data.frame(asv_avg)
  rownames(asv_avg) <- asv_avg$prefix
  asv_avg <- asv_avg[, -1]
  return(asv_avg)
}

asv_avg18 <- collapse_by_prefix(asv_table_DANF18)
asv_avg21 <- collapse_by_prefix(asv_table_DANF21)

# Convert to relative abundances
asv_avg18 <- sweep(asv_avg18, 1, rowSums(asv_avg18), FUN = "/")
asv_avg21 <- sweep(asv_avg21, 1, rowSums(asv_avg21), FUN = "/")

# ============================================================
# 5. Correlation of ASVs vs environmental stress (PCA axis 1)
# ============================================================

# Correlation of ASVs with env stress (PC1)
merged18 <- merge(pca_scores18, asv_avg18, by = "row.names", all = TRUE)

rownames(merged18) <- merged18$Row.names
merged18 <- merged18[, -1]
merged18$env_stress <- merged18$Dim.1
merged18 <- merged18[, !grepl("^Dim", names(merged18))]

cor_results18 <- rcorr(as.matrix(merged18), type = "spearman")
cor_matrix <- cor_results18$r
cor_table <- data.frame(
  ASV = colnames(cor_matrix)[-ncol(cor_matrix)],
  Spearman_corr = cor_matrix["env_stress", -ncol(cor_matrix)]
)
cor_table <- cor_table[!is.na(cor_table$Spearman_corr), ]


# Assign EG categories
cor_table <- cor_table %>%
  mutate(
    group = case_when(
      Spearman_corr >= -1 & Spearman_corr < -0.4 ~ "Sensitive species",
      Spearman_corr >= -0.4 & Spearman_corr <= 0.4 ~ "Indifferent species",
      Spearman_corr > 0.4 & Spearman_corr <= 0.5 ~ "Tolerant species",
      Spearman_corr > 0.5 & Spearman_corr <= 0.6 ~ "Second-order opportunistic species",
      Spearman_corr > 0.6 & Spearman_corr <= 1 ~ "Opportunistic species",
      TRUE ~ "Uncategorized"
    ),
    EG = case_when(
      Spearman_corr >= -1 & Spearman_corr < -0.4 ~ "EGI",
      Spearman_corr >= -0.4 & Spearman_corr <= 0.4 ~ "EGII",
      Spearman_corr > 0.4 & Spearman_corr <= 0.5 ~ "EGIII",
      Spearman_corr > 0.5 & Spearman_corr <= 0.6 ~ "EGIV",
      Spearman_corr > 0.6 & Spearman_corr <= 1 ~ "EGV",
      TRUE ~ "Uncategorized"
    )
  )

cor_table_summary <- cor_table %>%
  group_by(EG) %>%
  summarise(count = n()) %>%
  mutate(percentage = round(100 * count / sum(count), 6)) %>%
  arrange(desc(percentage))

print(cor_table_summary)

# ==========================================================
# 6. Compute fgAMBI per sample (DANF18 + DANF21)
# ==========================================================
compute_fgAMBI <- function(asv_avg, cor_table, platform_prefix) {
  # Attach EG to ASVs
  asv_EG <- data.frame(ASV = cor_table$ASV, EG = cor_table$EG)
  rownames(asv_EG) <- asv_EG$ASV
  asv_avg <- asv_avg[, colnames(asv_avg) %in% asv_EG$ASV]
  asv_avg_long <- as.data.frame(t(asv_avg))
  asv_avg_long$EG <- asv_EG[rownames(asv_avg_long), "EG"]
  long_table <- asv_avg_long %>%
    pivot_longer(cols = starts_with(platform_prefix),
                 names_to = "sample",
                 values_to = "value")
  sum_table <- long_table %>%
    group_by(EG, sample) %>%
    summarise(sum_value = sum(value, na.rm = TRUE), .groups = "drop")
  sum_table_wide <- sum_table %>%
    pivot_wider(names_from = EG, values_from = sum_value, values_fill = 0)
  ecological_groups <- c("EGI", "EGII", "EGIII", "EGIV", "EGV")
  for (group in ecological_groups) {
    if (!group %in% names(sum_table_wide)) sum_table_wide[[group]] <- 0
  }
  sum_table_wide <- sum_table_wide %>%
    mutate(fgAMBI = (EGI*0 + EGII*1.5 + EGIII*3 + EGIV*4.5 + EGV*6))
  return(sum_table_wide)
}

fgAMBI18 <- compute_fgAMBI(asv_avg18, cor_table, "D18")

fgAMBI21 <- compute_fgAMBI(asv_avg21, cor_table, "D21")


# ==========================================================
# 7. Correlation heatmaps for DANF18 and DANF21
# ==========================================================
heatmap_corr <- function(df) {
  cor_results <- rcorr(as.matrix(df), type = "spearman")
  r_matrix <- cor_results$r
  p_matrix <- cor_results$P
  get_upper_tri <- function(cormat) { cormat[upper.tri(cormat)] <- NA; return(cormat) }
  upper_r <- get_upper_tri(r_matrix)
  upper_p <- get_upper_tri(p_matrix)
  cor_df <- melt(upper_r, na.rm = TRUE)
  cor_df <- cor_df %>% filter(Var1 != Var2)
  p_df <- melt(upper_p, na.rm = TRUE)
  colnames(cor_df) <- c("Var1", "Var2", "correlation")
  colnames(p_df) <- c("var1", "var2", "p_value")
  cor_df$pair <- paste(cor_df$Var1, cor_df$Var2, sep = "_")
  p_df$pair <- paste(p_df$var1, p_df$var2, sep = "_")
  merged <- merge(cor_df, p_df, by.x = "pair", by.y = "pair", all = TRUE)
  merged$significance <- cut(merged$p_value,
                             breaks = c(-Inf, 0.001, 0.01, 0.05, Inf),
                             labels = c("***", "**", "*", ""),
                             right = FALSE)
  mycols <- rev(c("red2", "tomato2", "orange", "gold1", "forestgreen"))
  color_palette <- colorRampPalette(mycols)(100)
  p <- ggplot(merged, aes(Var1, Var2, fill = correlation)) +
    geom_tile(color = "white") +
    geom_text(aes(label = ifelse(significance != "",
                                 paste0(round(correlation, 2), "\n", significance),
                                 round(correlation, 2))), size = 3) +
    scale_fill_gradientn(colors = color_palette, limits = c(-0.5, 1), name = "rho") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 10, face = "bold", colour = "black"),
          axis.text.y = element_text(size = 10, face = "bold", colour = "black")) +
    coord_fixed()
  return(p)
}


# Subset variables for heatmaps
ambi18 <- merge(fgAMBI18, DANF18, by.x = "sample", by.y = "year_station", all = TRUE) %>%
  arrange(sample_name) %>%
  select(sample, fgAMBI, AMBI, nema_gAMBI, hill_eqs, Ba, Cr, Cu, Pb, Zn, THC) %>%
  drop_na() %>%
  distinct(sample, .keep_all = TRUE) %>%
  column_to_rownames("sample")

ambi21 <- merge(fgAMBI21, DANF21, by.x = "sample", by.y = "year_station", all = TRUE) %>%
  arrange(sample_name) %>%
  select(sample, fgAMBI, AMBI, nema_gAMBI, hill_eqs, Ba, Cr, Cu, Pb, Zn, THC, TOC, TOM, Sum.PAH) %>%
  drop_na() %>%
  distinct(sample, .keep_all = TRUE) %>%
  column_to_rownames("sample")

p_ambi18 <- heatmap_corr(ambi18)
p_ambi18

p_ambi21 <- heatmap_corr(ambi21)
p_ambi21


###############################################
# END.
###############################################



