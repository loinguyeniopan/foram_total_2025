# Purpose: Calculate alpha diversity and CSS-normalized Bray-Curtis NMDS for the offshore-platform datasets.
# Inputs: foram_final.csv and total_metadata.csv.

# ============================
# Load libraries
# ============================

library(vegan)
library(tidyverse)
library(ggplot2)
library(ggpubr)
library(Hmisc)
library(ggrepel)
library(dplyr)
library(webr)
library(metagenomeSeq)
library(devtools)
library(gridExtra)

# Reproducible results across the script
set.seed(123) 


###################################
# 1. Load ASV table
###################################

asv_table <- read.csv("foram_final.csv", header = TRUE, row.names = 1)
df <- asv_table

# Transpose for sample-by-feature operations
com <- t(df)

metadata <- read.csv("total_metadata.csv", header = TRUE, row.names = 1)

# Subset metadata to samples present in com
metadata_id <- metadata[rownames(metadata) %in% rownames(com), , drop = FALSE]

# Find and keep only common rows and align them (use match, preserves order)
common_rows <- intersect(rownames(com), rownames(metadata_id))
com <- com[match(common_rows, rownames(com)), , drop = FALSE]
metadata_id <- metadata_id[match(common_rows, rownames(metadata_id)), , drop = FALSE]

# Collapse technical replicates for alpha-diversity calculations. The suffix
# _1, _2, etc. identifies technical replicates of one station-year sample.
collapse_replicates <- function(asv_table) {
  sample_group <- sub("_[0-9]+$", "", colnames(asv_table))
  as.data.frame(t(rowsum(t(asv_table), group = sample_group, reorder = FALSE)))
}

alpha_table <- collapse_replicates(df)
com_alpha <- t(alpha_table)

metadata_alpha <- metadata_id
metadata_alpha$sample_group <- sub("_[0-9]+$", "", rownames(metadata_alpha))
metadata_alpha <- metadata_alpha[!duplicated(metadata_alpha$sample_group), , drop = FALSE]
rownames(metadata_alpha) <- metadata_alpha$sample_group
metadata_alpha <- metadata_alpha[match(rownames(com_alpha), rownames(metadata_alpha)), , drop = FALSE]


###############################
# 2. Alpha diversity (rarefied)
##############################

N <- rowSums(com_alpha)
min_seq <- min(N, na.rm = TRUE)
min_seq


# rarify to smallest sample size
rarefied_table <- rrarefy(com_alpha, sample = min_seq)

# richness (species count) and Shannon index
richness <- specnumber(rarefied_table)
shannon <- diversity(rarefied_table, index = "shannon")

# Add to metadata (ensure lengths match)
metadata_alpha$richness <- richness[match(rownames(metadata_alpha), names(richness))]
metadata_alpha$shannon  <- shannon[match(rownames(metadata_alpha), names(shannon))]

# quick checks
head(metadata_alpha)

# Non-parametric tests
kruskal.test(richness ~ year_station, data = metadata_alpha)
kruskal.test(shannon ~ year_station, data = metadata_alpha)


##################################
# (Optional) Add a dummy row to metadata 
# (preserve column structure)
##################################
new_row <- metadata_alpha[1, , drop = FALSE]
new_row[,] <- NA                              
new_row$platform <- "DANF21"
new_row$station  <- "Z_RefSo"
rownames(new_row) <- "Z_RefSo"

metadata_alpha <- bind_rows(metadata_alpha, new_row)

# Ensure axis and platform are factors (useful for plotting)
metadata_alpha$axis <- as.factor(metadata_alpha$axis)
metadata_alpha$platform <- as.factor(metadata_alpha$platform)
metadata_alpha$station <- as.factor(metadata_alpha$station)


#######################################################
# 3. Alpha plots, faceted by platform
#######################################################

p_rich <- ggplot(metadata_alpha, aes(x = station, y = richness, color = axis)) +
  geom_boxplot(alpha = 0.9, outlier.shape = NA) +
  geom_jitter(position = position_jitter(width = 0.2, height = 0), size = 1.5, alpha = 0.6) +
  theme_light() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)) +
  labs(x = "Station (axis and distance)", y = "Normalized Richness", color = "Axis") +
  facet_wrap(~ platform, scales = "free_x", labeller = label_both, ncol = 1)

p_rich

p_shan <- ggplot(metadata_alpha, aes(x = station, y = shannon, color = axis)) +
  geom_boxplot(alpha = 0.9, outlier.shape = NA) +
  geom_jitter(position = position_jitter(width = 0.2, height = 0), size = 1.5, alpha = 0.6) +
  theme_light() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)) +
  labs(x = "Station (axis and distance)", y = "Shannon Diversity", color = "Axis") +
  facet_wrap(~ platform, scales = "free_x", labeller = label_both, ncol = 1)
p_shan



# Richness and shannon vs numeric distance_D (box/point)
p_rich_dist <- ggplot(metadata_alpha, aes(x = as.factor(distance_D), y = richness)) +
  geom_boxplot(alpha = 0.9, fill = "gray") +
  theme_light() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)) +
  labs(x = "Distance (m)", y = "Normalized Richness") +
  facet_wrap(~ platform, scales = "free_x", labeller = label_both, ncol = 1)

p_shan_dist <- ggplot(metadata_alpha, aes(x = as.factor(distance_D), y = shannon)) +
  geom_boxplot(alpha = 0.9, fill = "gray") +
  theme_light() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)) +
  labs(x = "Distance (m)", y = "Shannon Diversity") +
  facet_wrap(~ platform, scales = "free_x", labeller = label_both, ncol = 1)

p_rich_dist
p_shan_dist


#############################################
# 4. Beta diversity: CSS normalization + nMDS
#############################################
# Use ASV table (df) as input CSS
# Prepare ASV table for metagenomeSeq (samples as columns)
df <- as.data.frame(df)

# Convert ASV table into metagenomeSeq object
metaSeqObject <- newMRexperiment(df)

# CSS normalization (recommended pipeline)
metaSeqObject_CSS <- cumNorm(metaSeqObject, p = cumNormStatFast(metaSeqObject))

# Obtain normalized log-transformed counts directly (no write/read)
ASV_read_count_CSS <- data.frame(MRcounts(metaSeqObject_CSS, norm = TRUE, log = TRUE))

# Prepare matrix for vegan (samples x features) -> metaMDS expects sites x species
m_com <- as.matrix(t(ASV_read_count_CSS)) # rows = samples, cols = features

# Run nMDS
set.seed(123)
nmds <- metaMDS(m_com, autotransform = FALSE, distance = "bray")
nmds

# ANOSIM (ensure grouping variables are factors)
metadata_id <- metadata_id[rownames(metadata_id) != "Z_RefSo", ]

# Compare with year as group

anosim_year <- anosim(m_com, metadata_id$year, distance = "bray", permutations = 9999)
anosim_year

# Compare with station as group (combined both 2 years)
anosim_year_station <- anosim(m_com, metadata_id$year_station, distance = "bray", permutations = 9999)
anosim_year_station


# Select environmental variables by name rather than metadata column position.
environmental_variables <- c("Ba", "Cr", "Cu", "Pb", "Zn", "THC", "TOM", "TOC", "Sum PAH")
selected_env <- metadata_id[, intersect(environmental_variables, names(metadata_id)), drop = FALSE]
# remove columns with any NA (as envfit requires complete variables)
selected_env <- selected_env[, colSums(is.na(selected_env)) == 0, drop = FALSE]

envfit_result <- envfit(nmds, selected_env, permutations = 999, na.rm = TRUE)
envfit_result

# Extract NMDS scores and attach metadata columns
data.scores <- as.data.frame(scores(nmds, display = "sites"))
data.scores <- data.scores[match(rownames(metadata_id), rownames(data.scores)), , drop = FALSE]

data.scores$samples_names <- metadata_id$samples_names
data.scores$year <- metadata_id$year
data.scores$year <- as.factor(data.scores$year)

data.scores$axis <- metadata_id$axis
data.scores$distance_D <- metadata_id$distance_D
names(data.scores)[1:2] <- c("x", "y")

head(data.scores)


# round stress for annotation
stress_value <- round(nmds$stress, 5)

# Color scale: distance_D is numeric => use gradient
blue_colors <- c("#00bfff", "#1e90ff", "#0000ff", "#00008b", "#00008b", "#fa9500", "#eb6424")


p_nmds <- ggplot() +
          geom_point(data = data.scores, aes(x, y, color = distance_D, shape = year), size = 2) +
          labs(x = "NMDS1",
               y = "NMDS2",
               shape = "Sampling year",
               color = "Distance (m)") +
          scale_shape_manual(values=c(17, 19))+
          scale_color_manual(values = blue_colors) +
  theme(
    axis.text.y = element_text(colour = "black", size = 10, face = "bold"), 
    axis.text.x = element_text(colour = "black", face = "bold", size = 10), 
    legend.text = element_text(size = 10, colour = "black"), 
    legend.position = "right", 
    axis.title.y = element_text(face = "bold", size = 10), 
    axis.title.x = element_text(face = "bold", size = 10, colour = "black"), 
    legend.title = element_text(size = 10, colour = "black", face = "bold"), 
    panel.background = element_blank(), 
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 1.2),
    legend.key = element_blank()
  ) + 
  geom_text_repel(data = data.scores, aes(x, y, label = samples_names), size = 3) +
  annotate("text", x = 0.4, y = -0.7,
           label = paste("Stress =", stress_value), size = 4) 

p_nmds


# ==========================================================
# 4. Beta diversity for each year
# Split dataset by platform
# ==========================================================
DANF18 <- metadata_id[metadata_id$platform == "DANF18", ]
DANF21 <- metadata_id[metadata_id$platform == "DANF21", ]


asv_table_DANF18 <- df[, colnames(df) %in% rownames(DANF18)]
asv_table_DANF21 <- df[, colnames(df) %in% rownames(DANF21)]

# CSS normalization block
normalize_css <- function(asv_table) {
  metaSeqObject <- newMRexperiment(asv_table)
  metaSeqObject_CSS <- cumNorm(metaSeqObject, p = cumNormStatFast(metaSeqObject))
  asv_css <- data.frame(MRcounts(metaSeqObject_CSS, norm = TRUE, log = TRUE))
  return(asv_css)
}

# ==========================================================
# 5. DANF18 analysis
# ==========================================================
ASV_read_count_CSS18 <- normalize_css(asv_table_DANF18)
m_com18 <- as.matrix(t(ASV_read_count_CSS18))

# Ensure both objects have the same rownames and same order
common_18 <- intersect(rownames(m_com18), rownames(DANF18))


set.seed(123)
nmds18 <- metaMDS(m_com18, autotransform = FALSE, distance = "bray")

# Select environmental variables (numeric columns only to be safe)
selected_env18 <- DANF18[, sapply(DANF18, is.numeric), drop = FALSE]
selected_env18 <- selected_env18[, colSums(is.na(selected_env18)) == 0]

envfit18 <- envfit(nmds18, selected_env18, permutations = 999, na.rm = TRUE)
envfit18

# Extract NMDS scores
scores18 <- as.data.frame(scores(nmds18)$sites)
scores18 <- scores18[match(rownames(DANF18), rownames(scores18)), ]
scores18$samples_names <- DANF18$samples_names
scores18$year <- as.factor(DANF18$year)
scores18$axis <- DANF18$axis
scores18$distance_D <- DANF18$distance_D
names(scores18)[1:2] <- c("x", "y")

stress18 <- round(nmds18$stress, 5)

p1 <- ggplot(scores18, aes(x, y, color = distance_D, shape = axis)) +
  geom_point(size = 2) +
  labs(x = "NMDS1", y = "NMDS2", color = "Distance (m)", shape = "Axis") +
  scale_color_manual(values = blue_colors) +
  theme(
    axis.text = element_text(color = "black", size = 10, face = "bold"),
    axis.title = element_text(color = "black", size = 10, face = "bold"),
    legend.text = element_text(size = 10, colour = "black"),
    legend.title = element_text(size = 10, face = "bold", colour = "black"),
    panel.background = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1.2),
    legend.key = element_blank(),
    legend.position = "right"
  ) +
  annotate("text", x = 0.4, y = -0.7,
           label = paste("Stress =", stress18), size = 4)


p1 


# ==========================================================
# 6. DANF21 analysis
# ==========================================================
ASV_read_count_CSS21 <- normalize_css(asv_table_DANF21)
m_com21 <- as.matrix(t(ASV_read_count_CSS21))

set.seed(123)
nmds21 <- metaMDS(m_com21, autotransform = FALSE, distance = "bray")

selected_env21 <- DANF21[, sapply(DANF21, is.numeric), drop = FALSE]
selected_env21 <- selected_env21[, colSums(is.na(selected_env21)) == 0]

envfit21 <- envfit(nmds21, selected_env21, permutations = 999, na.rm = TRUE)
envfit21

scores21 <- as.data.frame(scores(nmds21)$sites)
scores21 <- scores21[match(rownames(DANF21), rownames(scores21)), ]
scores21$samples_names <- DANF21$samples_names
scores21$year <- as.factor(DANF21$year)
scores21$axis <- DANF21$axis
scores21$distance_D <- DANF21$distance_D
names(scores21)[1:2] <- c("x", "y")

stress21 <- round(nmds21$stress, 5)

p2 <- ggplot(scores21, aes(x, y, color = distance_D, shape = axis)) +
  geom_point(size = 2) +
  labs(x = "NMDS1", y = "NMDS2", color = "Distance (m)", shape = "Axis") +
  scale_color_manual(values = blue_colors) +
  theme(
    axis.text = element_text(color = "black", size = 10, face = "bold"),
    axis.title = element_text(color = "black", size = 10, face = "bold"),
    legend.text = element_text(size = 10,  colour = "black"),
    legend.title = element_text(size = 10, face = "bold", colour = "black"),
    panel.background = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1.2),
    legend.key = element_blank(),
    legend.position = "right"
  ) +
   annotate("text", x = 0.5, y = -0.5,
           label = paste("Stress =", stress21), size = 4)


p1
p2




# ==========================================================
# END
# ==========================================================
