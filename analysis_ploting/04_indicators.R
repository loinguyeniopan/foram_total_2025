############################
# Load required libraries
############################
library(FactoMineR)  
library(factoextra)  
library(ggplot2)     
library(cluster)     
library(dplyr)       
library(tibble)
library(labdsv)
library(metagenomeSeq)
library(vegan)

####################################################
# 1. Load ASV table & metadata, filter abundances
####################################################

asv_table <- read.csv("foram_final.csv", header = TRUE, row.names = 1)

# Filter: keep ASVs occurring in >1 sample and total >= 1000
df <- asv_table
df <- df[rowSums(df > 0) > 1, ]
df <- df[rowSums(df) >= 1000, ]
df <- df[, colSums(df) > 0]

metadata <- read.csv("total_metadata.csv", header = TRUE, row.names = 1)
metadata_id <- metadata[rownames(metadata) %in% colnames(df), ]


# Select relevant environmental variables
# Remove duplicate rows based on 'station', keeping the first occurrence
selected_env <- metadata_id %>%
  distinct(year_station, .keep_all = TRUE)

rownames(selected_env) <- sub("_[1-9]$", "", rownames(selected_env))
selected_env <- selected_env[,17:ncol(selected_env)]  # Select columns from 17 to the last column
selected_env <- selected_env[, colSums(is.na(selected_env)) == 0]
selected_env <- selected_env %>%
  select(Ba, THC, Zn, Cu)

# Apply log10(1 + x) transformation to all numeric columns
selected_env_log <- selected_env %>%
  mutate(across(where(is.numeric), ~ log10(1 + .)))

####################################################
# 2. Run PCA and define the class of impact
####################################################
# Run PCA
pca_result <- PCA(selected_env_log, scale.unit = TRUE, graph = FALSE)

fviz_pca_biplot(pca_result, 
                repel = TRUE, 
                col.var = "red", 
                col.ind = "blue") 

# Extract PCA coordinates for samples
pca_coords <- as.data.frame(pca_result$ind$coord)  # Get sample scores

# Determine optimal number of clusters
fviz_nbclust(pca_coords, kmeans, method = "wss") + 
  ggtitle("Elbow Method for Optimal Clusters")

# K-means clustering on first 2 PCs
set.seed(123)
kmeans_result <- kmeans(pca_coords[, 1:2], centers = 3, nstart = 25)

# Add cluster labels to PCA coordinates
pca_coords$cluster <- as.factor(kmeans_result$cluster)

head(pca_coords)

fviz_pca_ind(pca_result, 
             geom = c("point", "text"),  # Show both points and labels
             habillage = pca_coords$cluster,  # Color by impact level
             repel = TRUE,  # Avoid overlapping labels
             labelsize = 4) 


# Add cluster assignments
pca_coords$impact_level <- recode(pca_coords$cluster, 
                                  "1" = "Moderate Impact", 
                                  "3" = "Low Impact", 
                                  "2" = "High Impact")

fviz_pca_ind(pca_result, 
             geom = c("point", "text"),  # Show both points and labels
             habillage = pca_coords$impact_level,  # Color by impact level
             repel = TRUE,  # Avoid overlapping labels
             labelsize = 4,
             palette = c("Low Impact" = "#00AFBB", 
                         "Moderate Impact" = "#E7B800", 
                         "High Impact" = "#FC4E07")) 

# Merge pca_coords with metadata_id based on sampleID and year_station
pca_coords <- rownames_to_column(pca_coords, var = "sample_ID")
metadata_id <- rownames_to_column(metadata_id, var = "sampleID")
merged_data <- pca_coords %>%
  left_join(metadata_id, by = c("sample_ID" = "year_station"))

head(merged_data)

impact_table <- merged_data %>%
  select(sampleID, impact_level)

head(impact_table)

##########################################
# 2. CSS normalization and Split datasets
##########################################
ASV_read_count <- as.data.frame(df)
metaSeqObject <- newMRexperiment(ASV_read_count)
metaSeqObject_CSS <- cumNorm(metaSeqObject, p = cumNormStatFast(metaSeqObject))
com <- data.frame(MRcounts(metaSeqObject_CSS, norm = TRUE, log = FALSE))
m_com <- as.matrix(t(com))  

########################################
# Indicator Species Analysis (IndVal)
########################################

# Run Indicator Species Analysis (IndVal)
indval_results <- indval(m_com, impact_table$impact_level)
summary(indval_results)

# Extract IndVal statistics
indval_df <- data.frame(
  ASV = rownames(indval_results$indval),
  IndVal = indval_results$indval,  # Extract IndVal values
  p_value = indval_results$pval         # Extract p-values
)

head(indval_df)

# Filter based on p-value and max IndVal across groups
filtered_indval <- indval_df %>%
  filter(p_value < 0.05) %>%
  filter(pmax(IndVal.Moderate.Impact, IndVal.High.Impact, IndVal.Low.Impact) >= 0.25)
head(filtered_indval)

filtered_indval <- filtered_indval[, -ncol(filtered_indval)]


# Reorder columns explicitly
filtered_indval <- filtered_indval[, c("IndVal.Low.Impact", 
                                       "IndVal.Moderate.Impact", 
                                       "IndVal.High.Impact")]

# Reorder and rename columns in the desired order
colnames(filtered_indval) <- c("Low", "Moderate", "High")

head(filtered_indval)

library(pheatmap)

indval_matrix <- as.matrix(filtered_indval)

# Perform clustering
row_clust <- hclust(dist(indval_matrix))  # Cluster rows (ASVs)

# Generate the color palette
mycols <- rev(c("red4", "red2", "tomato2", "orange", "gold1", "forestgreen"))
color_palette <- colorRampPalette(mycols)(100)  # Generate a color palette with 100 colors

# Plot heatmap
pheatmap(indval_matrix, 
         cluster_rows = row_clust,  # Cluster rows
         border_color = NA,
         cluster_cols = F,       # Optionally, cluster columns
         scale = "none",            # Don't scale the data
         show_rownames = TRUE,      # Show ASV names
         show_colnames = TRUE,      # Show Impact Levels
         color = color_palette)     # Use the color palette


# add the taxonomic assignment

library(pheatmap)

# Perform hierarchical clustering on the 'IndVal_Value' matrix
# Convert the data to a matrix (optional if it's not already in matrix format)
# Set 'ASV' as row names and remove it as a column

filtered_indval <- read.csv("indval.csv", header = TRUE, row.names = 1)

rownames(filtered_indval) <- filtered_indval$ASV
filtered_indval <- filtered_indval[, -1]  # Remove the 'ASV' column

indval_matrix <- as.matrix(filtered_indval)

# Perform clustering
row_clust <- hclust(dist(indval_matrix))  # Cluster rows (ASVs)

# Generate the color palette
mycols <- rev(c("red4", "red2", "tomato2", "orange", "gold1", "forestgreen"))
color_palette <- colorRampPalette(mycols)(100)  # Generate a color palette with 100 colors

# Plot heatmap
pheatmap(indval_matrix, 
         cluster_rows = row_clust,  # Cluster rows
         border_color = NA,
         cluster_cols = F,       # Optionally, cluster columns
         scale = "none",            # Don't scale the data
         show_rownames = TRUE,      # Show ASV names
         show_colnames = TRUE,      # Show Impact Levels
         color = color_palette)     # Use the color palette





#################################
# END.
#################################







