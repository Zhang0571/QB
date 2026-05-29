# ============================================================================
# Network analysis of interest taxa: CLR transformation, group-specific networks,
# centrality metrics, and weighted composite centrality ranking.
# Input: abundance table (HC/CD/UC) and list of interest taxa.
# Output: node and edge tables with centrality measures for each group.
# ============================================================================

# ----------------------------- 0. Setup ------------------------------------
rm(list = ls())
# Set your working directory here
# setwd("/path/to/your/data")

library(readxl)
library(dplyr)
library(tidyr)
library(tibble)
library(Hmisc)
library(igraph)

# ----------------------------- 1. Parameters ------------------------------------
clr_pseudo <- 1e-6          # pseudo-count for CLR
cor_threshold <- 0.6        # Spearman correlation threshold
p_threshold <- 0.05         # raw p-value threshold (FDR corrected later)
module_top_n <- 7           # keep top N largest modules, rest as "Others"

# ----------------------------- 2. Read data ------------------------------------
# Abundance table: first column "group", second "SampleID", then taxa columns
abund_raw <- read_excel("abund_raw_data.xlsx")

# Extract group and sample info
group_info <- abund_raw[, c("group", "SampleID")]
colnames(group_info) <- c("Group", "Sample")

# Abundance matrix (samples as rows, taxa as columns)
abund <- abund_raw[, -c(1,2)]
abund <- as.data.frame(abund)
rownames(abund) <- group_info$Sample

cat("Sample groups:\n"); print(table(group_info$Group))

# Read interest taxa list
interest <- read_excel("interest_taxa.xlsx")
species_of_interest <- interest[[1]]   # first column contains species names

# Keep only taxa present in abundance table
exist_species <- intersect(species_of_interest, colnames(abund))
if (length(exist_species) == 0) stop("No interest taxa found in abundance table")
if (length(exist_species) < length(species_of_interest)) {
  cat("Warning: these taxa not found and will be ignored:\n",
      setdiff(species_of_interest, exist_species), "\n")
}
cat("Number of available interest taxa:", length(exist_species), "\n")

# ----------------------------- 3. CLR transformation ------------------------------------
abund_pseudo <- abund + clr_pseudo
geom_mean <- exp(rowMeans(log(abund_pseudo)))
abund_clr <- log(abund_pseudo / geom_mean)

clr_interest <- abund_clr[, exist_species, drop = FALSE]
cat("CLR transformed interest subtable dimension:", dim(clr_interest), "\n")
write.csv(clr_interest, "clr_interest_subtable.csv", row.names = TRUE)

# ----------------------------- 4. Group-wise network construction and centrality ------------------------------------
groups <- c("HC", "CD", "UC")
modularity_results <- data.frame()

for (gp in groups) {
  cat("\n========== Processing group:", gp, " ==========\n")
  
  samples <- group_info$Sample[group_info$Group == gp]
  if (length(samples) < 3) {
    cat("Less than 3 samples, skipped\n")
    next
  }
  
  clr_sub <- clr_interest[samples, , drop = FALSE]
  if (ncol(clr_sub) < 3) {
    cat("Less than 3 taxa, skipped\n")
    next
  }
  
  # Spearman correlation
  cor_res <- rcorr(as.matrix(clr_sub), type = "spearman")
  cor_mat <- cor_res$r
  p_mat <- cor_res$P
  
  # FDR correction (Benjamini-Hochberg)
  p_adj_mat <- matrix(p.adjust(as.vector(p_mat), method = "BH"),
                      nrow = nrow(p_mat), ncol = ncol(p_mat))
  rownames(p_adj_mat) <- rownames(cor_mat)
  colnames(p_adj_mat) <- colnames(cor_mat)
  
  # Adjacency matrix (undirected, no self-loops)
  adj_mat <- (abs(cor_mat) > cor_threshold) & (p_adj_mat < p_threshold)
  diag(adj_mat) <- FALSE
  g <- graph_from_adjacency_matrix(adj_mat, mode = "undirected", diag = FALSE)
  
  if (ecount(g) == 0) {
    cat("No significant edges, skipped\n")
    next
  }
  
  # Community detection (Louvain)
  set.seed(123)
  comm <- cluster_louvain(g)
  modularity_val <- modularity(comm)
  modularity_results <- rbind(modularity_results,
                              data.frame(group = gp, modularity = modularity_val))
  cat("Modularity:", round(modularity_val, 4), "\n")
  
  # Edge list with sign
  edge_list <- as_data_frame(g, what = "edges")
  edge_list$weight <- cor_mat[cbind(match(edge_list$from, rownames(cor_mat)),
                                    match(edge_list$to, colnames(cor_mat)))]
  edge_list$sign <- ifelse(edge_list$weight > 0, "positive", "negative")
  colnames(edge_list)[1:2] <- c("source", "target")
  write.csv(edge_list, paste0("edges_", gp, ".csv"), row.names = FALSE)
  
  # Node centrality (handling disconnected graphs)
  V(g)$degree <- degree(g)
  V(g)$betweenness <- betweenness(g, directed = FALSE, weights = NA)
  V(g)$closeness <- closeness(g, mode = "all", weights = NA, normalized = FALSE)
  
  # Eigenvector centrality (may fail for disconnected graphs)
  tryCatch({
    ec <- eigen_centrality(g, directed = FALSE)$vector
    V(g)$eigen_centrality <- ec
  }, warning = function(w) {
    V(g)$eigen_centrality <- NA
    cat("Warning: eigen_centrality may be inaccurate (disconnected graph)\n")
  }, error = function(e) {
    V(g)$eigen_centrality <- NA
  })
  
  V(g)$pagerank <- page_rank(g, directed = FALSE)$vector
  
  # Participation coefficient
  mod_membership <- membership(comm)
  part_coeff <- sapply(V(g)$name, function(v) {
    neigh <- neighbors(g, v)
    if (length(neigh) == 0) return(0)
    neigh_mods <- mod_membership[names(neigh)]
    tab <- table(neigh_mods)
    prop <- tab / sum(tab)
    1 - sum(prop^2)
  })
  V(g)$participation <- part_coeff
  
  # Node table
  node_names <- V(g)$name
  node_df <- data.frame(
    id = node_names,
    label = node_names,
    degree = V(g)$degree,
    betweenness = V(g)$betweenness,
    closeness = V(g)$closeness,
    eigen_centrality = V(g)$eigen_centrality,
    pagerank = V(g)$pagerank,
    participation = V(g)$participation,
    stringsAsFactors = FALSE
  )
  
  # Module assignment (keep top N largest modules, rest as "Others")
  module_raw <- membership(comm)
  module_size <- table(module_raw)
  module_rank <- sort(module_size, decreasing = TRUE)
  top_modules <- names(module_rank)[1:min(module_top_n, length(module_rank))]
  module_new <- ifelse(module_raw %in% top_modules, as.character(module_raw), "Others")
  module_final <- as.numeric(as.factor(module_new))
  node_df$module <- module_final
  
  # Mean abundance per taxon in this group
  raw_sub <- abund[samples, exist_species, drop = FALSE]
  mean_abund_group <- colMeans(raw_sub, na.rm = TRUE)
  node_df$abundance <- mean_abund_group[node_df$id]
  
  write.csv(node_df, paste0("nodes_", gp, ".csv"), row.names = FALSE)
  cat("Group", gp, "completed: nodes =", nrow(node_df), "edges =", ecount(g), "\n")
}

if (nrow(modularity_results) > 0) {
  write.csv(modularity_results, "modularity_summary.csv", row.names = FALSE)
}

cat("\n========== Network analysis completed ==========\n")

# ----------------------------- 5. Weighted composite centrality (including abundance) ------------------------------------
compute_weighted_composite_centrality <- function(node_df,
                                                   weights = c(degree = 0.2,
                                                               abundance = 0.2,
                                                               betweenness = 0.2,
                                                               eigen_centrality = 0.2,
                                                               pagerank = 0.2),
                                                   inf_to_zero = TRUE,
                                                   log_abundance = TRUE) {
  
  if (abs(sum(weights) - 1) > 1e-6) stop("Weights must sum to 1")
  
  df <- node_df
  if (!"abundance" %in% colnames(df)) stop("Data frame missing abundance column")
  
  # Handle infinite/NA values
  if (inf_to_zero) {
    df$closeness[is.infinite(df$closeness)] <- 0
  } else {
    df$closeness[is.infinite(df$closeness)] <- NA
  }
  df$eigen_centrality[is.na(df$eigen_centrality)] <- 0
  df$abundance[is.na(df$abundance)] <- 0
  for (col in names(weights)) {
    if (col != "abundance") {
      df[[col]][is.na(df[[col]])] <- 0
    }
  }
  
  # Optional log transformation of abundance
  if (log_abundance) {
    df$abundance <- log1p(df$abundance)
  }
  
  # Standardize each indicator to mean 0 and sd 1
  scaled_list <- list()
  for (col in names(weights)) {
    x <- df[[col]]
    if (sd(x) == 0) {
      scaled_list[[col]] <- rep(0, length(x))
    } else {
      scaled_list[[col]] <- (x - mean(x)) / sd(x)
    }
  }
  
  # Weighted sum
  scaled_mat <- do.call(cbind, scaled_list)
  df$weighted_composite_centrality <- as.numeric(scaled_mat %*% weights)
  
  return(df)
}

# Read previously generated node files
nodes_HC <- read.csv("nodes_HC.csv", stringsAsFactors = FALSE)
nodes_CD <- read.csv("nodes_CD.csv", stringsAsFactors = FALSE)
nodes_UC <- read.csv("nodes_UC.csv", stringsAsFactors = FALSE)

nodes_HC <- compute_weighted_composite_centrality(nodes_HC, log_abundance = TRUE)
nodes_HC <- nodes_HC[order(-nodes_HC$weighted_composite_centrality), ] 

nodes_CD <- compute_weighted_composite_centrality(nodes_CD, log_abundance = TRUE)
nodes_CD <- nodes_CD[order(-nodes_CD$weighted_composite_centrality), ] 

nodes_UC <- compute_weighted_composite_centrality(nodes_UC, log_abundance = TRUE)
nodes_UC <- nodes_UC[order(-nodes_UC$weighted_composite_centrality), ] 

# Top 10 per group
top10_HC <- nodes_HC[1:10, c("id", "abundance", "weighted_composite_centrality")]
print(top10_HC)

write.csv(nodes_HC, "nodes_HC_weighted_composite_centrality.csv", row.names = FALSE)
write.csv(nodes_CD, "nodes_CD_weighted_composite_centrality.csv", row.names = FALSE)
write.csv(nodes_UC, "nodes_UC_weighted_composite_centrality.csv", row.names = FALSE)

# ----------------------------- 6. Composite centrality differences between groups ------------------------------------
df_HC <- read.csv("nodes_HC_weighted_composite_centrality.csv", stringsAsFactors = FALSE)
df_UC <- read.csv("nodes_UC_weighted_composite_centrality.csv", stringsAsFactors = FALSE)
df_CD <- read.csv("nodes_CD_weighted_composite_centrality.csv", stringsAsFactors = FALSE)

hc <- df_HC[, c("id", "weighted_composite_centrality")]
uc <- df_UC[, c("id", "weighted_composite_centrality")]
cd <- df_CD[, c("id", "weighted_composite_centrality")]

combined <- full_join(hc, uc, by = "id", suffix = c("_HC", "_UC"))
combined <- full_join(combined, cd, by = "id")
colnames(combined)[colnames(combined) == "weighted_composite_centrality"] <- "weighted_composite_centrality_CD"

combined[is.na(combined)] <- 0

combined$diff_HC_UC <- combined$weighted_composite_centrality_HC - combined$weighted_composite_centrality_UC
combined$diff_HC_CD <- combined$weighted_composite_centrality_HC - combined$weighted_composite_centrality_CD

combined <- combined %>% arrange(desc(diff_HC_UC))

write.csv(combined, "diff_scores_HC_vs_UC_CD.csv", row.names = FALSE)

head(combined[, c("id", 
                  "weighted_composite_centrality_HC", 
                  "weighted_composite_centrality_UC", 
                  "weighted_composite_centrality_CD",
                  "diff_HC_UC", "diff_HC_CD")])
