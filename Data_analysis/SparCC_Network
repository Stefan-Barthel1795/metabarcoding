#if(!require(circlize)) BiocManager::install("circlize")
#library(circlize)
#BiocManager::install("phyloseq")
#library("phyloseq")
# install.packages("devtools")
# library(devtools)
#  BiocManager::install("SpiecEasi", force = TRUE)
# # if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
# # remotes::install_github("zdk123/pulsar",)
#install.packages("dplyr")

library(data.table)
library(stringr)
library(dplyr) 
library(SpiecEasi)
library(igraph)
library(Matrix)

path <- "/mnt/c/Users/PATH"


setwd(path)

RawTable <- as.data.frame(fread(file.path(path, "for_network_Litter_FUNGI_200.csv"), header = FALSE))
RawTable.t <- t(RawTable)
RawTable.t.mat <- as.matrix( RawTable.t[2:nrow(RawTable.t), 2:ncol(RawTable.t)] )
class(RawTable.t.mat) <- "numeric" # Forces numeric data type conversion
rownames(RawTable.t.mat) <- RawTable.t[2:nrow(RawTable.t),1]
colnames(RawTable.t.mat) <- RawTable.t[1,2:ncol(RawTable.t)]

sparcc_results <- sparcc(RawTable.t.mat)

# Extract the correlation matrix
sparcc_cor <- sparcc_results$Cor
colnames(sparcc_cor) <- colnames(RawTable.t.mat)
rownames(sparcc_cor) <- colnames(RawTable.t.mat)


# 1. Run the Bootstrap Permutations
# 'ncpus' enables parallel processing to speed up calculation.
# 'R' sets the number of permutations. 100 is standard for testing, 500+ is better for publication.
set.seed(42) # Ensures reproducibility
boot_results <- sparccboot(RawTable.t.mat, R = 100, ncpus = 10)


# 1. Run the p-value calculator on your boot object
# This extracts a list containing 'cors' and 'pvals'
outP <- pval.sparccboot(boot_results)
p_values_adj <- p.adjust(outP$pvals, method = "BH")

# 2. Set up an empty square matrix based on your number of taxa
n_taxa <- ncol(RawTable.t.mat)
taxa_names <- colnames(RawTable.t.mat)

p_matrix <- matrix(1, nrow = n_taxa, ncol = n_taxa)
colnames(p_matrix) <- taxa_names
rownames(p_matrix) <- taxa_names

# 3. Populate the upper triangle of the matrix with the calculated p-values
# SpiecEasi's bootstrap vectors strictly match upper-triangular indexing
p_matrix[upper.tri(p_matrix, diag = FALSE)] <- p_values_adj

# 4. Mirror it into the lower triangle to make it fully symmetrical
p_matrix[lower.tri(p_matrix)] <- t(p_matrix)[lower.tri(p_matrix)]

# set diagonal
diag(p_matrix) <- 0

# Clone the correlation matrix for filtering
sparcc_filtered <- sparcc_cor
colnames(sparcc_filtered) <- taxa_names
rownames(sparcc_filtered) <- taxa_names


# Rule 1: Wipe out anything that is NOT statistically significant (p-value >= 0.01)
sparcc_filtered[p_matrix >= 0.001] <- 0

# Rule 2: Wipe out weak correlations (e.g., between -0.7 and 0.7)
sparcc_filtered[abs(sparcc_filtered) < 0.6] <- 0

# export Sparcc
net.sparcc <- graph_from_adjacency_matrix(sparcc_filtered, mode="undirected", weighted=TRUE, diag=FALSE)
E(net.sparcc)$interaction_type <- ifelse(E(net.sparcc)$weight > 0, "positive", "negative")

write_graph(net.sparcc, file="spieceasi_network_sparcc.graphml", format="graphml")
write.csv(igraph::as_data_frame(net.sparcc, what="edges"), "network_edges_sparcc.csv", row.names=FALSE)
write.csv(data.frame(id = V(net.sparcc)$name), "network_nodes_sparcc.csv", row.names=FALSE)
write.csv(sparcc_cor, "network_corr.csv", row.names=TRUE)
