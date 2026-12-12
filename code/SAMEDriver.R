library(data.table)
library(igraph)
library(ggplot2)
library(e1071)

####Step 1: Data loading and preprocessing.

load('.../brca_G_mut.rda')
load('.../new_InfluenceGraph.Rdata')
patMutMatrix <- brca_G_mut

rownames(patMutMatrix) <- sapply(rownames(patMutMatrix), function(x){
  paste(strsplit(x,"-")[[1]][1:3], collapse="-")
})
colnames(patMutMatrix) <- toupper(gsub("[-_\\s]","",colnames(patMutMatrix)))
compartment <- read.csv('.../Gen_compartment_together.csv')

lambda <- 0.5
epsilon <- 1e-10
damping <- 0.85
alpha_min <- 0.55
beta_min  <- 0.3

####Step 2: Calculation of mutation entropy.

compute_self_entropy <- function(gene_i, patMatrix, epsilon=1e-10){
  xi <- patMatrix[,gene_i]
  q <- (xi + epsilon) / sum(xi + epsilon)
  S <- -sum(q * log(q))
  return(S)
}

compute_ME_entropy <- function(gene_i, neighbor_genes, patMatrix, lambda=0.5){
  xi <- patMatrix[, gene_i]
  ME_total <- 0
  for(g in neighbor_genes){
    xj <- patMatrix[, g]
    n10 <- sum(xi == 1 & xj == 0)
    n01 <- sum(xi == 0 & xj == 1)
    n11 <- sum(xi == 1 & xj == 1)
    
    denom <- n10 + n01 + n11 + 3
    p10 <- (n10 + 1) / denom
    p01 <- (n01 + 1) / denom
    p11 <- (n11 + 1) / denom
    
    ME <- -p10 * log(p10) - p01 * log(p01) + lambda * p11 * log(p11)
    ME_total <- ME_total + ME
  }
  return(ME_total)
}

common_genes <- intersect(colnames(patMutMatrix), rownames(influenceGraph))
if(length(common_genes) == 0) stop("No Common Genes！")

total_graph <- influenceGraph[common_genes, common_genes]
patMatrix <- patMutMatrix[, common_genes]

####Step 3: Construction of mutation subnetworks.

com <- unique(compartment[, 2])
group <- list()

for(i in 1:length(com)){
  com_i <- toupper(gsub("[-_\\s]", "", compartment[compartment[, 2] == com[i], 1]))
  group_i <- intersect(colnames(total_graph), com_i)
  if(length(group_i) > 0){
    group[[i]] <- data.frame(
      Gene = group_i,
      compartment = as.character(com[i]),
      stringsAsFactors = FALSE
    )
  }
}

com_i <- colnames(total_graph)[!colnames(total_graph) %in% toupper(gsub("[-_\\s]", "", compartment[, 1]))]
if(length(com_i) > 0){
  group[[length(group) + 1]] <- data.frame(
    Gene = com_i,
    compartment = "notcompartment",
    stringsAsFactors = FALSE
  )
}

group <- group[!sapply(group, is.null)]

g_igraph_all <- graph_from_adjacency_matrix(total_graph, mode = "undirected")
pr_global <- page_rank(g_igraph_all, damping = damping)$vector
pr_global <- pr_global / max(pr_global)

####Step 4: Adaptive weighting and local smoothing.

all_entropy_list <- list()
for(j in 1:length(group)){
  sub_genes <- group[[j]]$Gene
  sub_group <- total_graph[sub_genes, sub_genes]
  N <- length(sub_genes)
  
  g_igraph_sub <- graph_from_adjacency_matrix(sub_group, mode = "undirected")
  
  Si_vec <- sapply(sub_genes, function(g) compute_self_entropy(g, patMatrix, epsilon))
  ME_vec <- sapply(sub_genes, function(g){
    neighbors <- sub_genes[which(sub_group[g, ] != 0)]
    if(length(neighbors) == 0) return(epsilon)
    compute_ME_entropy(g, neighbors, patMatrix) / max(1, length(neighbors))
  })
  
  if(sd(ME_vec) > 0){
    ME_vec <- (ME_vec - mean(ME_vec)) / sd(ME_vec)
  } else {
    ME_vec <- ME_vec - mean(ME_vec)
  }
  
  beta_ada <- median(ME_vec) / (median(Si_vec) + median(ME_vec))
  beta_adapt <- min(max(beta_ada, beta_min), 0.8)
  alpha_adapt <- max(1 - beta_adapt, alpha_min)
  
  Ei <- numeric(N)
  for(k in 1:N){
    g <- sub_genes[k]
    neighbors <- sub_genes[which(sub_group[g, ] != 0)]
    Si <- Si_vec[k]
    ME_sum <- ME_vec[k]
    
    if(length(neighbors) == 0){
      neighbors_local <- setdiff(sub_genes, g)  
      if(length(neighbors_local) > 0){
        ME_sum <- sum(ME_vec[neighbors_local] * pr_global[neighbors_local]) / sum(pr_global[neighbors_local])
      } else {
        ME_sum <- mean(ME_vec)
      }
    }
    
    Hi_new <- alpha_adapt * Si + beta_adapt * ME_sum
    Ei[k] <- Hi_new * pr_global[g]
  }
  
  group[[j]]$entrophy <- Ei
  all_entropy_list[[j]] <- group[[j]]
}

####Step 5: Gene scoring and prioritization.

finalresult1 <- do.call(rbind, all_entropy_list)

gene_unique <- unique(finalresult1$Gene)
total_gene <- data.frame(gene = gene_unique, G_v = 0, stringsAsFactors = FALSE)

for(i in 1:length(gene_unique)){
  g <- gene_unique[i]
  rows <- finalresult1[finalresult1$Gene == g, ]
  total_gene$G_v[i] <- sum(rows$entrophy * pr_global[rows$Gene]) / sum(pr_global[rows$Gene])
}

final_total_gene1 <- total_gene[order(total_gene$G_v, decreasing = TRUE), ]