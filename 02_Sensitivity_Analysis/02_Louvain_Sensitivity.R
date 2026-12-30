


# ===============================================================================
#### Sensitivity analysis of Louvain clustering
# Yaqi Huang, 2026
# ===============================================================================

library(igraph)
library(dplyr)
library(tidyr)

data_dir <- file.path("results", "louvain")
output_dir <- file.path("results", "sensitivity", "louvain")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

partial_cor <- readRDS(file.path(data_dir, "partial_cor.rds"))

params <- expand.grid(Threshold = c(0.005, 0.010, 0.015, 0.020),
                      Resolution = c(0.7, 0.8, 0.9, 1.0, 1.1))
params <- params %>%
  arrange(Threshold, Resolution)
params$Analysis <- paste0("Threshold_", params$Threshold, "_Resolution_", params$Resolution)
params$Analysis[params$Threshold == 0.010 & params$Resolution == 0.9] <- "Main"

run_louvain <- function(partial_cor,
                        phi_threshold,
                        resolution_para,
                        seed = 123) {
  disease_names <- colnames(partial_cor)
  
  Adj <- partial_cor
  Adj[!(partial_cor > phi_threshold)] <- 0
  diag(Adj) <- 0
  
  keep_node <- rowSums(Adj != 0) > 0
  isolated_nodes <- disease_names[!keep_node]
  Adj_final <- Adj[keep_node, keep_node, drop = FALSE]
  
  g <- graph_from_adjacency_matrix(Adj_final, mode = "undirected",
                                   weighted = TRUE, diag = FALSE)
  g <- simplify(g, remove.multiple = TRUE, remove.loops = TRUE)
  
  set.seed(seed)
  comm <- cluster_louvain(g, weights = E(g)$weight,
                          resolution = resolution_para)
  module <- as.integer(membership(comm))
  names(module) <- V(g)$name
  
  # Treat isolated diseases as singleton clusters when comparing partitions.
  module_all <- setNames(rep(NA_integer_, length(disease_names)), disease_names)
  module_all[names(module)] <- module
  if (length(isolated_nodes) > 0) {
    module_all[isolated_nodes] <-
      max(module) + seq_along(isolated_nodes)
  }
  module_all <- module_all[disease_names]
  
  module_size <- table(module)
  summary_df <- data.frame(
    Threshold = phi_threshold,
    Resolution = resolution_para,
    N_diseases = length(module_all),
    N_connected_nodes = vcount(g),
    N_isolated_nodes = length(isolated_nodes),
    N_edges = ecount(g),
    N_clusters = length(unique(module)),
    N_clusters_ge15 = sum(module_size >= 15),
    N_clusters_all = length(unique(module_all)),
    Modularity = modularity(comm)
  )
  
  return(list(
    summary = summary_df,
    module = module,
    module_all = module_all,
    module_size = module_size,
    isolated_nodes = isolated_nodes,
    graph = g,
    community = comm
  ))
}

res_list <- list()
for (i in seq_len(nrow(params))) {
  res_list[[params$Analysis[i]]] <- run_louvain(
    partial_cor = partial_cor,
    phi_threshold = params$Threshold[i],
    resolution_para = params$Resolution[i],
    seed = 123
  )
}

# Global agreement with the main partition
membership_main <- res_list[["Main"]]$module_all
result_list <- list()
for (i in seq_len(nrow(params))) {
  analysis_name <- params$Analysis[i]
  tmp <- res_list[[analysis_name]]
  membership_sensitivity <- tmp$module_all
  ARI <- igraph::compare(
    membership_main,
    membership_sensitivity,
    "adjusted.rand"
  )
  NMI <- igraph::compare(
    membership_main,
    membership_sensitivity,
    "nmi"
  )
  result_list[[i]] <- data.frame(
    Analysis = analysis_name,
    tmp$summary,
    ARI = ARI,
    NMI = NMI
  )
}

result_df <- bind_rows(result_list)

write.csv(result_df, file.path(output_dir, "Louvain_sensitivity_ARI_NMI.csv"), row.names = FALSE)
saveRDS(res_list, file.path(output_dir, "Louvain_sensitivity_res.rds"))

# Best Jaccard match for each main cluster with at least 15 diseases
main_size <- table(membership_main)
main_clusters <- as.integer(names(main_size[main_size >= 15]))

main_sets <- lapply(main_clusters, function(i) {
  names(membership_main)[membership_main == i]
})
names(main_sets) <- as.character(main_clusters)

jaccard_fun <- function(A, B) {
  length(intersect(A, B)) / length(union(A, B))
}

sensitivity_names <- setdiff(names(res_list), "Main")
jaccard_list <- list()

for (i in seq_along(sensitivity_names)) {
  analysis_name <- sensitivity_names[i]
  tmp <- res_list[[analysis_name]]
  membership_sens <- tmp$module_all
  
  sens_sets <- split(
    names(membership_sens),
    membership_sens
  )
  
  tmp_list <- list()
  for (j in seq_along(main_clusters)) {
    A <- main_sets[[j]]
    jaccard_values <- sapply(
      sens_sets,
      function(B) jaccard_fun(A, B)
    )
    best_index <- which.max(jaccard_values)
    best_cluster <- names(jaccard_values)[best_index]
    B <- sens_sets[[best_index]]
    
    tmp_list[[j]] <- data.frame(
      Analysis = analysis_name,
      Threshold = tmp$summary$Threshold,
      Resolution = tmp$summary$Resolution,
      Main_cluster = main_clusters[j],
      Main_size = length(A),
      Matched_cluster = as.integer(best_cluster),
      Matched_size = length(B),
      Intersection = length(intersect(A, B)),
      Union = length(union(A, B)),
      Jaccard = unname(max(jaccard_values)),
      stringsAsFactors = FALSE
    )
  }
  jaccard_list[[i]] <- bind_rows(tmp_list)
}

jaccard_df <- bind_rows(jaccard_list)
jaccard_df <- jaccard_df %>%
  arrange(Main_cluster, Threshold, Resolution)

jaccard_summary <- jaccard_df %>%
  group_by(Main_cluster, Main_size) %>%
  summarise(
    N = n(),
    Mean = mean(Jaccard),
    SD = sd(Jaccard),
    Median = median(Jaccard),
    Q1 = quantile(Jaccard, 0.25),
    Q3 = quantile(Jaccard, 0.75),
    Min = min(Jaccard),
    Max = max(Jaccard),
    N_ge_0.75 = sum(Jaccard >= 0.75),
    N_ge_0.85 = sum(Jaccard >= 0.85),
    N_equal_1 = sum(Jaccard == 1),
    .groups = "drop"
  ) %>%
  arrange(desc(Median), desc(Mean))

jaccard_wide <- jaccard_df %>%
  dplyr::select(Main_cluster, Analysis, Jaccard) %>%
  pivot_wider(
    names_from = Analysis,
    values_from = Jaccard
  ) %>%
  arrange(Main_cluster)

jaccard_matrix <- as.matrix(
  jaccard_wide[, -1]
)
rownames(jaccard_matrix) <- paste0(
  "Cluster_", jaccard_wide$Main_cluster
)

# Labels follow the original ranking by median and mean Jaccard similarity.
jaccard_summary[["Median Jaccard (IQR)"]] <- with(jaccard_summary,
                                                  sprintf("%.3f (%.3f-%.3f)", Median, Q1, Q3))
jaccard_summary$Range <- with(jaccard_summary, sprintf("%.3f-%.3f", Min, Max))
jaccard_summary$Cluster <- c(
  "Hepatobiliary-pancreatic cluster",
  "Dorsopathy cluster",
  "Soft tissue cluster",
  "Musculoskeletal joint cluster",
  "Psychiatric cluster",
  "Haematologic cluster",
  "Renal-urinary cluster",
  "Cardiovascular cluster",
  "Ophthalmic cluster",
  "Neurological cluster",
  "Metabolic cluster",
  "Respiratory cluster",
  "Neurodegenerative cluster",
  "Gastrointestinal cluster",
  "Vascular-dermatologic cluster"
)
jaccard_summary2 <- jaccard_summary[order(jaccard_summary$Main_size, decreasing = TRUE), ]

write.csv(jaccard_df, file.path(output_dir, "Louvain_Jaccard_detail.csv"), row.names = FALSE)
write.csv(jaccard_summary2, file.path(output_dir, "Louvain_Jaccard_summary.csv"), row.names = FALSE)
