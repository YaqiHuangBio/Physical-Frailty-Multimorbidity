
# ===============================================================================
# Network analysis for multimorbidity patterns
# Yaqi Huang, 2026
# ===============================================================================


library(igraph)

data_dir <- "data"
output_dir <- file.path("results", "louvain")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# Incident disease indicators, full cohort
dd_final <- readRDS(file.path(data_dir, "PF.Incident.disease.dat.rds"))
dd_final <- dd_final[, seq_len(ncol(dd_final) / 2), drop = FALSE]

X <- as.matrix(dd_final)
X[is.na(X)] <- 0
X[X > 0] <- 1
X <- apply(X, 2, as.numeric)
X <- as.matrix(X)

disease_names <- colnames(X)
N <- nrow(X)
m <- ncol(X)

cat("Total samples:", N, "\n")
cat("Total diseases:", m, "\n")

# Partial correlations
R <- cor(X)
R[is.na(R)] <- 0

precision_mat <- tryCatch(
  solve(R),
  error = function(e) {
    message("Correlation matrix is singular; using MASS::ginv() instead.")
    if (!requireNamespace("MASS", quietly = TRUE)) {
      stop("Please install MASS package: install.packages('MASS')")
    }
    MASS::ginv(R)
  }
)

partial_cor <- -precision_mat / sqrt(
  outer(diag(precision_mat), diag(precision_mat), "*")
)

diag(partial_cor) <- 0
partial_cor[is.na(partial_cor)] <- 0
partial_cor[is.infinite(partial_cor)] <- 0

colnames(partial_cor) <- disease_names
rownames(partial_cor) <- disease_names

# Pairwise P values
df <- N - m

r <- partial_cor
r[r >= 1] <- 0.999999
r[r <= -1] <- -0.999999

t_value <- r * sqrt(df / (1 - r^2))
p_value <- 2 * pt(-abs(t_value), df = df)

diag(p_value) <- NA

colnames(p_value) <- disease_names
rownames(p_value) <- disease_names

alpha <- 0.05
n_pairs <- m * (m - 1) / 2
p_cutoff <- alpha / n_pairs

cat("Number of disease pairs:", n_pairs, "\n")
cat("Bonferroni p cutoff:", p_cutoff, "\n")

# Retain positive partial correlations above 0.01
saveRDS(partial_cor, file.path(output_dir, "partial_cor.rds"))
phi_threshold <- 0.01
use_bonferroni <- FALSE
Adj <- partial_cor
Adj[partial_cor <= phi_threshold] <- 0
if (use_bonferroni) Adj[p_value >= p_cutoff & !is.na(p_value)] <- 0
diag(Adj) <- 0

# remove isolated nodes
keep_node <- rowSums(Adj != 0) > 0
Adj_final <- Adj[keep_node, keep_node, drop = FALSE]

cat("Final network nodes:", nrow(Adj_final), "\n")
cat("Final network edges:", sum(Adj_final[upper.tri(Adj_final)] > 0), "\n")

g <- graph_from_adjacency_matrix(
  Adj_final,
  mode = "undirected",
  weighted = TRUE,
  diag = FALSE
)

g <- simplify(g, remove.multiple = TRUE, remove.loops = TRUE)

# Louvain clustering
set.seed(123)

resolution_para <- 0.9
comm <- cluster_louvain(
  g,
  weights = E(g)$weight, resolution = resolution_para
)

module <- membership(comm)
names(module) <- V(g)$name

module_df <- data.frame(
  disease = names(module),
  module = as.integer(module),
  degree = degree(g),
  weighted_degree = strength(g, weights = E(g)$weight),
  pagerank = page_rank(g, weights = E(g)$weight)$vector,
  eigenvector = eigen_centrality(g, weights = E(g)$weight)$vector,
  stringsAsFactors = FALSE
)

module_df <- module_df[order(module_df$module, -module_df$weighted_degree), ]
table(module_df$module)

edge_df <- igraph::as_data_frame(g, what = "edges")
colnames(edge_df) <- c("disease1", "disease2", "partial_correlation")

module_summary <- aggregate(
  disease ~ module,
  data = module_df,
  FUN = function(x) paste(x, collapse = "; ")
)

module_size <- as.data.frame(table(module_df$module))
colnames(module_size) <- c("module", "n_diseases")
module_size$module <- as.integer(as.character(module_size$module))

module_summary <- merge(module_size, module_summary, by = "module")
module_summary <- module_summary[order(module_summary$module), ]

modularity_q <- modularity(comm)

cat("Louvain modules:", length(unique(module)), "\n")
cat("Modularity Q:", modularity_q, "\n")

# Network results
res <- list(
  graph = g,
  community = comm,
  module = module,
  module_df = module_df,
  module_summary = module_summary,
  edge_df = edge_df,
  adjacency_matrix = Adj_final,
  partial_cor_matrix = partial_cor,
  p_value_matrix = p_value,
  cutoff = list(
    phi_threshold = phi_threshold,
    use_bonferroni = use_bonferroni,
    p_cutoff = p_cutoff,
    resolution = resolution_para
  ),
  modularity = modularity_q
)

root <- read.csv(file.path(data_dir, "PF.Table.Incident.Prevalent.disease.dat.csv"))
root2 <- root[match(module_df$disease, root$Disease_code), ]
module_df$Root <- root2$Root
module_df$Chapter <- root2$Chapter

write.csv(module_df, file.path(output_dir, "Louvain_all_partial_0.9.csv"))
saveRDS(res, file.path(output_dir, "Louvain_partial_res.rds"))
