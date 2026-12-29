# Step 04: Verify MCODE modules (Figure 7F)
# Usage: Rscript --vanilla 04_mcode_analysis/04_verify_mcode.R

if (!dir.exists("04_mcode_analysis")) stop("Run this script from the repository root.")

edges <- read.delim("02_ppi_network/string_interactions_short.tsv", check.names = FALSE)
g     <- igraph::graph_from_data_frame(edges[c("#node1", "node2")], directed = FALSE)
nodes <- igraph::V(g)$name

meta <- jsonlite::read_json("04_mcode_analysis/MCODE_clusters_summary.json")
tab  <- read.csv("04_mcode_analysis/MCODE_node_table.csv", check.names = FALSE, stringsAsFactors = FALSE)
p    <- meta$parameters

methods <- c("MCC", "Degree", "EPC", "BottleNeck", "MNC")
hubs <- Reduce(intersect, lapply(methods, function(m) {
  read.csv(file.path("05_cytohubba_analysis", paste0("top10_", m, ".csv")),
           check.names = FALSE, stringsAsFactors = FALSE)$Name
}))

stopifnot(
  p$degreeCutoff == 2,
  p$nodeScoreCutoff == 0.02,
  p$kCore == 2,
  p$maxDepthFromStart == 100,
  isTRUE(p$haircut),
  identical(p$fluff, FALSE),
  identical(p$includeLoops, FALSE),
  p$scope == "NETWORK",
  nrow(tab) == 32L,
  setequal(tab$Gene_Symbol, nodes),
  length(meta$clusters) == 2L,
  sum(tab$MCODE_Cluster == "None") == meta$unclustered_count,
  meta$unclustered_count == 17L,
  all((tab$MCODE_Cluster == "None") == (tab$MCODE_Node_Status == "Unclustered"))
)

for (cluster in meta$clusters) {
  genes <- unlist(cluster$genes, use.names = FALSE)
  rows  <- tab[tab$MCODE_Cluster == cluster$name, ]
  subg  <- igraph::induced_subgraph(g, genes)
  score <- igraph::edge_density(subg) * igraph::vcount(subg)
  stopifnot(
    setequal(rows$Gene_Symbol, genes),
    nrow(rows) == cluster$node_count,
    identical(rows$Gene_Symbol[rows$MCODE_Node_Status == "Seed"], cluster$seed_gene),
    abs(score - cluster$score) < 1e-10
  )
  if (cluster$rank == 1) stopifnot(all(hubs %in% genes))
  cat(cluster$name, ":", length(genes), "genes, score", score, "seed", cluster$seed_gene, "\n")
}
cat("Step 04 verified: MCODE parameters, modules, seeds, and scores match Figure 7F.\n")
