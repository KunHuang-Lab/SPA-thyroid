# Step 05: Verify cytoHubba rankings and Table S9 (Figure 7E)
# Usage: Rscript --vanilla 05_cytohubba_analysis/05_verify_cytohubba.R

if (!dir.exists("05_cytohubba_analysis")) stop("Run this script from the repository root.")

edges <- read.delim("02_ppi_network/string_interactions_short.tsv", check.names = FALSE)
g     <- igraph::graph_from_data_frame(edges[c("#node1", "node2")], directed = FALSE)
nodes <- igraph::V(g)$name

methods <- c("MCC", "Degree", "EPC", "BottleNeck", "MNC")
top <- setNames(lapply(methods, function(method) {
  tab <- read.csv(file.path("05_cytohubba_analysis", paste0("top10_", method, ".csv")),
                  check.names = FALSE, stringsAsFactors = FALSE)
  stopifnot(
    identical(names(tab), c("Rank", "Name", "Score")),
    nrow(tab) == 10L,
    !anyDuplicated(tab$Name),
    all(tab$Name %in% nodes),
    all(is.finite(tab$Score)),
    all(diff(tab$Score) <= 0),
    all(tab$Rank == rank(-tab$Score, ties.method = "min"))
  )
  tab
}), methods)

cliques <- igraph::max_cliques(g)
mcc <- setNames(numeric(length(nodes)), nodes)
for (clique in cliques) {
  members <- igraph::as_ids(clique)
  mcc[members] <- mcc[members] + factorial(length(members) - 1L)
}
mnc <- vapply(nodes, function(node) {
  neighbours <- igraph::neighbors(g, node)
  subgraph   <- igraph::induced_subgraph(g, neighbours)
  max(igraph::components(subgraph)$csize)
}, numeric(1))

computed <- list(MCC = mcc, Degree = igraph::degree(g), MNC = mnc)
for (method in names(computed)) {
  scores <- computed[[method]]
  tab    <- top[[method]]
  stopifnot(
    all(tab$Score == scores[tab$Name]),
    all(tab$Rank == rank(-scores, ties.method = "min")[tab$Name]),
    all(tab$Score == sort(scores, decreasing = TRUE)[seq_len(10)])
  )
}

s9   <- as.data.frame(lapply(top, function(x) x$Name))
hubs <- Reduce(intersect, s9)
stopifnot(setequal(hubs, c("TP53", "IL6", "JUN", "NFE2L2", "TNF")))

cat("Table S9 (archived row order):\n")
print(s9)
cat("Step 05 verified: MCC, Degree, and MNC recalculated; EPC and BottleNeck checked.\n")
cat("Five-way intersection (alphabetical):", paste(sort(hubs), collapse = ", "), "\n")
