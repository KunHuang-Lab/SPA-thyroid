# Step 02: Verify STRING PPI network (Figure 7D)
# Usage: Rscript --vanilla 02_ppi_network/02_verify_ppi_network.R

if (!dir.exists("02_ppi_network")) stop("Run this script from the repository root.")

key <- function(a, b) {
  ids <- sort(unique(c(a, b)), method = "radix")
  forward <- match(a, ids) < match(b, ids)
  paste(ifelse(forward, a, b), ifelse(forward, b, a), sep = "|")
}

edges     <- read.delim("02_ppi_network/string_interactions_short.tsv", check.names = FALSE)
sif       <- read.delim("02_ppi_network/string_interactions_short.sif", header = FALSE)
endpoints <- edges[c("#node1", "node2")]
edge_id   <- key(endpoints[[1]], endpoints[[2]])

stopifnot(
  nrow(edges) == 201L,
  all(edges$combined_score >= 0.400),
  all(edges$combined_score <= 1),
  !anyDuplicated(edge_id),
  all(sif$V2 == "interacts with"),
  identical(sort(edge_id), sort(key(sif$V1, sif$V3)))
)

g       <- igraph::graph_from_data_frame(endpoints, directed = FALSE)
nodes   <- igraph::V(g)$name
targets <- read.csv("results/shared_targets_34.csv", check.names = FALSE, stringsAsFactors = FALSE)
in_net  <- targets$In_STRING_PPI_score_ge_0.4 == "Yes"

stopifnot(
  igraph::is_simple(g),
  igraph::is_connected(g),
  length(nodes) == 32L,
  nrow(targets) == 34L,
  !anyDuplicated(targets$Gene_Symbol),
  setequal(targets$Gene_Symbol[in_net], nodes),
  setequal(targets$Gene_Symbol[!in_net], c("GSTT1", "LPO"))
)
cat("Step 02 verified: STRING PPI has 32 connected nodes and 201 edges (isolates: GSTT1, LPO).\n")
