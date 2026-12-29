# Step 03: Verify Cytoscape session (.cys)
# Usage: Rscript --vanilla 03_network_analysis/03_verify_cytoscape_session.R

if (!dir.exists("03_network_analysis")) stop("Run this script from the repository root.")

key <- function(a, b) {
  ids <- sort(unique(c(a, b)), method = "radix")
  forward <- match(a, ids) < match(b, ids)
  paste(ifelse(forward, a, b), ifelse(forward, b, a), sep = "|")
}

edges   <- read.delim("02_ppi_network/string_interactions_short.tsv", check.names = FALSE)
edge_id <- key(edges[["#node1"]], edges$node2)
tab     <- read.csv("04_mcode_analysis/MCODE_node_table.csv", check.names = FALSE, stringsAsFactors = FALSE)

session <- "03_network_analysis/SPA_thyroid_STRING_MCODE.cys"
entries <- unzip(session, list = TRUE)
members <- entries$Name

cytable <- function(prefix) {
  entry <- members[startsWith(basename(members), prefix)]
  stopifnot(length(entry) == 1L)
  stream <- unz(session, entry, open = "rb")
  on.exit(close(stream))
  raw_data <- readBin(stream, "raw", n = entries$Length[match(entry, members)])
  lines <- strsplit(rawToChar(raw_data), "\r?\n")[[1]]
  read.csv(text = paste(lines[c(2L, 6:length(lines))], collapse = "\n"),
           check.names = FALSE, stringsAsFactors = FALSE, na.strings = "")
}

ce <- cytable("SHARED_ATTRS-org.cytoscape.model.CyEdge-")
cn <- cytable("LOCAL_ATTRS-org.cytoscape.model.CyNode-string_interactions_short.tsv+")
cy_id <- key(ce$source, ce$target)

stopifnot(
  nrow(ce) == nrow(edges),
  setequal(cy_id, edge_id),
  all(ce$combined_score[match(edge_id, cy_id)] == edges$combined_score),
  nrow(cn) == nrow(tab),
  setequal(cn$name, tab$Gene_Symbol)
)

cn <- cn[match(tab$Gene_Symbol, cn$name), ]
labels <- cn[["MCODE::Clusters (1)"]]
labels[is.na(labels)] <- "None"

stopifnot(
  identical(labels, tab$MCODE_Cluster),
  identical(cn[["MCODE::Node Status (1)"]], tab$MCODE_Node_Status),
  isTRUE(all.equal(cn[["MCODE::Score (1)"]], tab$MCODE_Score, tolerance = 1e-12))
)
cat("Step 03 verified: Cytoscape session agrees with STRING edges and MCODE node table.\n")
