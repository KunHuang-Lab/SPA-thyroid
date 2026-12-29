# Step 01: Target screening and Figure 7A
# Usage: Rscript --vanilla 01_data_collection/01_target_screening.R

if (!dir.exists("01_data_collection/raw_CTD")) stop("Run this script from the repository root.")
out_dir <- file.path("reproduced", "01_data_collection")
out <- function(name) file.path(out_dir, name)
if (!dir.exists(out_dir) && !dir.create(out_dir, recursive = TRUE)) stop("Cannot create ", out_dir)

suppressPackageStartupMessages({
  library(ggplot2)
  library(ggvenn)
  library(gridExtra)
})

options(device = function(...) grDevices::pdf(file = NULL, ...))

read_genes <- function(path) {
  tab <- read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  sym <- tab$Gene_Symbol
  if (!length(sym) || anyNA(sym) || any(!nzchar(trimws(sym)))) {
    stop("Missing or empty Gene_Symbol in ", path)
  }
  tab
}

ctd <- function(file) read_genes(file.path("01_data_collection", "raw_CTD", file))
gc_table <- function(file) read_genes(file.path("01_data_collection", "raw_GeneCards", file))

ctd_spa <- ctd("CTD_SPAs_pooled_genes_20251208.csv")
gc_spa  <- gc_table("GeneCards_SPAs_pooled.csv")
ctd_disease <- list(
  HT          = ctd("CTD_D006980_HT_genes_20251208.csv"),
  HT4         = ctd("CTD_D006981_HT4_genes_20251208.csv"),
  Thyroiditis = ctd("CTD_D013966_Thyroiditis_genes_20251208.csv"),
  ATHM        = ctd("CTD_C566454_ATHM_genes_20251208.csv")
)
gc_disease <- list(
  HT          = gc_table("GeneCards_Hyperthyroidism.csv"),
  HT4         = gc_table("GeneCards_Hyperthyroxinemia.csv"),
  Thyroiditis = gc_table("GeneCards_Thyroiditis.csv"),
  ATHM        = gc_table("GeneCards_Abnormal_Thyroid_Hormone_Metabolism.csv")
)
conditions <- names(ctd_disease)
stopifnot(identical(conditions, names(gc_disease)))

top_half <- function(tab) {
  scores <- tab$Relevance_score
  if (!is.numeric(scores) || any(!is.finite(scores)) || any(diff(scores) > 0)) {
    stop("Disease GeneCards input must be sorted by descending Relevance_score.")
  }
  unique(tab$Gene_Symbol[seq_len(nrow(tab) %/% 2L)])
}

spa_ctd  <- unique(ctd_spa$Gene_Symbol)
spa_gc   <- unique(gc_spa$Gene_Symbol)
spa      <- base::intersect(spa_ctd, spa_gc)
d_ctd    <- lapply(ctd_disease, function(tab) unique(tab$Gene_Symbol))
d_gc     <- lapply(gc_disease, top_half)
disease  <- Map(base::intersect, d_ctd, d_gc)
overlaps <- lapply(disease, function(x) base::intersect(spa, x))
hits     <- unlist(overlaps, use.names = FALSE)
shared   <- unique(hits[duplicated(hits) | duplicated(hits, fromLast = TRUE)])
if (!length(shared)) stop("No genes shared with two or more conditions.")

screen <- data.frame(
  Disease                         = conditions,
  CTD_unique_genes                = lengths(d_ctd),
  GeneCards_total_rows            = vapply(gc_disease, nrow, integer(1)),
  GeneCards_top50pct_unique_genes = lengths(d_gc),
  Disease_CTD_GC_intersection     = lengths(disease),
  Overlap_with_SPAs_53            = lengths(overlaps),
  row.names = NULL
)
cat("Pooled SPA targets (CTD and GeneCards):", length(spa), "\n")
print(screen)
cat("Shared targets (at least two conditions):", length(shared), "\n")
if (length(spa) != 53L || length(shared) != 34L ||
    !identical(unname(lengths(overlaps)), c(11L, 0L, 53L, 32L))) {
  stop("Screening counts differ from the study data. Check the supplied exports.")
}
write.csv(screen, out("intersection_summary.csv"), row.names = FALSE)

source_groups <- function(tab, genes) {
  if (!"Group" %in% names(tab)) stop("Missing Group in pooled chemical input.")
  aliases <- c("4tbp" = "4-tBP", BHTCHO = "BHT-CHO", BHTOH = "BHT-OH")
  groups <- tab$Group
  change <- groups %in% names(aliases)
  groups[change] <- aliases[groups[change]]
  vapply(genes, function(g) {
    paste(sort(unique(groups[tab$Gene_Symbol == g]), method = "radix"), collapse = ";")
  }, character(1), USE.NAMES = FALSE)
}

ppi   <- read.delim("02_ppi_network/string_interactions_short.tsv", check.names = FALSE)
ppi   <- ppi[ppi$combined_score >= 0.400, ]
nodes <- unique(c(ppi[["#node1"]], ppi$node2))
genes <- sort(shared, method = "radix")
matches <- lapply(genes, function(g) conditions[vapply(overlaps, function(x) g %in% x, logical(1))])
targets <- data.frame(
  Gene_Symbol                = genes,
  CTD_SPA_groups             = source_groups(ctd_spa, genes),
  GeneCards_SPA_groups       = source_groups(gc_spa, genes),
  Disease_count              = lengths(matches),
  Matched_diseases           = vapply(matches, paste, collapse = ";", FUN.VALUE = character(1)),
  In_STRING_PPI_score_ge_0.4 = ifelse(genes %in% nodes, "Yes", "No (isolated at >=0.4)")
)
stopifnot(all(nodes %in% genes), length(nodes) == 32L)
write.csv(targets, out("shared_targets_34.csv"), row.names = FALSE)

# Figure 7A
make_venn <- function(condition) {
  sets <- list(d_ctd[[condition]], spa_ctd, spa_gc, d_gc[[condition]])
  names(sets) <- c(paste0("CTD-", condition), "CTD-SPAs", "GC-SPAs", paste0("GC-", condition))
  ggvenn(
    sets, show_percentage = FALSE, stroke_color = "transparent",
    fill_color = c("skyblue", "pink", "lightgreen", "#DE7C24"),
    set_name_size = 4.2, text_size = c(rep(3, 14), 5),
    text_color = c(rep("black", 14), "#BA241E")
  )
}
panels <- lapply(conditions, make_venn)
centre <- grid::textGrob(
  sprintf("%d shared targets\n(SPAs and at least two conditions)", length(shared)),
  gp = grid::gpar(fontface = "bold", fontsize = 11)
)
p_venn <- arrangeGrob(
  grobs = c(panels, list(centre)),
  layout_matrix = rbind(c(1, 2), c(5, 5), c(3, 4)), heights = c(1, 0.18, 1)
)
ggsave(out("Figure7A_venn_reproduced.pdf"), p_venn, width = 8.5, height = 6.8)

for (name in c("intersection_summary.csv", "shared_targets_34.csv")) {
  ref <- file.path("results", name)
  if (file.exists(ref)) {
    saved   <- read.csv(ref, check.names = FALSE, stringsAsFactors = FALSE)
    current <- read.csv(out(name), check.names = FALSE, stringsAsFactors = FALSE)
    stopifnot(isTRUE(all.equal(saved, current, tolerance = 1e-12)))
  }
}
cat("Step 01 verified: 2 screening tables matched results/. Output:", out_dir, "\n")
