# Step 06: GO and KEGG enrichment (Figures 7B-C)
# Usage: Rscript --vanilla 06_enrichment_analysis/06_go_kegg_enrichment.R [--offline]

args <- commandArgs(trailingOnly = TRUE)
if (length(args) && !identical(args, "--offline")) stop("Only --offline is supported.")
offline <- identical(args, "--offline")
mode    <- if (offline) "offline" else "live"
out_dir <- file.path("reproduced", paste0("06_enrichment_", mode))
out     <- function(name) file.path(out_dir, name)
if (!dir.exists("01_data_collection/raw_CTD")) stop("Run this script from the repository root.")
if (!dir.exists(out_dir) && !dir.create(out_dir, recursive = TRUE)) stop("Cannot create ", out_dir)

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(clusterProfiler)
  library(enrichplot)
  library(org.Hs.eg.db)
  library(AnnotationDbi)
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

ctd      <- function(file) read_genes(file.path("01_data_collection", "raw_CTD", file))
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

top_half <- function(tab) {
  scores <- tab$Relevance_score
  if (!is.numeric(scores) || any(!is.finite(scores)) || any(diff(scores) > 0)) {
    stop("Disease GeneCards input must be sorted by descending Relevance_score.")
  }
  unique(tab$Gene_Symbol[seq_len(nrow(tab) %/% 2L)])
}

spa      <- base::intersect(unique(ctd_spa$Gene_Symbol), unique(gc_spa$Gene_Symbol))
disease  <- Map(base::intersect,
                lapply(ctd_disease, function(tab) unique(tab$Gene_Symbol)),
                lapply(gc_disease, top_half))
overlaps <- lapply(disease, function(x) base::intersect(spa, x))
hits     <- unlist(overlaps, use.names = FALSE)
shared   <- unique(hits[duplicated(hits) | duplicated(hits, fromLast = TRUE)])

# GO enrichment (Figure 7B)
set.seed(1)
to_entrez_clean <- function(symbol_vec) {
  df <- bitr(unique(symbol_vec), fromType = "SYMBOL", toType = "ENTREZID",
             OrgDb = org.Hs.eg.db)
  unique(df$ENTREZID)
}

ctd_all         <- unique(c(spa, unlist(disease, use.names = FALSE)))
universe_entrez <- to_entrez_clean(ctd_all)
gene_entrez     <- to_entrez_clean(shared)
cat("Candidate universe:", length(ctd_all), "symbols,", length(universe_entrez), "Entrez IDs\n")
cat("Shared targets mapped to", length(gene_entrez), "Entrez IDs\n")
if (length(gene_entrez) != 34L || length(universe_entrez) != 14034L) {
  stop("Mapping differs from the study universe. Check the org.Hs.eg.db version.")
}

run_enrichGO <- function(ont_name) {
  enrichGO(
    gene          = gene_entrez,
    universe      = universe_entrez,
    OrgDb         = org.Hs.eg.db,
    keyType       = "ENTREZID",
    ont           = ont_name,
    pAdjustMethod = "BH",
    pvalueCutoff  = 0.05,
    qvalueCutoff  = 0.2,
    readable      = TRUE
  )
}

ego_BP <- run_enrichGO("BP")
ego_CC <- run_enrichGO("CC")
ego_MF <- run_enrichGO("MF")

cat("Significant GO terms - BP:", nrow(as.data.frame(ego_BP)),
    "CC:", nrow(as.data.frame(ego_CC)),
    "MF:", nrow(as.data.frame(ego_MF)), "\n")

write.csv(as.data.frame(ego_BP), out("GO_BP_clusterProfiler.csv"), row.names = FALSE)
write.csv(as.data.frame(ego_CC), out("GO_CC_clusterProfiler.csv"), row.names = FALSE)
write.csv(as.data.frame(ego_MF), out("GO_MF_clusterProfiler.csv"), row.names = FALSE)

cap_first <- function(x) {
  x <- trimws(as.character(x))
  ifelse(nchar(x) == 0, x, paste0(toupper(substr(x, 1, 1)), substr(x, 2, nchar(x))))
}

parse_gene_ratio <- function(x) {
  sapply(x, function(xx) {
    sp <- strsplit(xx, "/", fixed = TRUE)[[1]]
    as.numeric(sp[1]) / as.numeric(sp[2])
  })
}

get_top_terms_plotdf <- function(ego, ont_label, n = 10) {
  if (is.null(ego) || length(ego) == 0) return(data.frame())
  df <- as.data.frame(ego)
  if (is.null(df) || nrow(df) == 0) return(data.frame())
  df <- df[order(df$p.adjust, df$pvalue), ]
  df <- df[seq_len(min(n, nrow(df))), , drop = FALSE]
  data.frame(
    Category     = ont_label,
    ID           = df$ID,
    Description  = cap_first(df$Description),
    GeneRatio    = parse_gene_ratio(df$GeneRatio),
    Count        = df$Count,
    p.adjust     = df$p.adjust,
    negLog10Padj = -log10(df$p.adjust),
    geneID       = if ("geneID" %in% names(df)) df$geneID else "",
    stringsAsFactors = FALSE
  )
}

plot_df <- rbind(
  get_top_terms_plotdf(ego_BP, "BP", 10),
  get_top_terms_plotdf(ego_CC, "CC", 10),
  get_top_terms_plotdf(ego_MF, "MF", 10)
)
if (nrow(plot_df) == 0) stop("No significant GO terms returned.")
write.csv(plot_df, out("GO_BP_CC_MF_top10_combined.csv"), row.names = FALSE)

plot_df <- plot_df[order(plot_df$Category, plot_df$p.adjust), ]
plot_df$Term <- factor(plot_df$Description, levels = rev(unique(plot_df$Description)))
x_left_dot <- -0.02 * max(plot_df$negLog10Padj, na.rm = TRUE)

p_go <- ggplot(plot_df, aes(y = Term)) +
  geom_col(aes(x = negLog10Padj, fill = Category), width = 0.56, alpha = 0.6) +
  geom_point(aes(x = x_left_dot, size = GeneRatio, color = Category), alpha = 0.6) +
  geom_text(aes(x = 0.01 * max(negLog10Padj, na.rm = TRUE), label = Description),
            hjust = 0, vjust = 0.5, size = 5.5) +
  coord_cartesian(xlim = c(x_left_dot * 0.5, max(plot_df$negLog10Padj) * 1.05),
                  clip = "off") +
  labs(x = expression(-log[10]~"(P.adjust)"), y = NULL,
       fill = "Category", color = "Category", size = "GeneRatio") +
  theme_bw() +
  theme(
    panel.grid   = element_blank(),
    axis.text.y  = element_blank(),
    axis.text.x  = element_text(size = 15),
    axis.title.x = element_text(size = 20),
    axis.ticks.y = element_blank(),
    plot.margin  = margin(10, 40, 10, 25)
  ) +
  scale_fill_manual(values = c(BP = "#2475AF", CC = "#EBBB80", MF = "#FF6A6A")) +
  scale_color_manual(guide = "none", values = c(BP = "#2475AF", CC = "#EBBB80", MF = "#FF6A6A")) +
  scale_size(range = c(4, 10))

ggsave(out("Figure7B_GO_top10_reproduced.pdf"), p_go, width = 11, height = 10)

# KEGG enrichment (Figure 7C)
kegg_name <- "KEGG_clusterProfiler.csv"
if (offline) {
  message("Offline mode: reusing archived KEGG results without a live KEGG test.")
  kegg_path   <- file.path("results", kegg_name)
  source_info <- "KEGG: archived enrichment table (offline, no new KEGG test)"
} else {
  options(timeout = max(180, getOption("timeout")))
  source_info <- paste("KEGG: live REST request started", format(Sys.time(), tz = "UTC", usetz = TRUE))
  kk <- enrichKEGG(
    gene          = gene_entrez,
    universe      = universe_entrez,
    organism      = "hsa",
    pAdjustMethod = "BH",
    pvalueCutoff  = 0.05,
    qvalueCutoff  = 0.2
  )
  if (is.null(kk) || !nrow(as.data.frame(kk))) stop("KEGG returned no significant pathways.")
  kegg_path <- out(kegg_name)
  write.csv(as.data.frame(kk), kegg_path, row.names = FALSE)
}

kk_df <- read.csv(kegg_path, stringsAsFactors = FALSE)
if (nrow(kk_df) < 20L || anyDuplicated(kk_df$ID) ||
    any(!is.finite(kk_df$p.adjust) | kk_df$p.adjust <= 0 | kk_df$p.adjust > 0.05)) {
  stop("Unexpected KEGG results. Check the annotation source and FDR values.")
}
cat("Significant KEGG pathways (", mode, "): ", nrow(kk_df), "\n", sep = "")

kegg_top20 <- head(kk_df[order(kk_df$p.adjust, kk_df$pvalue), ], 20)
kegg_top20$negLog10Padj <- -log10(kegg_top20$p.adjust)

kegg_pal   <- c("#d6efb3", "#a0dab8", "#5fc1c0", "#2fa4c2", "#1f7ab5", "#234da0")
fdr_breaks <- c(1e-11, 1e-9, 1e-8, 1e-7, 1e-6)

kegg_top20$fdr_bin <- findInterval(kegg_top20$p.adjust, fdr_breaks) + 1L
kegg_top20$hex_col <- kegg_pal[kegg_top20$fdr_bin]

gene_sets <- lapply(strsplit(kegg_top20$geneID, "/", fixed = TRUE), unique)
group_id  <- integer(nrow(kegg_top20))
lead_idx  <- integer(0)
for (i in seq_len(nrow(kegg_top20))) {
  placed <- FALSE
  for (g in seq_along(lead_idx)) {
    a <- gene_sets[[lead_idx[g]]]
    b <- gene_sets[[i]]
    jacc <- length(intersect(a, b)) / length(union(a, b))
    if (jacc >= 0.8) {
      group_id[i] <- g
      placed <- TRUE
      break
    }
  }
  if (!placed) {
    lead_idx <- c(lead_idx, i)
    group_id[i] <- length(lead_idx)
  }
}
kegg_top20$GroupID <- group_id

plot_order <- order(kegg_top20$GroupID, -kegg_top20$negLog10Padj)
kegg_top20$PlotRow <- order(plot_order)
write.csv(kegg_top20[names(kegg_top20) != "hex_col"], out("KEGG_top20.csv"), row.names = FALSE)
kegg_top20 <- kegg_top20[plot_order, ]

wrap_kegg_label <- function(x) {
  x <- gsub("AGE-RAGE signaling pathway in diabetic complications",
            "AGE-RAGE signaling pathway in diabetic\ncomplications", x, fixed = TRUE)
  x <- gsub("Kaposi sarcoma-associated herpesvirus infection",
            "Kaposi sarcoma-associated herpesvirus\ninfection", x, fixed = TRUE)
  x <- gsub("Chemical carcinogenesis - reactive oxygen species",
            "Chemical carcinogenesis -\nreactive oxygen species", x, fixed = TRUE)
  x <- gsub("Chemical carcinogenesis - receptor activation",
            "Chemical carcinogenesis -\nreceptor activation", x, fixed = TRUE)
  x
}

kegg_top20$Label     <- wrap_kegg_label(kegg_top20$Description)
kegg_top20$Label_fac <- factor(kegg_top20$Label, levels = rev(unique(kegg_top20$Label)))
kegg_top20$y_idx     <- as.numeric(kegg_top20$Label_fac)

grp_df <- kegg_top20 %>%
  group_by(GroupID) %>%
  summarise(
    ymin    = min(y_idx) - 0.43,
    ymax    = max(y_idx) + 0.43,
    grp_hex = hex_col[which.max(negLog10Padj)],
    .groups = "drop"
  )

x_min <- floor(min(kegg_top20$negLog10Padj)) - 0.5
x_max <- ceiling(max(kegg_top20$negLog10Padj)) + 0.8
x_rng <- x_max - x_min
strip_xmin <- x_max + 0.025 * x_rng
strip_xmax <- x_max + 0.062 * x_rng
label_x    <- x_max + 0.095 * x_rng

gx_vals <- pretty(c(x_min, x_max), n = 5)
gx_vals <- gx_vals[gx_vals >= x_min & gx_vals <= x_max]

p_kegg <- ggplot(kegg_top20, aes(x = negLog10Padj, y = Label_fac)) +
  geom_rect(
    data = grp_df,
    aes(xmin = x_min, xmax = x_max, ymin = ymin, ymax = ymax, fill = I(grp_hex)),
    alpha = 0.13, inherit.aes = FALSE
  ) +
  geom_rect(
    data = grp_df,
    aes(xmin = strip_xmin, xmax = strip_xmax, ymin = ymin, ymax = ymax, fill = I(grp_hex)),
    alpha = 0.95, inherit.aes = FALSE
  ) +
  annotate(
    "text",
    x = label_x, y = (nrow(kegg_top20) + 1) / 2,
    label = "Groups at similarity 0.8",
    angle = 90, size = 3.2, color = "black", vjust = 0.5
  ) +
  geom_segment(
    data = data.frame(gx = gx_vals),
    aes(x = gx, xend = gx, y = 0.45, yend = nrow(kegg_top20) + 0.55),
    linetype = "dashed", color = "#d3d3d3", linewidth = 0.4, inherit.aes = FALSE
  ) +
  geom_segment(
    aes(x = x_min, xend = negLog10Padj, y = Label_fac, yend = Label_fac, color = I(hex_col)),
    linewidth = 2.0, alpha = 0.62
  ) +
  geom_point(
    aes(size = Count, fill = fdr_bin),
    shape = 21, color = "#6b7b85", stroke = 1.05, alpha = 0.98
  ) +
  scale_fill_stepsn(
    colours = kegg_pal,
    breaks  = c(1.5, 2.5, 3.5, 4.5, 5.5),
    limits  = c(0.5, 6.5),
    labels  = expression(10^-11, 10^-9, 10^-8, 10^-7, 10^-6),
    name    = "FDR",
    guide   = guide_colorsteps(
      even.steps   = TRUE,
      reverse      = TRUE,
      show.limits  = FALSE,
      barheight    = grid::unit(3.8, "cm"),
      barwidth     = grid::unit(0.45, "cm"),
      frame.colour = "#666666",
      ticks        = TRUE,
      ticks.colour = "#333333",
      order        = 1
    )
  ) +
  scale_size_continuous(
    range  = c(4.2, 11.2),
    breaks = c(7, 10, 13, 16),
    name   = "Gene count",
    guide  = guide_legend(
      override.aes = list(fill = "#d6efb3", color = "#6b7b85", stroke = 0.9),
      keyheight    = grid::unit(0.65, "cm"),
      order        = 2
    )
  ) +
  scale_x_continuous(
    breaks = gx_vals,
    limits = c(x_min, x_max + 0.13 * x_rng),
    expand = c(0, 0)
  ) +
  scale_y_discrete(expand = c(0, 0.6)) +
  coord_cartesian(clip = "off") +
  labs(x = expression(-log[10]~"(FDR)"), y = NULL) +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid           = element_blank(),
    axis.line            = element_blank(),
    axis.ticks           = element_blank(),
    axis.text.y          = element_text(size = 8.4, color = "black", lineheight = 0.92, margin = margin(r = 3)),
    axis.text.x          = element_text(size = 9.0, color = "black", margin = margin(t = 2)),
    axis.title.x         = element_text(size = 10.0, color = "black", hjust = 0.42, margin = margin(t = 4)),
    legend.title         = element_text(size = 9.5, color = "black", hjust = 0),
    legend.text          = element_text(size = 9.0, color = "black"),
    legend.position      = "right",
    legend.justification = c(0, 0.92),
    legend.spacing.y     = grid::unit(0.55, "cm"),
    legend.margin        = margin(l = 0, r = 2),
    plot.margin          = margin(8, 8, 8, 6)
  )

ggsave(out("Figure7C_KEGG_top20_reproduced.pdf"), p_kegg, width = 7.6, height = 8.4)
writeLines(c(source_info, "", capture.output(sessionInfo())), out("R_sessionInfo.txt"))

tables <- c("GO_BP_clusterProfiler.csv", "GO_CC_clusterProfiler.csv",
            "GO_MF_clusterProfiler.csv", "GO_BP_CC_MF_top10_combined.csv",
            if (!offline) kegg_name, "KEGG_top20.csv")
compare_table <- function(name) {
  reference <- file.path("results", name)
  if (!file.exists(reference)) return(NA)
  saved   <- read.csv(reference, check.names = FALSE, stringsAsFactors = FALSE)
  current <- read.csv(out(name), check.names = FALSE, stringsAsFactors = FALSE)
  isTRUE(all.equal(saved, current, tolerance = 1e-12))
}
checks <- vapply(tables, compare_table, logical(1))
different <- names(checks)[!is.na(checks) & !checks]
if (length(different)) {
  stop("Results differ from the archive: ", paste(different, collapse = ", "))
}
cat("Step 06 verified:", sum(checks, na.rm = TRUE), "enrichment tables matched results/. Output:", out_dir, "\n")
