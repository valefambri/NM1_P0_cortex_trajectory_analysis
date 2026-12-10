#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Mm.eg.db)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3) {
  stop(
    "Usage: Rscript scripts/03_run_go_enrichment.R ",
    "<top30_genes.csv> <background_genes.txt> <output_prefix>"
  )
}

ranked_path <- args[[1]]
background_path <- args[[2]]
output_prefix <- args[[3]]
dir.create(dirname(output_prefix), recursive = TRUE, showWarnings = FALSE)

ranked <- read.csv(ranked_path, stringsAsFactors = FALSE)
if (!"gene" %in% colnames(ranked)) {
  stop("The ranked CSV must contain a 'gene' column.")
}
background_symbols <- scan(background_path, what = character(), quiet = TRUE)

selected_map <- bitr(
  unique(ranked$gene),
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Mm.eg.db
)
background_map <- bitr(
  unique(background_symbols),
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Mm.eg.db
)

enrichment <- enrichGO(
  gene = unique(selected_map$ENTREZID),
  universe = unique(background_map$ENTREZID),
  OrgDb = org.Mm.eg.db,
  keyType = "ENTREZID",
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.20,
  readable = TRUE
)

write.csv(as.data.frame(enrichment), paste0(output_prefix, "_enrichGO.csv"), row.names = FALSE)
capture.output(sessionInfo(), file = paste0(output_prefix, "_R_sessionInfo.txt"))

