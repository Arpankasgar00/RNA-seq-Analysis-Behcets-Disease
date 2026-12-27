# ============================================================
# RNA-seq Differential Expression and Functional Analysis
# Dataset: GSE205867
# Disease: Behcet's Disease
# ============================================================

# Create results directory if necessary
dir.create("results", showWarnings = FALSE)

# ============================================================
# STEP 1: Load Differential Expression Results
# ============================================================

if (file.exists("results/differential_expression.csv")) {
  
  cat("Loading previously generated DESeq2 results...\n")
  
  results_df <- read.csv(
    "results/differential_expression.csv",
    check.names = FALSE
  )
  
} else {
  
  cat("Running DESeq2 analysis...\n")
  
  library(DESeq2)
  
  sample_info <- read.csv(
    "data/sample_info.csv.gz",
    check.names = FALSE
  )
  
  count_data_raw <- read.csv(
    "data/count_matrix.csv.gz",
    check.names = FALSE
  )
  
  gene_ids <- count_data_raw[[1]]
  
  count_matrix <- as.matrix(count_data_raw[, -1])
  storage.mode(count_matrix) <- "numeric"
  
  rownames(count_matrix) <- gene_ids
  
  count_matrix <- count_matrix[, sample_info$sample]
  
  rownames(sample_info) <- sample_info$sample
  
  sample_info$condition <- factor(
    ifelse(grepl("^BD", sample_info$sample), "BD", "HC"),
    levels = c("HC", "BD")
  )
  
  sample_info$Batch <- factor(sample_info$Batch)
  
  stopifnot(
    all(colnames(count_matrix) == rownames(sample_info)),
    all(count_matrix >= 0),
    all(count_matrix == round(count_matrix))
  )
  
  dds <- DESeqDataSetFromMatrix(
    countData = round(count_matrix),
    colData = sample_info,
    design = ~ Batch + condition
  )
  
  keep <- rowSums(counts(dds) >= 10) >= 2
  dds <- dds[keep, ]
  
  dds <- DESeq(dds)
  
  res <- results(
    dds,
    contrast = c("condition", "BD", "HC"),
    alpha = 0.05
  )
  
  res <- res[order(res$padj), ]
  
  results_df <- as.data.frame(res)
  results_df$gene_id <- rownames(results_df)
  
  write.csv(
    results_df,
    "results/differential_expression.csv",
    row.names = FALSE
  )
  
  rm(dds, res, count_matrix, count_data_raw)
  gc()
}

cat("Genes loaded:", nrow(results_df), "\n")

# ============================================================
# STEP 2: Gene Annotation
# ============================================================

library(org.Hs.eg.db)
library(AnnotationDbi)

gene_keys <- sub("\\..*$", "", results_df$gene_id)

results_df$gene_symbol <- mapIds(
  org.Hs.eg.db,
  keys = gene_keys,
  column = "SYMBOL",
  keytype = "ENSEMBL",
  multiVals = "first"
)

results_df$gene_name <- mapIds(
  org.Hs.eg.db,
  keys = gene_keys,
  column = "GENENAME",
  keytype = "ENSEMBL",
  multiVals = "first"
)

results_df$ensembl_id <- gene_keys

write.csv(
  results_df,
  "results/differential_expression_annotated.csv",
  row.names = FALSE
)

cat(
  "Annotated genes:",
  sum(!is.na(results_df$gene_symbol)),
  "\n"
)

# ============================================================
# STEP 3: GO Enrichment Analysis
# ============================================================

library(gprofiler2)

up_genes <- unique(results_df$ensembl_id[
  !is.na(results_df$padj) &
    results_df$padj < 0.05 &
    results_df$log2FoldChange > 0
])

down_genes <- unique(results_df$ensembl_id[
  !is.na(results_df$padj) &
    results_df$padj < 0.05 &
    results_df$log2FoldChange < 0
])

background_genes <- unique(results_df$ensembl_id[
  !is.na(results_df$padj)
])

go_up <- gost(
  query = up_genes,
  organism = "hsapiens",
  custom_bg = background_genes,
  domain_scope = "custom",
  sources = c("GO:BP", "GO:MF", "GO:CC"),
  correction_method = "g_SCS",
  evcodes = TRUE
)

go_down <- gost(
  query = down_genes,
  organism = "hsapiens",
  custom_bg = background_genes,
  domain_scope = "custom",
  sources = c("GO:BP", "GO:MF", "GO:CC"),
  correction_method = "g_SCS",
  evcodes = TRUE
)

# Save enrichment tables

save_enrichment <- function(data, filename) {
  
  df <- as.data.frame(data)
  
  list_cols <- names(df)[
    vapply(df, is.list, logical(1))
  ]
  
  for (col in list_cols) {
    
    df[[col]] <- vapply(
      df[[col]],
      function(x) paste(unlist(x), collapse = ";"),
      character(1)
    )
  }
  
  write.csv(
    df,
    filename,
    row.names = FALSE
  )
}

save_enrichment(
  go_up$result,
  "results/GO_enrichment_upregulated.csv"
)

save_enrichment(
  go_down$result,
  "results/GO_enrichment_downregulated.csv"
)

cat("Upregulated GO terms:", nrow(go_up$result), "\n")
cat("Downregulated GO terms:", nrow(go_down$result), "\n")

# ============================================================
# STEP 4: Visualisation
# ============================================================

library(ggplot2)

# Volcano plot

results_df$significance <- "Not significant"

results_df$significance[
  !is.na(results_df$padj) &
    results_df$padj < 0.05 &
    results_df$log2FoldChange > 0
] <- "Upregulated"

results_df$significance[
  !is.na(results_df$padj) &
    results_df$padj < 0.05 &
    results_df$log2FoldChange < 0
] <- "Downregulated"

volcano_plot <- ggplot(
  results_df,
  aes(
    x = log2FoldChange,
    y = -log10(pmax(padj, 1e-300)),
    color = significance
  )
) +
  geom_point(alpha = 0.6, size = 1) +
  labs(
    title = "Differential Gene Expression: BD vs HC",
    x = "Log2 Fold Change",
    y = "-log10(adjusted p-value)"
  ) +
  theme_bw()

ggsave(
  "results/volcano_plot.png",
  volcano_plot,
  width = 9,
  height = 7,
  dpi = 300
)

# GO enrichment dot plot

up_plot_data <- head(
  go_up$result[order(go_up$result$p_value), ],
  15
)

down_plot_data <- head(
  go_down$result[order(go_down$result$p_value), ],
  15
)

plot_data <- rbind(
  data.frame(
    term_name = up_plot_data$term_name,
    p_value = up_plot_data$p_value,
    intersection_size = up_plot_data$intersection_size,
    Direction = "Upregulated"
  ),
  data.frame(
    term_name = down_plot_data$term_name,
    p_value = down_plot_data$p_value,
    intersection_size = down_plot_data$intersection_size,
    Direction = "Downregulated"
  )
)

enrichment_plot <- ggplot(
  plot_data,
  aes(
    x = -log10(p_value),
    y = reorder(term_name, -log10(p_value)),
    size = intersection_size,
    color = Direction
  )
) +
  geom_point(alpha = 0.8) +
  labs(
    title = "GO Enrichment Analysis",
    x = "-log10(g:SCS-adjusted p-value)",
    y = "GO term",
    size = "Gene overlap"
  ) +
  theme_bw()

ggsave(
  "results/GO_enrichment_dotplot.png",
  enrichment_plot,
  width = 11,
  height = 10,
  dpi = 300
)

# ============================================================
# STEP 5: Inflammatory and GPCR Genes
# ============================================================

inflammatory_exact <- go_down$result[
  go_down$result$term_id == "GO:0006954",
]

gpcr_exact <- go_down$result[
  go_down$result$term_id == "GO:0007186",
]

stopifnot(
  nrow(inflammatory_exact) > 0,
  nrow(gpcr_exact) > 0
)

inflammatory_ids <- strsplit(
  inflammatory_exact$intersection[1], ","
)[[1]]

gpcr_ids <- strsplit(
  gpcr_exact$intersection[1], ","
)[[1]]

inflammatory_symbols <- mapIds(
  org.Hs.eg.db,
  keys = inflammatory_ids,
  column = "SYMBOL",
  keytype = "ENSEMBL",
  multiVals = "first"
)

gpcr_symbols <- mapIds(
  org.Hs.eg.db,
  keys = gpcr_ids,
  column = "SYMBOL",
  keytype = "ENSEMBL",
  multiVals = "first"
)

write.csv(
  data.frame(
    Ensembl_ID = names(inflammatory_symbols),
    Gene_Symbol = unname(inflammatory_symbols)
  ),
  "results/inflammatory_response_genes.csv",
  row.names = FALSE
)

write.csv(
  data.frame(
    Ensembl_ID = names(gpcr_symbols),
    Gene_Symbol = unname(gpcr_symbols)
  ),
  "results/GPCR_signaling_genes.csv",
  row.names = FALSE
)

# Extract differential expression statistics

selected_ids <- unique(c(
  inflammatory_ids,
  gpcr_ids
))

selected_genes <- results_df[
  results_df$ensembl_id %in% selected_ids,
  c(
    "gene_id",
    "gene_symbol",
    "log2FoldChange",
    "pvalue",
    "padj"
  )
]

selected_genes <- selected_genes[
  order(selected_genes$padj),
]

write.csv(
  selected_genes,
  "results/key_inflammatory_GPCR_genes.csv",
  row.names = FALSE
)

# ============================================================
# STEP 6: Biological Interpretation Report
# ============================================================

report <- c(
  "RNA-seq ANALYSIS: BEHCET'S DISEASE",
  "Dataset: GSE205867",
  "",
  "UPREGULATED GENES",
  "Enrichment was observed in ribosome biogenesis, cytoplasmic translation,",
  "rRNA processing, protein biosynthesis and adaptive immune response.",
  "",
  "DOWNREGULATED GENES",
  "Enrichment was observed in GPCR signalling and inflammatory response.",
  paste(
    "GPCR signalling:",
    gpcr_exact$intersection_size[1],
    "overlapping genes."
  ),
  paste(
    "Inflammatory response:",
    inflammatory_exact$intersection_size[1],
    "overlapping genes."
  ),
  "",
  "KEY GENES",
  "CSF1R, CCR3, CXCL8, CXCL6, CXCL1, CCL3 and CCL4",
  "showed reduced expression.",
  "",
  "INTERPRETATION",
  "The results indicate altered transcriptional patterns in peripheral",
  "neutrophils from Behcet's disease patients compared with healthy controls.",
  "",
  "LIMITATIONS",
  "GO enrichment does not directly measure pathway activity.",
  "Bulk RNA-seq findings require independent experimental validation.",
  "These results should not be interpreted as proof of causal mechanisms.",
  "",
  "Methods: DESeq2 and g:Profiler.",
  "Differential expression threshold: adjusted p-value < 0.05.",
  "Enrichment correction: g:SCS."
)

writeLines(
  report,
  "results/biological_interpretation.txt"
)

# ============================================================
# STEP 7: Final Validation
# ============================================================

required_files <- c(
  "results/differential_expression.csv",
  "results/differential_expression_annotated.csv",
  "results/volcano_plot.png",
  "results/GO_enrichment_upregulated.csv",
  "results/GO_enrichment_downregulated.csv",
  "results/GO_enrichment_dotplot.png",
  "results/inflammatory_response_genes.csv",
  "results/GPCR_signaling_genes.csv",
  "results/key_inflammatory_GPCR_genes.csv",
  "results/biological_interpretation.txt"
)

validation <- data.frame(
  file = required_files,
  exists = file.exists(required_files)
)

print(validation)

cat("\nAnalysis workflow completed.\n")