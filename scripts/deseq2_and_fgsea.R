suppressPackageStartupMessages({
  library(DESeq2)
  library(fgsea)
  library(dplyr)
})

# 1. Load counts matrix and sample metadata
counts <- read.csv("data/processed/gene_counts_matrix.csv", row.names = 1, check.names = FALSE)
meta   <- read.csv("config/samplesheet.csv", stringsAsFactors = FALSE)
rownames(meta) <- meta$sample_id
meta <- meta[colnames(counts), ]
meta$condition <- factor(meta$condition, levels = c("Control", "ARVC"))

# Filter low-count genes (< 10 total reads across all 10 samples)
counts_filt <- counts[rowSums(counts) >= 10, ]
cat(sprintf("Running DESeq2 on %d expressed genes across %d samples...\n", nrow(counts_filt), ncol(counts_filt)))

# 2. Fit DESeq2 model (~ condition)
dds <- DESeqDataSetFromMatrix(
  countData = as.matrix(counts_filt),
  colData   = meta,
  design    = ~ condition
)
dds <- DESeq(dds, quiet = TRUE)
res <- results(dds, contrast = c("condition", "ARVC", "Control"))

res_df <- as.data.frame(res) %>%
  mutate(gene_symbol = rownames(.)) %>%
  arrange(padj, pvalue) %>%
  select(gene_symbol, baseMean, log2FoldChange, lfcSE, stat, pvalue, padj)

write.csv(res_df, "results/deseq2_full_results.csv", row.names = FALSE)

# 3. Extract Desmosomal & Intercalated Disc Panel
panel_genes <- c("PKP2", "DSP", "DSG2", "DSC2", "JUP", "GJA1", "SCN5A", "CTNNA3", "CDH2", "PLN", "NPPA")
panel_df <- res_df %>% filter(gene_symbol %in% panel_genes)
write.csv(panel_df, "results/deseq2_desmosome_panel.csv", row.names = FALSE)

cat("\n--- DESeq2 Intercalated Disc & Cardiac Stress Panel (ARVC vs. Control) ---\n")
print(panel_df, row.names = FALSE)

# 4. Pathway Enrichment (fgsea) using DESeq2 Wald statistic
ranked_stats <- res_df %>%
  filter(!is.na(stat)) %>%
  distinct(gene_symbol, .keep_all = TRUE) %>%
  arrange(desc(stat))

ranks <- setNames(ranked_stats$stat, ranked_stats$gene_symbol)

arvc_pathways <- list(
  Desmosome_Intercalated_Disc = c("PKP2", "DSP", "DSG2", "DSC2", "JUP", "GJA1", "CTNNA3", "CDH2", "TJP1", "VCL", "DES"),
  Cardiac_Ion_Channels_Conduction = c("SCN5A", "KCNQ1", "KCNH2", "KCNJ2", "CACNA1C", "RYR2", "ATP2A2", "PLN", "SCN1B", "HCN4", "GJA5"),
  Wnt_Hippo_Signaling = c("CTNNB1", "GSK3B", "APC", "AXIN2", "LEF1", "TCF7L2", "YAP1", "WWTR1", "LATS1", "LATS2", "STK4", "NF2"),
  Fibrofatty_Adipogenesis_ECM = c("PPARG", "CEBPA", "FABP4", "ADIPOQ", "PLIN1", "COL1A1", "COL1A2", "COL3A1", "FN1", "POSTN", "TGFB1", "ACTA2"),
  Mitochondrial_OxPhos = c("PPARGC1A", "NDUFS1", "SDHA", "UQCRC1", "COX4I1", "ATP5F1A", "TFAM", "CPT1B", "ACADM", "HADHA")
)

set.seed(42)
fgsea_res <- fgsea(pathways = arvc_pathways, stats = ranks, minSize = 5, maxSize = 500) %>%
  as.data.frame() %>%
  mutate(leadingEdge = sapply(leadingEdge, paste, collapse = ";")) %>%
  arrange(pval)

write.csv(fgsea_res, "results/fgsea_arvc_pathways.csv", row.names = FALSE)

cat("\n--- fgsea Pathway Enrichment Results ---\n")
print(fgsea_res[, c("pathway", "pval", "padj", "ES", "NES", "size")], row.names = FALSE)
