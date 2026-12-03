# ============================================================
# 1. Load packages
# ============================================================

library(Seurat)
library(SingleCellExperiment)
library(liana)
library(ggplot2)
library(dplyr)
library(Matrix)
library(sparseMatrixStats)

# ============================================================
# 2. Load annotated Seurat object
# ============================================================

seurat_obj <- readRDS("annotated.rds")

# Check cell populations
print(table(seurat_obj$celltype))

# ============================================================
# 3. Create output directory
# ============================================================

outdir <- "LIANA_results"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

# ============================================================
# 4. Prepare Seurat object
# ============================================================

seurat_obj <- JoinLayers(seurat_obj, assay = "RNA")

Idents(seurat_obj) <- "celltype"

# ============================================================
# 5. Convert to SingleCellExperiment
# ============================================================

sce <- as.SingleCellExperiment(
    seurat_obj,
    assay = "RNA"
)

# Check expression assays
print(assayNames(sce))

stopifnot(
    all(c("counts", "logcounts") %in% assayNames(sce))
)

# Check cell populations
print(table(sce$celltype))

# ============================================================
# 6. Run LIANA
# ============================================================

liana_res <- liana_wrap(
    sce,
    idents_col = "celltype",
    method = c(
        "natmi",
        "connectome",
        "logfc",
        "sca",
        "cellphonedb"
    ),
    resource = "Consensus"
)

# Save raw results
saveRDS(
    liana_res,
    file.path(outdir, "LIANA_raw_results.rds")
)

# ============================================================
# 7. Aggregate results across methods
# ============================================================

liana_aggr <- liana_aggregate(
    liana_res,
    resource = "Consensus"
)

results_df <- as.data.frame(liana_aggr)

# Check required columns
required_cols <- c(
    "source",
    "target",
    "ligand.complex",
    "receptor.complex",
    "aggregate_rank"
)

if (!all(required_cols %in% colnames(results_df))) {
    stop("Required LIANA result columns are missing.")
}

# Save complete aggregated results
saveRDS(
    liana_aggr,
    file.path(outdir, "LIANA_aggregated_results.rds")
)

write.csv(
    results_df,
    file.path(outdir, "LIANA_aggregated_results.csv"),
    row.names = FALSE
)

# ============================================================
# 8. Count interactions for each sender-receiver combination
# ============================================================

celltypes <- sort(unique(as.character(sce$celltype)))

pair_counts <- results_df %>%
    count(source, target, name = "n_interactions")

all_pairs <- expand.grid(
    source = celltypes,
    target = celltypes,
    stringsAsFactors = FALSE
) %>%
    left_join(pair_counts, by = c("source", "target")) %>%
    mutate(n_interactions = coalesce(n_interactions, 0L))

write.csv(
    all_pairs,
    file.path(outdir, "LIANA_sender_receiver_counts.csv"),
    row.names = FALSE
)

print(all_pairs)

# ============================================================
# 9. Select top 5 interactions PER sender-receiver pair
# ============================================================

plot_df <- results_df %>%
    filter(
        !is.na(aggregate_rank),
        !is.na(ligand.complex),
        !is.na(receptor.complex)
    ) %>%
    distinct(
        source,
        target,
        ligand.complex,
        receptor.complex,
        .keep_all = TRUE
    ) %>%
    group_by(source, target) %>%
    slice_min(
        order_by = aggregate_rank,
        n = 15,
        with_ties = FALSE
    ) %>%
    ungroup() %>%
    arrange(aggregate_rank)

# Save filtered plotting data
write.csv(
    plot_df,
    file.path(outdir, "LIANA_top_per_cell_pair.csv"),
    row.names = FALSE
)

# Inspect number of selected interactions per pair
print(
    plot_df %>%
        count(source, target, name = "selected_interactions")
)

# ============================================================
# 10. Generate dotplot
# ============================================================

if (nrow(plot_df) == 0) {
    stop("No interactions available for plotting.")
}

p <- liana_dotplot(
    plot_df,
    ntop = NULL,
    specificity = "natmi.edge_specificity",
    magnitude = "sca.LRscore",
    show_complex = TRUE
)

print(p)

# ============================================================
# 11. Save plots
# ============================================================

ggsave(
    file.path(outdir, "LIANA_top_per_cell_pair.pdf"),
    plot = p,
    width = 20,
    height = 12,
    limitsize = FALSE
)

ggsave(
    file.path(outdir, "LIANA_top_per_cell_pair.png"),
    plot = p,
    width = 20,
    height = 12,
    dpi = 300,
    limitsize = FALSE
)

# ============================================================
# 12. Save session information
# ============================================================

writeLines(
    capture.output(sessionInfo()),
    file.path(outdir, "sessionInfo.txt")
)

cat(
    "\nLIANA analysis completed.\n",
    "Total aggregated interactions:", nrow(results_df), "\n",
    "Interactions selected for plotting:", nrow(plot_df), "\n",
    "Results directory:", outdir, "\n"
)
