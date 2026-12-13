# A small simulated CROP-seq experiment as a Seurat v5 object: 60 features,
# `n_cells` cells for each of 4 target genes and a non-targeting control.
# Cells targeting G1 have lower expression of feature F1.
simulate_seurat <- function(n_cells = 40, seed = 1) {
    set.seed(seed)
    targets <- c("G1", "G2", "G3", "G4", "NTC")
    gene <- rep(targets, each = n_cells)
    cells <- paste0("cell", seq_along(gene), "-1")
    counts <- matrix(stats::rpois(60 * length(gene), 5), nrow = 60,
        dimnames = list(paste0("F", 1:60), cells))
    counts["F1", gene == "G1"] <- stats::rpois(sum(gene == "G1"), 1)
    obj <- suppressWarnings(Seurat::CreateSeuratObject(
        Matrix::Matrix(counts, sparse = TRUE)))
    obj <- Seurat::NormalizeData(obj, verbose = FALSE)
    obj <- Seurat::ScaleData(obj, verbose = FALSE)
    barcode <- data.frame(cell = cells, barcode = paste0(gene, "_sg1"),
        gene = gene, read_count = 10L, umi_count = 5L)
    list(obj = obj, barcode = barcode)
}
