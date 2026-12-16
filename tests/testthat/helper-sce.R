# A SingleCellExperiment holding the same data as a Seurat object from
# simulate_seurat(): counts, log-normalized values as "logcounts" (log2 by
# default, as from scuttle::logNormCounts(); Seurat's are natural logs), and
# the scaled values as "scaled".
seurat_to_sce <- function(obj, log_base = 2) {
    SingleCellExperiment::SingleCellExperiment(assays = list(
        counts = Seurat::GetAssayData(obj, layer = "counts"),
        logcounts = Seurat::GetAssayData(obj, layer = "data") / log(log_base),
        scaled = Seurat::GetAssayData(obj, layer = "scale.data")))
}

# Guide counts of a barcode table as altExp(sce, "sgRNA"), with each guide's
# target gene in rowData()$gene.
add_guide_altexp <- function(sce, barcode) {
    guides <- unique(barcode$barcode)
    counts <- matrix(0, nrow = length(guides), ncol = ncol(sce),
        dimnames = list(guides, colnames(sce)))
    counts[cbind(barcode$barcode, barcode$cell)] <- barcode$umi_count
    ae <- SingleCellExperiment::SingleCellExperiment(
        assays = list(counts = counts))
    SummarizedExperiment::rowData(ae)$gene <-
        barcode$gene[match(guides, barcode$barcode)]
    SingleCellExperiment::altExp(sce, "sgRNA") <- ae
    sce
}

# Quiet wrapper for the analysis functions, which report progress with
# messages.
quietly <- function(expr) {
    suppressMessages(suppressWarnings(expr))
}
