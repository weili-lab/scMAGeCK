# Pure-R reference for the deterministic part of RRA: the percentile of each
# cell and the lo-value (RRA score) of each gene. Used to check the C++ code.
rra_reference_lo <- function(values, gene, pcutoff = 0.3) {
    pct <- (rank(values, ties.method = "average") - 0.5) / length(values)
    vapply(split(pct, gene), function(x) {
        x <- sort(x)
        n <- length(x)
        keep <- x <= pcutoff
        # the first percentile is always scored; later ones only below the cutoff
        k <- if (keep[1]) max(which(cumsum(!keep) == 0)) else 1
        min(1, stats::pbeta(x[seq_len(k)], seq_len(k), n - seq_len(k) + 1))
    }, numeric(1))
}

# A small simulated screen: `n_genes` target genes plus a control gene, with
# `n_cells` cells each. Cells of the first gene have lower values.
simulate_rra_input <- function(n_genes = 6, n_cells = 40, shift = 1.5) {
    genes <- c(paste0("G", seq_len(n_genes)), "NTC")
    gene <- rep(genes, each = n_cells)
    values <- stats::rnorm(length(gene)) - shift * (gene == "G1")
    names(values) <- paste0("cell", seq_along(values))
    bc <- data.frame(cell = names(values), barcode = paste0(gene, "_sg1"),
        gene = gene, row.names = names(values))
    list(values = values, bc = bc)
}
