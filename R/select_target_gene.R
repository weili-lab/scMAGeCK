# Find the genes differentially expressed between cells with guides targeting
# perturb_gene and negative-control cells; used by scmageck_eff_estimate().
#
# Seurat objects use FindMarkers() on the object (assay `assay`, default: the
# default assay). For a SingleCellExperiment the same test runs on the
# expression matrix (assay `assay`, default "logcounts"): the Wilcoxon test,
# and log2 fold changes computed like Seurat's, from the mean of the
# un-logged values. `log_base` is the base of the log-transformed values in
# that assay (2 for scuttle::logNormCounts(), exp(1) for Seurat's
# LogNormalize).
select_target_gene <- function(rds_object, bc_frame, perturb_gene, non_target_ctrl,
    min_gene_num = 10,
    max_gene_num = 500,
    logfc.threshold = 0.1,
    assay = NULL,
    log_base = 2) {
    if (!"gene" %in% colnames(bc_frame) | !"cell" %in% colnames(bc_frame)) {
        stop("barcode frame must include columns named gene or cell.")
    }
    cell_perturb <- bc_frame[bc_frame$gene %in% perturb_gene, "cell"]
    cell_ctrl <- bc_frame[bc_frame$gene %in% non_target_ctrl, "cell"]
    cell_perturb <- cell_perturb[!cell_perturb %in% cell_ctrl]

    all_cells <- colnames(rds_object)
    cell_perturb <- cell_perturb[cell_perturb %in% all_cells]
    cell_ctrl <- cell_ctrl[cell_ctrl %in% all_cells]

    if (length(cell_perturb) < 10) {
        if (length(cell_perturb) == 0) {
            stop(
                "No cells express sgRNAs targeting perturbed gene: ",
                perturb_gene, ". Check whether (1) your cell names in ",
                "barcode file match cell names in your object; and (2) there ",
                "are cells that express sgRNAs targeting ", perturb_gene, "."
            )
        } else {
            warning(
                "Only ", length(cell_perturb), " cells express sgRNAs ",
                "targeting perturbed gene: ", perturb_gene
            )
        }
    }
    if (length(cell_ctrl) < 10) {
        if (length(cell_ctrl) == 0) {
            stop(
                "No cells express negative control sgRNAs: ",
                toString(non_target_ctrl), ". Check whether (1) your cell ",
                "names in barcode file match cell names in your object; and ",
                "(2) there are cells that express sgRNAs targeting ",
                toString(non_target_ctrl), "."
            )
        } else {
            warning(
                "Only ", length(cell_ctrl), " cells express sgRNAs ",
                "targeting negative controls: ", toString(non_target_ctrl)
            )
        }
    }

    if (.is_sce(rds_object)) {
        # one differential expression test on the expression matrix
        exp_mat <- .sc_expr(rds_object, assay = assay)
        cells_perturb_unique <- unique(cell_perturb)
        cells_ctrl_unique <- unique(cell_ctrl)
        # Seurat's fold change for log-normalized data: log2 of the mean
        # un-logged value (+1)
        mean_fxn <- function(x) {
            log2((Matrix::rowSums(expm1(x * log(log_base))) + 1) / NCOL(x))
        }
        fc_results <- FoldChange(exp_mat,
            cells.1 = cells_perturb_unique,
            cells.2 = cells_ctrl_unique, mean.fxn = mean_fxn, fc.name = "avg_log2FC"
        )
        run_de <- function(threshold) {
            FindMarkers(exp_mat,
                cells.1 = cells_perturb_unique,
                cells.2 = cells_ctrl_unique, fc.results = fc_results,
                logfc.threshold = threshold
            )
        }
    } else {
        cells_perturb_meta <- rep("Others", length(all_cells))
        names(cells_perturb_meta) <- all_cells
        cells_perturb_meta[cell_perturb] <- "Perturbed"
        cells_perturb_meta[cell_ctrl] <- "Ctrl"

        rds_object <- AddMetaData(rds_object, cells_perturb_meta, col.name = "scmageck_perturbed_marker")
        run_de <- function(threshold) {
            FindMarkers(rds_object,
                ident.1 = "Perturbed", ident.2 = "Ctrl",
                group.by = "scmageck_perturbed_marker", assay = assay,
                logfc.threshold = threshold
            )
        }
    }
    # automatically adjust the number of min genes
    nround <- 0
    while (TRUE) {
        deframe <- run_de(logfc.threshold)

        target_gene_list <- rownames(deframe)
        message("DE analysis identified  ", nrow(deframe), " DE genes that will be used for target genes.")
        nround <- nround + 1
        if (nround >= 3 | nrow(deframe) >= min_gene_num) {
            break
        }
        logfc.threshold <- logfc.threshold * 0.8
        message("Automatically adjusting the logfc.threshold to  ", logfc.threshold, "  to search for more target genes.")
    }
    if (nrow(deframe) > max_gene_num) {
        deframe <- deframe[order(deframe$p_val), ]
        target_gene_list <- rownames(deframe)[seq_len(max_gene_num)]
        message("Select ", max_gene_num, " genes")
    }

    # corframe: kept for compatibility; the correlation-based search for
    # target genes was disabled and has been removed
    return(list(
        target_gene_list = target_gene_list,
        deframe = deframe,
        corframe = NULL
    ))
}
