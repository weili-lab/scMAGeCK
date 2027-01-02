scmageck_best_lambda <- function(
    rds_object,
    bc_frame = NULL,
    non_target_ctrl = "NT",
    lambda_seq = 10^seq(-3, 3, length = 10),
    pseudogene_label = "PSEUDO_GENE",
    pseudogene_num = 250,
    assay = NULL,
    log_base = 2
) {
    # read the Seurat or SingleCellExperiment object
    rds_object <- .sc_load(rds_object, arg = "rds_object")
    .sc_check_assay(rds_object, assay)
    bc_frame <- .read_barcode(bc_frame, rds_object)
    bc_frame$cell <- match_cell_names(bc_frame$cell, colnames(rds_object))

    # relabel randomly chosen cells that express non-targeting controls as a
    # pseudogene: any effect estimated for it is a false positive
    meta_gene <- .sc_meta(rds_object)[["gene"]]
    if (is.null(meta_gene)) {
        stop(
            "No 'gene' column in the object metadata; run assign_cell_identity() ",
            "or pre_processRDS() first."
        )
    }
    meta_gene <- as.character(meta_gene)
    ctrl_cells <- colnames(rds_object)[!is.na(meta_gene) & meta_gene %in% non_target_ctrl]
    if (length(ctrl_cells) < 2) {
        stop(
            "Fewer than 2 cells are assigned to the non-targeting control ",
            paste(non_target_ctrl, collapse = ", "), "."
        )
    }
    if (length(ctrl_cells) <= pseudogene_num) {
        warning("Only ", length(ctrl_cells), " control cells; using half of them ",
            "as the pseudogene.",
            call. = FALSE
        )
        pseudogene_num <- floor(length(ctrl_cells) / 2)
    }
    pseudo_cells <- ctrl_cells[sample.int(length(ctrl_cells), pseudogene_num)]
    meta_gene[colnames(rds_object) %in% pseudo_cells] <- pseudogene_label
    rds_object <- .sc_add_meta(rds_object, stats::setNames(meta_gene, colnames(rds_object)), "gene")
    bc_frame$gene <- ifelse(bc_frame$cell %in% pseudo_cells, pseudogene_label,
        as.character(bc_frame$gene)
    )

    perturb_gene <- pseudogene_label
    fp <- vapply(lambda_seq, function(lambda) {
        message("lambda = ", lambda)
        eff_object <- scmageck_eff_estimate(rds_object, bc_frame, perturb_gene,
            non_target_ctrl,
            assay = assay, log_base = log_base, lambda = lambda
        )
        meta <- .sc_meta(eff_object$rds)
        eff <- meta[which(meta[["gene"]] == perturb_gene), paste0(perturb_gene, "_eff")]
        # fraction of pseudogene cells classified as knocked out
        mean(eff > 0.5, na.rm = TRUE)
    }, numeric(1))

    fp_combine_df <- data.frame(
        fp = fp, `log10(lambda)` = log10(lambda_seq),
        check.names = FALSE, row.names = as.character(lambda_seq)
    )

    plot(fp_combine_df$`log10(lambda)`, fp_combine_df$fp,
        ylab = "False Positive Rate", xlab = "Log(lambda)"
    )
    graphics::abline(h = 0.10, lty = 3, col = "blue")

    return(fp_combine_df)
}
