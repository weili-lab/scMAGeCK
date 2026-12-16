# assign cell identity from barcode files
assign_cell_identity <- function(BARCODE = NULL, RDS, ASSIGNMETHOD = c("unique", "largest")) {
    ASSIGNMETHOD <- match.arg(ASSIGNMETHOD)

    # read the Seurat or SingleCellExperiment object ####
    RDS <- .sc_load(RDS)
    bc_dox <- .read_barcode(BARCODE, RDS)
    bc_dox$cell <- match_cell_names(bc_dox$cell, colnames(RDS))

    if (ASSIGNMETHOD == "unique") {
        message("Only assign unique cells")
        bc_dox_dup <- bc_dox[duplicated(bc_dox$cell), ]
        bc_dox_uniq <- bc_dox[!bc_dox$cell %in% bc_dox_dup$cell, ]

        cell_ass <- rep(NA, ncol(RDS))
        names(cell_ass) <- colnames(RDS)

        sgrna_ass <- cell_ass
        num_ass <- cell_ass

        cell_ass[as.character(bc_dox_uniq$cell)] <- bc_dox_uniq$gene
        cell_ass[as.character(unique(bc_dox_dup$cell))] <- "doublet"


        sgrna_ass[as.character(bc_dox_uniq$cell)] <- bc_dox_uniq$barcode
        sgrna_ass[as.character(unique(bc_dox_dup$cell))] <- "doublet"


        num_ass[as.character(bc_dox_uniq$cell)] <- bc_dox_uniq$umi_count
        num_ass[as.character(unique(bc_dox_dup$cell))] <- NA

        RDS <- .sc_add_meta(RDS, cell_ass, "gene")
        RDS <- .sc_add_meta(RDS, sgrna_ass, "sgrna")
        RDS <- .sc_add_meta(RDS, num_ass, "umi_count")
    } else {
        if (ASSIGNMETHOD == "largest") {
            bc_dox <- bc_dox[order(bc_dox[, "umi_count"], decreasing = TRUE), ]

            bc_dox_nondup <- bc_dox[!duplicated(bc_dox$cell), ]

            cell_ass <- rep(NA, ncol(RDS))
            names(cell_ass) <- colnames(RDS)

            sgrna_ass <- cell_ass
            num_ass <- cell_ass

            cell_ass[as.character(bc_dox_nondup$cell)] <- bc_dox_nondup$gene
            sgrna_ass[as.character(bc_dox_nondup$cell)] <- bc_dox_nondup$barcode
            num_ass[as.character(bc_dox_nondup$cell)] <- bc_dox_nondup$umi_count

            RDS <- .sc_add_meta(RDS, cell_ass, "gene")
            RDS <- .sc_add_meta(RDS, sgrna_ass, "sgrna")
            RDS <- .sc_add_meta(RDS, num_ass, "umi_count")
        }
    }
    return(RDS)
}
TRUE
