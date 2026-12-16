pre_processRDS <- function(BARCODE, RDS, normalize = TRUE, scale = TRUE) {
    # read cell assignment and libray file ####
    bc_dox <- NULL
    if (is.character(BARCODE)) {
        bc_dox <- read.table(BARCODE, header = TRUE, as.is = TRUE)
    } else {
        bc_dox <- BARCODE
    }
    if (sum(colnames(bc_dox) %in% c("cell", "barcode", "gene")) != 3) {
        stop("cell, barcode, or gene column names not found in barcode file.")
    }

    guide_count <- table(bc_dox$cell)
    ncnt <- table(table(bc_dox$cell))
    message("Total barcode records: ", nrow(bc_dox))

    # read Seurat RDS file ####
    targetobj <- .sc_load(RDS)
    .sc_require_seurat(targetobj, "pre_processRDS")

    # check if names are consistent
    bc_dox$cell <- match_cell_names(bc_dox$cell, colnames(x = targetobj))

    # pre-process the barcode file for selection
    # replaced by assign_cell_identity function
    message("Assigning cell identity with highest gRNA expressions (you can change it later by rerunning assign_cell_identity function")
    targetobj <- assign_cell_identity(bc_dox, targetobj, ASSIGNMETHOD = "largest")

    # prepare sgRNA matrix
    message("Creating sgRNA expression matrix")
    bmatrix <- matrix(0, nrow = length(Cells(targetobj)), ncol = length(unique(bc_dox$gene)))
    rownames(bmatrix) <- Cells(targetobj)
    colnames(bmatrix) <- unique(bc_dox$gene)
    celllist <- rownames(bmatrix)
    genelist <- unique(bc_dox$gene)
    ag_frame <- stats::aggregate(umi_count ~ cell + gene, data = bc_dox, sum)
    ag_frame <- ag_frame[ag_frame$cell %in% celllist & ag_frame$gene %in% genelist, ]
    bmatrix[cbind(ag_frame$cell, ag_frame$gene)] <- ag_frame$umi_count

    bmatrix <- t(bmatrix)
    obj.sgrna <- as.sparse(bmatrix)
    targetobj[["sgRNA"]] <- CreateAssayObject(counts = obj.sgrna)
    if (normalize) {
        targetobj <- NormalizeData(targetobj, assay = "sgRNA", normalization.method = "CLR")
    }
    if (scale) {
        targetobj <- ScaleData(targetobj, assay = "sgRNA")
    }


    # prepare sgRNA matrix
    message("Creating sgRNA expression matrix at the guide level")
    sgmatrix <- matrix(0, nrow = length(Cells(targetobj)), ncol = length(unique(bc_dox$barcode)))
    rownames(sgmatrix) <- Cells(targetobj)
    colnames(sgmatrix) <- unique(bc_dox$barcode)
    celllist <- rownames(sgmatrix)
    barcodelist <- unique(bc_dox$barcode)

    ag_frame <- stats::aggregate(umi_count ~ cell + barcode, data = bc_dox, sum)
    ag_frame <- ag_frame[ag_frame$cell %in% celllist & ag_frame$barcode %in% barcodelist, ]
    sgmatrix[cbind(ag_frame$cell, ag_frame$barcode)] <- ag_frame$umi_count

    sgmatrix <- t(sgmatrix)
    obj.sgrna2 <- as.sparse(sgmatrix)
    targetobj[["sgRNA_guides"]] <- CreateAssayObject(counts = obj.sgrna2)
    if (normalize) {
        targetobj <- NormalizeData(targetobj, assay = "sgRNA_guides", normalization.method = "CLR")
    }
    if (scale) {
        targetobj <- ScaleData(targetobj, assay = "sgRNA_guides")
    }
    return(targetobj)
}
