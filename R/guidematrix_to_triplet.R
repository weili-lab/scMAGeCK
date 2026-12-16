# Convert a guide-by-cell count matrix to the barcode table used by scMAGeCK:
# one row per (cell, guide) pair with a non-zero count.
guidematrix_to_triplet <- function(count_mat, RDS, guide_to_gene = NULL) {
    if (is.character(RDS)) {
        message("Reading RDS file: ", RDS)
        targetobj <- readRDS(RDS)
    } else {
        targetobj <- RDS
    }
    cell_names <- colnames(count_mat)
    guide_names <- rownames(count_mat)
    if (is.null(cell_names) || is.null(guide_names)) {
        stop("count_mat needs guide names as row names and cell names as column names.")
    }
    n_found <- sum(cell_names %in% colnames(targetobj))
    if (n_found == 0) {
        stop("Cell names in guide matrix do not match those in the object. Are columns cell names?")
    }
    if (n_found < 0.01 * length(cell_names)) {
        warning("Less than 1% of cells in guide matrix can be found in the object.")
    }

    # non-zero entries, in column-major order
    if (methods::is(count_mat, "sparseMatrix")) {
        # general numeric form: pattern (0/1) or symmetric matrices have no x
        # slot or store only one triangle
        tm <- methods::as(methods::as(
            methods::as(count_mat, "dMatrix"),
            "generalMatrix"
        ), "TsparseMatrix")
        i <- tm@i + 1L
        j <- tm@j + 1L
        x <- tm@x
        o <- order(j, i)
        i <- i[o]
        j <- j[o]
        x <- x[o]
    } else {
        count_mat <- as.matrix(count_mat)
        nz <- which(count_mat != 0, arr.ind = TRUE)
        i <- nz[, 1]
        j <- nz[, 2]
        x <- count_mat[nz]
    }
    keep <- x != 0
    barcode <- guide_names[i[keep]]

    # target gene of each guide
    if (is.null(guide_to_gene)) {
        message("guide_to_gene not given: each guide is treated as its own target gene.")
        gene <- barcode
    } else {
        if (is.data.frame(guide_to_gene)) {
            if (!all(c("barcode", "gene") %in% colnames(guide_to_gene))) {
                stop("guide_to_gene needs the columns barcode and gene.")
            }
            guide_to_gene <- stats::setNames(
                as.character(guide_to_gene$gene),
                guide_to_gene$barcode
            )
        }
        missing <- setdiff(unique(barcode), names(guide_to_gene))
        if (length(missing) > 0) {
            stop("No target gene given for guide(s): ", toString(missing))
        }
        gene <- unname(guide_to_gene[barcode])
    }

    bc_frame <- data.frame(
        cell = cell_names[j[keep]],
        barcode = barcode,
        gene = gene,
        read_count = x[keep],
        umi_count = x[keep]
    )
    return(bc_frame)
}
