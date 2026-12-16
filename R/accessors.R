# Internal accessors for the single-cell object.
#
# scMAGeCK accepts a Seurat or a SingleCellExperiment object. Every read or
# write of the object goes through the helpers below, so that the analysis
# functions do not depend on the class. For Seurat objects the helpers call
# the same Seurat functions as earlier versions did.

.is_sce <- function(x) {
    methods::is(x, "SingleCellExperiment")
}

.is_seurat <- function(x) {
    methods::is(x, "Seurat")
}

# Read an object given as the path of an .rds file, and check its class.
.sc_load <- function(x, arg = "RDS") {
    if (is.character(x)) {
        message("Reading RDS file: ", x)
        x <- readRDS(x)
    }
    if (.is_seurat(x)) {
        # update objects saved with an older SeuratObject, so that they work
        # with the installed Seurat; objects that are current are left as
        # they are (UpdateSeuratObject() is slow and verbose)
        v <- tryCatch(methods::slot(x, "version"), error = function(e) NULL)
        if (is.null(v) ||
            package_version(v) < utils::packageVersion("SeuratObject")) {
            x <- UpdateSeuratObject(x)
        }
        return(x)
    }
    if (.is_sce(x)) {
        return(x)
    }
    stop(arg, " must be a Seurat or SingleCellExperiment object, or the path ",
        "of an .rds file that holds one.",
        call. = FALSE
    )
}

.sc_require_seurat <- function(x, fun) {
    if (!.is_seurat(x)) {
        stop(fun, "() supports Seurat objects only.", call. = FALSE)
    }
}

# Stop early if a named assay does not exist.
.sc_check_assay <- function(x, assay) {
    if (is.null(assay)) {
        return(invisible(TRUE))
    }
    available <- if (.is_sce(x)) {
        SummarizedExperiment::assayNames(x)
    } else {
        Assays(x)
    }
    if (!assay %in% available) {
        stop("Assay '", assay, "' not found. Available assays: ",
            paste(available, collapse = ", "), ".",
            call. = FALSE
        )
    }
    invisible(TRUE)
}

# Expression matrix (features x cells).
# - Seurat: layer `layer` of assay `assay` (NULL: the default assay).
# - SingleCellExperiment: assay `assay` (NULL: "logcounts"); `layer` is
#   ignored, so a Seurat layer name such as SLOT = "counts" can never
#   override the assay chosen for an SCE.
.sc_expr <- function(x, assay = NULL, layer = "data") {
    if (!.is_sce(x)) {
        return(GetAssayData(object = x, assay = assay, layer = layer))
    }
    assay <- assay %||% "logcounts"
    .sc_check_assay(x, assay)
    m <- SummarizedExperiment::assay(x, assay, withDimnames = TRUE)
    if (!is.matrix(m) && !methods::is(m, "Matrix")) {
        # e.g. a DelayedMatrix: realize it, keeping it sparse
        m <- tryCatch(methods::as(m, "dgCMatrix"),
            error = function(e) as.matrix(m)
        )
    }
    m
}

# Raw counts (features x cells), used only to filter lowly expressed genes:
# the "counts" layer of Seurat assay `assay`, or the "counts" assay of a
# SingleCellExperiment (NULL when it has none).
.sc_counts <- function(x, assay = NULL) {
    if (!.is_sce(x)) {
        return(GetAssayData(object = x, assay = assay, layer = "counts"))
    }
    if (!"counts" %in% SummarizedExperiment::assayNames(x)) {
        return(NULL)
    }
    .sc_expr(x, assay = "counts")
}

# Per-cell metadata as a data frame with cell names as row names.
.sc_meta <- function(x) {
    if (.is_sce(x)) {
        return(as.data.frame(SummarizedExperiment::colData(x)))
    }
    x@meta.data
}

# Add per-cell metadata: a vector (or a matrix / data frame with one column
# per name) named by cell. Cells without a value get NA.
.sc_add_meta <- function(x, values, name) {
    if (!.is_sce(x)) {
        return(AddMetaData(x, metadata = values, col.name = name))
    }
    if (is.matrix(values) || is.data.frame(values)) {
        for (i in seq_along(name)) {
            x <- .sc_add_meta(x, stats::setNames(
                values[, i],
                rownames(values)
            ), name[i])
        }
        return(x)
    }
    if (is.null(names(values))) {
        if (length(values) != ncol(x)) {
            stop("Unnamed metadata must have one value per cell.")
        }
        names(values) <- colnames(x)
    }
    SummarizedExperiment::colData(x)[[name]] <- unname(values[colnames(x)])
    x
}

# Keep the given cells (in object order).
.sc_subset_cells <- function(x, cells) {
    if (.is_sce(x)) {
        return(x[, colnames(x) %in% cells])
    }
    subset(x, cells = cells)
}

# Cluster label of each cell, named by cell: Idents() for Seurat,
# colLabels() for SingleCellExperiment. NULL if there are none.
.sc_clusters <- function(x) {
    if (.is_sce(x)) {
        # colLabels() stores the labels in the colData column "label"
        if (!"label" %in% colnames(SummarizedExperiment::colData(x))) {
            return(NULL)
        }
        lab <- SingleCellExperiment::colLabels(x)
        return(stats::setNames(as.character(lab), colnames(x)))
    }
    idents <- Idents(x)
    if (is.null(idents)) {
        return(NULL)
    }
    stats::setNames(as.character(idents), colnames(x))
}

# Cell embedding (cells x dimensions) of a dimensional reduction. For
# SingleCellExperiment the name is matched ignoring case ("umap" finds
# "UMAP").
.sc_embedding <- function(x, reduction) {
    if (.is_sce(x)) {
        available <- SingleCellExperiment::reducedDimNames(x)
        hit <- available[tolower(available) == tolower(reduction)]
        if (length(hit) == 0) {
            stop("Cannot find reduction '", reduction, "' in reducedDims(); ",
                "it is needed for the background correction.",
                call. = FALSE
            )
        }
        emb <- SingleCellExperiment::reducedDim(x, hit[1])
        rownames(emb) <- colnames(x)
        return(emb)
    }
    red <- Reductions(x, slot = reduction)
    if (is.null(red)) {
        stop("Cannot find reduction '", reduction, "' in the Seurat object; ",
            "it is needed for the background correction.",
            call. = FALSE
        )
    }
    red@cell.embeddings
}

# Guide assignments stored in the object, as a barcode table (cell,
# barcode, gene, read_count, umi_count):
# - SingleCellExperiment with altExp(x, "sgRNA"): guide counts per cell,
#   with each guide's target gene in rowData(altExp(x, "sgRNA"))$gene.
#   Cells can carry several guides.
# - Otherwise the metadata columns gene and sgrna (and umi_count if
#   present), one guide per cell, as written by assign_cell_identity().
.sc_barcode_table <- function(x) {
    if (.is_sce(x) && "sgRNA" %in% SingleCellExperiment::altExpNames(x)) {
        ae <- SingleCellExperiment::altExp(x, "sgRNA")
        target <- SummarizedExperiment::rowData(ae)$gene
        if (is.null(target)) {
            stop("altExp(x, \"sgRNA\") needs a rowData column 'gene' with ",
                "the target gene of each guide.",
                call. = FALSE
            )
        }
        if (!"counts" %in% SummarizedExperiment::assayNames(ae)) {
            stop("altExp(x, \"sgRNA\") needs an assay named 'counts' with ",
                "the guide counts of each cell.",
                call. = FALSE
            )
        }
        counts <- SummarizedExperiment::assay(ae, "counts",
            withDimnames = TRUE
        )
        return(guidematrix_to_triplet(counts, x,
            guide_to_gene = stats::setNames(
                as.character(target),
                rownames(ae)
            )
        ))
    }
    meta <- .sc_meta(x)
    if (!all(c("gene", "sgrna") %in% colnames(meta))) {
        stop("BARCODE is NULL, but the object has no guide assignments: ",
            "provide BARCODE, run assign_cell_identity() first",
            if (.is_sce(x)) ", or store guide counts in altExp(x, \"sgRNA\")",
            ".",
            call. = FALSE
        )
    }
    gene <- as.character(meta$gene)
    sgrna <- as.character(meta$sgrna)
    keep <- !is.na(gene) & !is.na(sgrna) & gene != "doublet"
    umi <- if ("umi_count" %in% colnames(meta)) meta$umi_count[keep] else 1
    data.frame(
        cell = rownames(meta)[keep], barcode = sgrna[keep],
        gene = gene[keep], read_count = umi, umi_count = umi
    )
}

# Read the BARCODE argument of the entry points: a table, the path of one,
# or NULL to use the assignments stored in `obj`.
.read_barcode <- function(BARCODE, obj) {
    if (is.null(BARCODE)) {
        bc <- .sc_barcode_table(obj)
        message("Using the guide assignments stored in the object: ", nrow(bc), " records.")
    } else if (is.character(BARCODE)) {
        bc <- read.table(BARCODE, header = TRUE, as.is = TRUE)
    } else {
        bc <- BARCODE
    }
    if (sum(colnames(bc) %in% c("cell", "barcode", "gene")) != 3) {
        stop("cell, barcode, or gene column names not found in barcode file.")
    }
    bc
}
