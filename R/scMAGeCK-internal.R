# Internal helpers and global-variable declarations.

# Capitalize the first letter of each string (mouse gene-symbol style),
# e.g. "tp53" -> "Tp53". Replaces the previously undeclared capitalize().
capitalize <- function(x) {
    substr(x, 1, 1) <- toupper(substr(x, 1, 1))
    x
}

# Make the cell names of a barcode table match the cells of an object. If
# none match, a trailing "-<digit>" (the 10x GEM well suffix, e.g. "-1") is
# removed from the barcode names. Returns the (possibly renamed) cell names.
match_cell_names <- function(cells, obj_cells) {
    cells <- as.character(cells)
    if (any(cells %in% obj_cells)) {
        return(cells)
    }
    message(
        "Cell names in expression matrix and barcode file do not match. ",
        "Try to remove possible trailing \"-1\"s..."
    )
    stripped <- sub("-\\d$", "", cells)
    if (!any(stripped %in% obj_cells)) {
        stop("No cell names match in expression matrix and barcode file.")
    }
    stripped
}

# Column names used in non-standard evaluation (ggplot2 aes(), subset(),
# with(), etc.).
utils::globalVariables(c(
    "Expression", "FDR", "Type", "cell", "dim_1", "dim_2", "cor_ctrl",
    "cor_target", "gene", "genes", "index", "label", "level", "markers",
    "ncell", "nscore", "number_gRNA", "p.high", "p.low", "padj",
    "LR_score", "pscore", "sel_score1", "sel_score2",
    "seurat_clusters", "sgRNA", "targetobj"
))
