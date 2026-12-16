scmageck_rra <- function(
    BARCODE = NULL, RDS, GENE, RRAPATH = NULL, LABEL = NULL, NEGCTRL = NULL, SIGNATURE = NULL,
    KEEPTMP = FALSE, PATHWAY = FALSE, SAVEPATH = NULL, ASSIGNMETHOD = c("largest", "unique"),
    SLOT = "scale.data", assay = NULL
) {
    ASSIGNMETHOD <- match.arg(ASSIGNMETHOD)
    # RRA is built in since v1.5.1 and runs in memory since 0.99.3: an
    # external RRA program and temporary files are no longer used.
    if (!is.null(RRAPATH)) {
        warning("RRAPATH is deprecated and ignored; RRA is built into scMAGeCK.",
            call. = FALSE
        )
    }
    if (!isFALSE(KEEPTMP)) {
        warning("KEEPTMP is deprecated and ignored; RRA no longer writes ",
            "temporary files.",
            call. = FALSE
        )
    }
    if (!is.null(LABEL)) {
        data_label <- LABEL
    } else {
        data_label <- "sample1"
    }

    # read the Seurat or SingleCellExperiment object ####
    targetobj <- .sc_load(RDS)
    .sc_check_assay(targetobj, assay)
    # read cell assignment and libray file ####
    bc_dox <- .read_barcode(BARCODE, targetobj)

    if (!is.null(SIGNATURE)) {
        message("ispathway: TRUE")
        message("run_signature: TRUE")
    } else {
        ispathway <- PATHWAY
        message("ispathway: ", ispathway)
    }

    if (!is.null(NEGCTRL)) {
        negctrl_gene <- NEGCTRL
    } else {
        negctrl_gene <- NULL
    }

    # bc_dox[,1]=sub('-\\d$','',bc_dox[,1])

    guide_count <- table(bc_dox$cell)
    ncnt <- table(table(bc_dox$cell))

    # only leave cells with unique guides ####
    if (ASSIGNMETHOD == "unique") {
        message("Only assign unique cells")
        dupsq <- bc_dox[duplicated(bc_dox$cell), 1]
        bc_dox_uq <- bc_dox[!bc_dox[, 1] %in% dupsq, ]
        rownames(bc_dox_uq) <- bc_dox_uq[, 1]
    } else {
        if (ASSIGNMETHOD == "largest") {
            bc_dox <- bc_dox[order(bc_dox[, "umi_count"], decreasing = TRUE), ]
            bc_dox_uq <- bc_dox[!duplicated(bc_dox$cell), ]
            rownames(bc_dox_uq) <- bc_dox_uq[, 1]
        } else {
            stop("Assignment method should be either unique or largest")
        }
    }

    message("Total barcode records: ", nrow(bc_dox))
    message("Unique barcode records: ", nrow(bc_dox_uq))

    # check if names are consistent
    matched_cells <- match_cell_names(bc_dox$cell, colnames(x = targetobj))
    if (!identical(matched_cells, as.character(bc_dox$cell))) {
        # the suffix was removed: rename the assigned cells the same way
        bc_dox_uq$cell <- sub("-\\d$", "", bc_dox_uq$cell)
        rownames(bc_dox_uq) <- bc_dox_uq$cell
    }
    bc_dox$cell <- matched_cells
    # run RRA ####
    # SLOT: Seurat layer; assay: Seurat assay or SingleCellExperiment assay
    scalef <- .sc_expr(targetobj, assay = assay, layer = SLOT)

    # run RRA on one expression vector (one value per cell)
    run_rra <- function(texp) {
        texp <- sort(texp)
        texp_withg <- texp[names(texp) %in% rownames(bc_dox_uq) &
            !is.na(bc_dox_uq[names(texp), "barcode"])]
        get_rank_tables_from_rra(texp_withg, bc_dox_uq, negctrlgenelist = negctrl_gene)
    }
    save_table <- function(tab, file) {
        if (!is.null(SAVEPATH) && !is.null(tab)) {
            dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
            write.table(tab, file = file, sep = "\t", quote = FALSE, row.names = FALSE)
        }
    }
    # stack per-target tables, adding the target as the first column
    stack_tables <- function(tabs, column) {
        tabs <- tabs[!vapply(tabs, is.null, logical(1))]
        if (length(tabs) == 0) {
            return(NULL)
        }
        out <- do.call(rbind, lapply(names(tabs), function(nm) {
            tab <- tabs[[nm]]
            cbind(stats::setNames(data.frame(rep(nm, nrow(tab))), column), tab)
        }))
        rownames(out) <- NULL
        out
    }

    if (!is.null(SIGNATURE)) {
        # test gene signatures from a GMT file ####
        gmt <- read.delim(SIGNATURE, header = FALSE)
        gmt <- t(as.matrix(gmt))
        colnames(gmt) <- gmt[1, ]
        gmt <- gmt[-c(1, 2), , drop = FALSE]
        message("Total signature records: ", ncol(gmt))
        tabs <- list()
        for (sig in colnames(gmt)) {
            GENE <- as.character(gmt[, sig])
            GENE <- GENE[!is.na(GENE) & GENE != ""]
            message("Target gene_signature: ", sig)
            if (!any(GENE %in% rownames(scalef))) {
                # mouse gene symbols: capitalise only the first letter
                GENE <- capitalize(tolower(GENE))
            }
            GENE <- GENE[GENE %in% rownames(scalef)]
            if (length(GENE) < 2) {
                message("This gene signature is not found in expression list.")
                next
            }
            tabs[[sig]] <- run_rra(colMeans(as.matrix(scalef[GENE, , drop = FALSE])))
            if (!is.null(SAVEPATH)) {
                save_table(tabs[[sig]], file.path(
                    SAVEPATH, "GENE_SET",
                    paste0(sig, "_RRA.txt")
                ))
            }
        }
        return(stack_tables(tabs, "gene_set"))
    }

    target_gene_list <- strsplit(GENE, ",")[[1]]
    message("Target gene: ", toString(target_gene_list))
    if (isTRUE(ispathway)) {
        # test the averaged expression of all genes ####
        missing <- setdiff(target_gene_list, rownames(scalef))
        if (length(missing) > 0) {
            stop("Gene(s) not in the expression matrix: ", toString(missing))
        }
        other_table <- run_rra(colMeans(as.matrix(scalef[target_gene_list, , drop = FALSE])))
        if (!is.null(SAVEPATH)) {
            save_table(other_table, file.path(SAVEPATH, paste0(data_label, "_PATHWAY_RRA.txt")))
        }
        return(other_table)
    }
    # test each gene separately ####
    tabs <- list()
    for (target_gene in target_gene_list) {
        if (!target_gene %in% rownames(scalef)) {
            warning("Gene ", target_gene, " not in the expression matrix; skipped.",
                call. = FALSE
            )
            next
        }
        message("Testing gene  ", target_gene, " ...")
        tabs[[target_gene]] <- run_rra(scalef[target_gene, ])
        if (!is.null(SAVEPATH)) {
            save_table(tabs[[target_gene]], file.path(
                SAVEPATH,
                paste0(data_label, "_", target_gene, "_RRA.txt")
            ))
        }
    }
    stack_tables(tabs, "target_gene")
}
