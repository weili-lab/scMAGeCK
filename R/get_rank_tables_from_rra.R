# Robust rank aggregation (RRA) of cells into their target genes.
#
# rankexp: named numeric vector of expression values, one per cell.
# bc_dox_u: data frame of cell assignments with rownames = cell names and
#   columns "barcode" and "gene". A gene entry may list several genes
#   separated by commas.
# pcutoff: percentile cutoff used for the RRA score.
# negctrlgenelist: genes whose cells form the negative-control null; NULL
#   uses a uniform null.
# negsel, possel: test for decreased (low) and increased (high) expression.
#
# Returns a data frame with one row per gene and the columns
# items_in_group, lo_value, p, FDR and goodsgrna, suffixed .low and .high
# when both directions are tested; NULL if fewer than 3 cells are assigned.
get_rank_tables_from_rra <- function(
    rankexp, bc_dox_u, pcutoff = 0.3,
    negctrlgenelist = "NonTargetingControlGuideForHuman", negsel = TRUE,
    possel = TRUE
) {
    rankexp <- rankexp[names(rankexp) %in% rownames(bc_dox_u) &
        !is.na(bc_dox_u[names(rankexp), "barcode"])]
    if (length(rankexp) < 3) {
        message("Cannot find enough cells; skipped.")
        return(NULL)
    }
    rankexp <- sort(rankexp)
    guide <- bc_dox_u[names(rankexp), "barcode"]
    gene <- as.character(bc_dox_u[names(rankexp), "gene"])
    # item names as used by MAGeCK; they set the order of the control null
    item_name <- paste(guide, seq_along(guide), sep = "_r")

    # group membership: a cell belongs to every gene listed in its entry
    gene_split <- strsplit(gene, ",", fixed = TRUE)
    member_gene <- unlist(gene_split)
    group_name <- unique(member_gene)
    member_item <- rep(seq_along(gene_split), lengths(gene_split))
    member_group <- match(member_gene, group_name)

    control_items <- integer(0)
    skip_group <- rep(FALSE, length(group_name))
    if (!is.null(negctrlgenelist)) {
        control_items <- which(gene %in% negctrlgenelist)
        control_items <- control_items[order(item_name[control_items],
            method = "radix"
        )]
        skip_group <- group_name %in% negctrlgenelist
        if (length(control_items) == 0) {
            warning("No cells of the negative control gene(s) ",
                paste(negctrlgenelist, collapse = ", "),
                " found; using a uniform null distribution.",
                call. = FALSE
            )
        }
    }

    run_one <- function(values) {
        res <- rra_core(
            values, member_item, member_group, length(group_name),
            control_items, skip_group, pcutoff, 10000L
        )
        # genes made only of control cells are not reported
        keep <- res$controlsgs < res$items_in_group
        # values are rounded as in the RRA output file of earlier versions
        frame <- data.frame(
            items_in_group = res$items_in_group,
            lo_value = as.numeric(sprintf("%.4e", res$lo_value)),
            p = as.numeric(sprintf("%.4e", res$p)),
            FDR = as.numeric(sprintf("%f", res$FDR)),
            goodsgrna = res$goodsgrna, row.names = group_name
        )[keep, ]
        frame[order(frame$lo_value), ]
    }
    if (negsel) {
        frame_l <- run_one(unname(rankexp))
    }
    if (possel) {
        frame_h <- run_one(-unname(rankexp))
    }
    if (negsel && !possel) {
        return(frame_l)
    }
    if (!negsel && possel) {
        return(frame_h)
    }
    merge(frame_l, frame_h, by = 0, suffixes = c(".low", ".high"))
}
