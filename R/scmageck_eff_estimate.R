scmageck_eff_estimate <- function(rds_object, bc_frame = NULL, perturb_gene, non_target_ctrl,
    perturb_target_gene = NULL,
    scale_factor = 3,
    target_gene_min = 10,
    target_gene_max = 500,
    assay_for_cor = NULL,
    subset_rds = TRUE,
    scale_score = TRUE,
    perturb_gene_exp_id_list = NULL,
    lambda = 0,
    background_correction = FALSE,
    use_perturb_exp = TRUE,
    logfc.threshold = 0.1,
    assay = NULL,
    log_base = 2) {
    # read the Seurat or SingleCellExperiment object
    rds_object <- .sc_load(rds_object, arg = "rds_object")
    if (!is.null(assay_for_cor)) {
        warning("assay_for_cor is deprecated; use assay instead.", call. = FALSE)
        assay <- assay %||% assay_for_cor
    }
    # NULL: the default assay of a Seurat object, "logcounts" for a
    # SingleCellExperiment
    .sc_check_assay(rds_object, assay)

    bc_frame <- .read_barcode(bc_frame, rds_object)
    bc_frame$cell <- match_cell_names(bc_frame$cell, colnames(rds_object))
    # only consider cells that contains perturbed gene or negative controls
    bc_frame$gene <- as.character(bc_frame$gene) # convert to string in cases this is a factor
    bc_subset <- subset(bc_frame, gene %in% c(perturb_gene, non_target_ctrl))


    rds_used <- rds_object
    if (subset_rds) {
        rds_object <- assign_cell_identity(bc_subset, rds_object, ASSIGNMETHOD = "largest")
        meta_gene <- .sc_meta(rds_object)[["gene"]]
        rds_used <- .sc_subset_cells(
            rds_object,
            colnames(rds_object)[meta_gene %in% c(perturb_gene, non_target_ctrl)]
        )
        # rds_used$gene=as.character(rds_used$gene) # convert to character
    }
    target_gene_results_list <- list()
    if (is.null(perturb_target_gene)) {
        # return the frame of target gene
        message("Target gene list not provided. Search for target gene list..")
        if (!is.null(perturb_gene_exp_id_list)) {
            if (length(perturb_gene_exp_id_list) != length(perturb_gene)) {
                stop("perturb_gene_exp_id_list parameter should have the same length as perturb_gene.")
            }
        }
        for (gl_pt_i in seq_along(perturb_gene)) {
            gl_pt <- perturb_gene[gl_pt_i]
            message("Search for ", gl_pt, " target genes..")
            perturb_gene_exp_id <- NULL
            if (!is.null(perturb_gene_exp_id_list)) {
                perturb_gene_exp_id <- perturb_gene_exp_id_list[gl_pt_i]
            }

            perturbed_target_gene_list <- select_target_gene(rds_used, bc_subset, gl_pt, non_target_ctrl,
                min_gene_num = target_gene_min,
                max_gene_num = target_gene_max,
                logfc.threshold = logfc.threshold,
                assay = assay,
                log_base = log_base
            )
            if (use_perturb_exp == FALSE) { # if we do not want to use the perturbed gene expression in calculation
                tgls <- perturbed_target_gene_list$target_gene_list
                if (is.null(perturb_gene_exp_id)) {
                    tgls <- tgls[tgls != gl_pt]
                } else {
                    tgls <- tgls[tgls != perturb_gene_exp_id]
                }
                perturbed_target_gene_list$target_gene_list <- tgls
            }
            perturb_target_gene <- c(perturb_target_gene, perturbed_target_gene_list$target_gene_list)
            target_gene_results_list[[gl_pt]] <- perturbed_target_gene_list
        }
    }
    # use lr for initial estimation
    message("Using scmageck_lr for initial beta score estimation...")
    # browser()
    # the "data" layer of a Seurat assay; SLOT does not apply to a
    # SingleCellExperiment, which uses `assay` (default "logcounts")
    lr_res <- scmageck_lr(bc_subset, rds_used, non_target_ctrl,
        SELECT_GENE = perturb_target_gene, LABEL = "targetgene_lr", PERMUTATION = 100, SLOT = "data",
        assay = assay
    )


    lr_score <- lr_res[[1]]
    lr_score_pval <- lr_res[[2]]

    lr_xmat <- lr_res$regression_matrix$Xmat # this is an indication matrix {single-cell (rows) * sgRNAs/genes (columns)}
    lr_ymat <- lr_res$regression_matrix$Ymat # this is a expression matrix {single-cell (rows) * target genes (columns)}

    lr_score_fix <- lr_score[, -1]


    #
    message("Performing quadratic optimizaiton...")

    # full test
    tr_y <- as.matrix(lr_ymat)
    tr_x <- as.matrix(lr_xmat)
    tr_score <- as.matrix(lr_score_fix)

    # browser()

    tr_x_vec <- as.vector(tr_x)

    # tr_x_mask=tr_x
    # tr_x_mask[,'NegCtrl']=0 # set neg ctrl column to zero so they don't get udpated
    # tr_x_mask_vector=as.vector(tr_x_mask)

    # opres<-optim(tr_x_vec,obj_func,gr=obj_funct_d,method='L-BFGS-B',
    #             lower=rep(0,length(tr_x_vec)),
    #             upper = rep(scale_factor,length(tr_x_vec)),
    #             Y=tr_y,beta_score=tr_score,X_ncol=ncol(tr_x),maskv=tr_x_mask_vector)

    # tr_x_update=matrix(opres$par,ncol=ncol(tr_x))
    # rownames(tr_x_update)=rownames(tr_x)
    # colnames(tr_x_update)=colnames(tr_x)

    if (background_correction) {
        tr_y <- scmageck_correct_bg_exp(rds_used, tr_x, tr_y)
        tr_score["NegCtrl", ] <- 0 # set the beta score of neg control to zero, as the background exp has been corrected
    }
    tr_x_update <- scmageck_optim_core(tr_x, tr_y, tr_score, scale_factor = scale_factor, lambda = lambda)

    tr_x_update <- tr_x_update / scale_factor
    # scale
    if (scale_score == TRUE) {
        for (gl_pt in perturb_gene) {
            if (gl_pt %in% colnames(tr_x_update)) {
                max_score <- max(tr_x_update[, gl_pt])
                if (max_score < 0.01) {
                    warning("The maximum score for a gene ", gl_pt, " is too small (<0.01). No scaling is applied to the corresponding scores.")
                    max_score <- 1.0
                }
                tr_x_update[, gl_pt] <- tr_x_update[, gl_pt] / max_score
            } else {
                warning(gl_pt, " not in the list of scores to be scaled. Skip..")
            }
        }
    }
    eff_estimate <- tr_x_update[, perturb_gene]

    rds_used <- .sc_add_meta(rds_used, eff_estimate, paste(perturb_gene, "eff", sep = "_"))


    optimization_matrix <- list(tr_x = tr_x, tr_y = tr_y, beta_score = tr_score)
    return(list(
        eff_matrix = tr_x_update[, colnames(tr_x_update) != "NegCtrl"],
        rds = rds_used,
        optimization_matrix = optimization_matrix,
        target_gene_search_result = target_gene_results_list
    ))
}
TRUE
