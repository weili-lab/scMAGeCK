scmageck_best_lambda <- function(
    rds_object,
    bc_frame,
    non_target_ctrl = "NT",
    lambda_seq = 10^seq(-3, 3, length = 10),
    pseudogene_label = "PSEUDO_GENE",
    pseudogene_num = 250
) {
  if (is.character(rds_object)) {
    message(paste("Reading RDS file:", rds_object))
    rds_object = readRDS(rds_object)
  }
  # ensure the object is compatible with the installed Seurat version
  rds_object = UpdateSeuratObject(rds_object)
  if (is.character(bc_frame)) {
    bc_frame = read.table(bc_frame, header = TRUE, as.is = TRUE)
  }
  bc_frame$cell = match_cell_names(bc_frame$cell, colnames(rds_object))

  # relabel randomly chosen cells that express non-targeting controls as a
  # pseudogene: any effect estimated for it is a false positive
  meta_gene = rds_object@meta.data$gene
  if (is.null(meta_gene)) {
    stop("No 'gene' column in the object metadata; run assign_cell_identity() ",
      "or pre_processRDS() first.")
  }
  meta_gene = as.character(meta_gene)
  ctrl_cells = colnames(rds_object)[!is.na(meta_gene) & meta_gene %in% non_target_ctrl]
  if (length(ctrl_cells) < 2) {
    stop("Fewer than 2 cells are assigned to the non-targeting control ",
      paste(non_target_ctrl, collapse = ", "), ".")
  }
  if (length(ctrl_cells) <= pseudogene_num) {
    warning("Only ", length(ctrl_cells), " control cells; using half of them ",
      "as the pseudogene.", call. = FALSE)
    pseudogene_num = floor(length(ctrl_cells) / 2)
  }
  pseudo_cells = ctrl_cells[sample.int(length(ctrl_cells), pseudogene_num)]
  meta_gene[colnames(rds_object) %in% pseudo_cells] = pseudogene_label
  rds_object = AddMetaData(rds_object, metadata = meta_gene, col.name = "gene")
  bc_frame$gene = ifelse(bc_frame$cell %in% pseudo_cells, pseudogene_label,
    as.character(bc_frame$gene))

  perturb_gene = pseudogene_label
  fp = vapply(lambda_seq, function(lambda) {
    message("lambda = ", lambda)
    eff_object = scmageck_eff_estimate(rds_object, bc_frame, perturb_gene,
      non_target_ctrl, assay_for_cor = "RNA", lambda = lambda)
    meta = eff_object$rds@meta.data
    eff = meta[which(meta$gene == perturb_gene), paste0(perturb_gene, "_eff")]
    # fraction of pseudogene cells classified as knocked out
    mean(eff > 0.5, na.rm = TRUE)
  }, numeric(1))

  fp_combine_df = data.frame(fp = fp, `log10(lambda)` = log10(lambda_seq),
    check.names = FALSE, row.names = as.character(lambda_seq))

  plot(fp_combine_df$`log10(lambda)`, fp_combine_df$fp,
       ylab = "False Positive Rate", xlab = "Log(lambda)")
  graphics::abline(h = 0.10, lty=3, col="blue")

  return(fp_combine_df)
}
