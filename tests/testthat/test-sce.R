# SingleCellExperiment input gives the same results as the equivalent
# Seurat object.

test_that("scmageck_rra gives the same results for Seurat and SCE input", {
    d <- simulate_seurat()
    sce <- seurat_to_sce(d$obj)
    # log-normalized values: log2 logcounts rank cells like Seurat's ln data
    set.seed(1)
    r_seurat <- quietly(scmageck_rra(d$barcode, d$obj, "F1", NEGCTRL = "NTC",
        SLOT = "data"))
    set.seed(1)
    r_sce <- quietly(scmageck_rra(d$barcode, sce, "F1", NEGCTRL = "NTC"))
    expect_identical(r_sce, r_seurat)
    # scaled values in a named assay
    set.seed(1)
    r_seurat <- quietly(scmageck_rra(d$barcode, d$obj, "F1", NEGCTRL = "NTC"))
    set.seed(1)
    r_sce <- quietly(scmageck_rra(d$barcode, sce, "F1", NEGCTRL = "NTC",
        assay = "scaled"))
    expect_identical(r_sce, r_seurat)
    expect_lt(r_sce$p.low[r_sce$Row.names == "G1"], 0.05)
})

test_that("scmageck_lr on SCE matches Seurat up to the log base", {
    d <- simulate_seurat()
    sce <- seurat_to_sce(d$obj)
    set.seed(1)
    l_seurat <- quietly(scmageck_lr(d$barcode, d$obj, "NTC", PERMUTATION = 20,
        GENE_FRAC = 0.1, SLOT = "data"))
    set.seed(1)
    l_sce <- quietly(scmageck_lr(d$barcode, sce, "NTC", PERMUTATION = 20,
        GENE_FRAC = 0.1))
    # log2 values are ln values / log(2): the coefficients scale the same way
    expect_equal(as.matrix(l_sce$score[, -1]),
        as.matrix(l_seurat$score[, -1]) / log(2))
    expect_identical(l_sce$pvalue, l_seurat$pvalue)
})

test_that("BARCODE = NULL reads guide counts from altExp(sce, 'sgRNA')", {
    d <- simulate_seurat()
    sce <- add_guide_altexp(seurat_to_sce(d$obj), d$barcode)
    set.seed(1)
    r_table <- quietly(scmageck_rra(d$barcode, sce, "F1", NEGCTRL = "NTC"))
    set.seed(1)
    r_object <- quietly(scmageck_rra(RDS = sce, GENE = "F1", NEGCTRL = "NTC"))
    expect_identical(r_object, r_table)
    set.seed(1)
    l_table <- quietly(scmageck_lr(d$barcode, sce, "NTC", PERMUTATION = 5,
        GENE_FRAC = 0.1))
    set.seed(1)
    l_object <- quietly(scmageck_lr(RDS = sce, NEGCTRL = "NTC",
        PERMUTATION = 5, GENE_FRAC = 0.1))
    expect_identical(l_object$score, l_table$score)
})

test_that("BARCODE = NULL reads assignments made by assign_cell_identity", {
    d <- simulate_seurat()
    for (obj in list(d$obj, seurat_to_sce(d$obj))) {
        assigned <- quietly(assign_cell_identity(d$barcode, obj,
            ASSIGNMETHOD = "largest"))
        set.seed(1)
        r_table <- quietly(scmageck_rra(d$barcode, obj, "F1", NEGCTRL = "NTC",
            SLOT = "data"))
        set.seed(1)
        r_object <- quietly(scmageck_rra(RDS = assigned, GENE = "F1",
            NEGCTRL = "NTC", SLOT = "data"))
        expect_identical(r_object, r_table)
    }
})

test_that("assign_cell_identity writes colData columns of an SCE", {
    d <- simulate_seurat()
    sce <- quietly(assign_cell_identity(d$barcode, seurat_to_sce(d$obj)))
    expect_s4_class(sce, "SingleCellExperiment")
    cd <- SummarizedExperiment::colData(sce)
    expect_true(all(c("gene", "sgrna", "umi_count") %in% colnames(cd)))
    expect_identical(cd$gene, d$barcode$gene[match(colnames(sce),
        d$barcode$cell)])
})

test_that("scmageck_eff_estimate on Seurat input is unchanged", {
    # target genes found by scMAGeCK 0.99.3, before the accessor layer
    d <- simulate_seurat()
    set.seed(1)
    e <- quietly(scmageck_eff_estimate(d$obj, d$barcode, "G1", "NTC"))
    expect_identical(e$target_gene_search_result$G1$target_gene_list,
        c("F1", "F45", "F27", "F39", "F38", "F4", "F17", "F41", "F29",
          "F2", "F40", "F9", "F53", "F50", "F36", "F55", "F23", "F35",
          "F25", "F20", "F37", "F8", "F44", "F6"))
    expect_equal(sum(e$eff_matrix * seq_along(e$eff_matrix)), 364.368,
        tolerance = 1e-6)
})

test_that("scmageck_eff_estimate gives the same scores for Seurat and SCE", {
    d <- simulate_seurat()
    set.seed(1)
    e_seurat <- quietly(scmageck_eff_estimate(d$obj, d$barcode, "G1", "NTC"))
    for (log_base in c(2, exp(1))) {
        set.seed(1)
        e_sce <- quietly(scmageck_eff_estimate(seurat_to_sce(d$obj, log_base),
            d$barcode, "G1", "NTC", log_base = log_base))
        expect_identical(e_sce$target_gene_search_result$G1$target_gene_list,
            e_seurat$target_gene_search_result$G1$target_gene_list)
        expect_equal(e_sce$eff_matrix, e_seurat$eff_matrix, tolerance = 1e-6)
    }
    # the scores are returned in colData of the (subsetted) SCE
    expect_s4_class(e_sce$rds, "SingleCellExperiment")
    expect_equal(e_sce$rds$G1_eff, unname(e_seurat$rds$G1_eff),
        tolerance = 1e-6)
    # cells of G1 score higher than controls
    expect_gt(mean(e_sce$rds$G1_eff[e_sce$rds$gene == "G1"]),
        mean(e_sce$rds$G1_eff[e_sce$rds$gene == "NTC"]))
})

test_that("background correction uses colLabels and reducedDim of an SCE", {
    d <- simulate_seurat()
    obj <- d$obj
    clusters <- factor(rep(c("a", "b"), length.out = ncol(obj)))
    emb <- matrix(stats::rnorm(ncol(obj) * 2), ncol = 2,
        dimnames = list(colnames(obj), c("umap_1", "umap_2")))
    Seurat::Idents(obj) <- stats::setNames(clusters, colnames(obj))
    obj[["umap"]] <- Seurat::CreateDimReducObject(embeddings = emb,
        key = "umap_", assay = "RNA")
    sce <- seurat_to_sce(obj)
    SingleCellExperiment::colLabels(sce) <- clusters
    colnames(emb) <- c("UMAP1", "UMAP2")
    SingleCellExperiment::reducedDim(sce, "UMAP") <- emb
    set.seed(1)
    e_seurat <- quietly(scmageck_eff_estimate(obj, d$barcode, "G1", "NTC",
        background_correction = TRUE))
    set.seed(1)
    e_sce <- quietly(scmageck_eff_estimate(sce, d$barcode, "G1", "NTC",
        background_correction = TRUE))
    expect_equal(e_sce$eff_matrix, e_seurat$eff_matrix, tolerance = 1e-6)
    # without labels the correction stops with a clear error
    expect_error(quietly(scmageck_eff_estimate(seurat_to_sce(d$obj),
        d$barcode, "G1", "NTC", background_correction = TRUE)),
        "clustering assignments")
})

test_that("scmageck_best_lambda accepts an SCE", {
    d <- simulate_seurat()
    obj <- quietly(assign_cell_identity(d$barcode, d$obj))
    sce <- quietly(assign_cell_identity(d$barcode, seurat_to_sce(d$obj)))
    grDevices::pdf(NULL)
    withr::defer(grDevices::dev.off())
    set.seed(1)
    f_seurat <- quietly(scmageck_best_lambda(obj, d$barcode, "NTC",
        lambda_seq = c(0.01, 1)))
    set.seed(1)
    f_sce <- quietly(scmageck_best_lambda(sce, d$barcode, "NTC",
        lambda_seq = c(0.01, 1)))
    expect_equal(f_sce, f_seurat)
})

test_that("assay_for_cor is a deprecated alias of assay", {
    d <- simulate_seurat()
    set.seed(1)
    expect_warning(e_old <- suppressMessages(scmageck_eff_estimate(d$obj,
        d$barcode, "G1", "NTC", assay_for_cor = "RNA")), "deprecated")
    set.seed(1)
    e_new <- quietly(scmageck_eff_estimate(d$obj, d$barcode, "G1", "NTC",
        assay = "RNA"))
    expect_identical(e_old$eff_matrix, e_new$eff_matrix)
})

test_that("unsupported input and missing data give clear errors", {
    d <- simulate_seurat()
    sce <- seurat_to_sce(d$obj)
    expect_error(scmageck_rra(d$barcode, list(), "F1"),
        "Seurat or SingleCellExperiment")
    expect_error(quietly(scmageck_rra(d$barcode, sce, "F1", assay = "nope")),
        "Assay 'nope' not found")
    expect_error(quietly(scmageck_rra(d$barcode, d$obj, "F1", assay = "nope")),
        "Assay 'nope' not found")
    expect_error(quietly(scmageck_rra(RDS = sce, GENE = "F1")),
        "no guide assignments")
    ae_sce <- add_guide_altexp(sce, d$barcode)
    SummarizedExperiment::rowData(
        SingleCellExperiment::altExp(ae_sce, "sgRNA"))$gene <- NULL
    expect_error(quietly(scmageck_rra(RDS = ae_sce, GENE = "F1")),
        "rowData column 'gene'")
    expect_error(featurePlot(sce, TYPE = "Vln", sgRNA = "G1", GENE = "F1"),
        "Seurat objects only")
    expect_error(quietly(pre_processRDS(d$barcode, sce)),
        "Seurat objects only")
})

test_that("SLOT does not override the assay of an SCE", {
    d <- simulate_seurat()
    sce <- seurat_to_sce(d$obj)
    set.seed(1)
    r_default <- quietly(scmageck_rra(d$barcode, sce, "F1", NEGCTRL = "NTC"))
    set.seed(1)
    r_slot <- quietly(scmageck_rra(d$barcode, sce, "F1", NEGCTRL = "NTC",
        SLOT = "counts", assay = "logcounts"))
    expect_identical(r_slot, r_default)
    set.seed(1)
    l_default <- quietly(scmageck_lr(d$barcode, sce, "NTC", PERMUTATION = 5,
        GENE_FRAC = 0.1))
    set.seed(1)
    l_slot <- quietly(scmageck_lr(d$barcode, sce, "NTC", PERMUTATION = 5,
        GENE_FRAC = 0.1, SLOT = "counts"))
    expect_identical(l_slot$score, l_default$score)
})

test_that("guide counts are read from the 'counts' assay of the sgRNA altExp", {
    d <- simulate_seurat()
    sce <- add_guide_altexp(seurat_to_sce(d$obj), d$barcode)
    set.seed(1)
    r_counts <- quietly(scmageck_rra(RDS = sce, GENE = "F1", NEGCTRL = "NTC"))
    # a transformed assay listed first must not be read as guide counts
    ae <- SingleCellExperiment::altExp(sce, "sgRNA")
    counts <- SummarizedExperiment::assay(ae, "counts")
    SummarizedExperiment::assays(ae) <- list(
        scaled = counts - mean(counts), counts = counts)
    SingleCellExperiment::altExp(sce, "sgRNA") <- ae
    set.seed(1)
    r_two <- quietly(scmageck_rra(RDS = sce, GENE = "F1", NEGCTRL = "NTC"))
    expect_identical(r_two, r_counts)
    SummarizedExperiment::assays(ae) <- list(scaled = counts - mean(counts))
    SingleCellExperiment::altExp(sce, "sgRNA") <- ae
    expect_error(quietly(scmageck_rra(RDS = sce, GENE = "F1")),
        "assay named 'counts'")
})

test_that("scmageck_best_lambda passes log_base on", {
    d <- simulate_seurat()
    obj <- quietly(assign_cell_identity(d$barcode, d$obj))
    # natural-log values, as after Seurat::as.SingleCellExperiment()
    sce <- quietly(assign_cell_identity(d$barcode,
        seurat_to_sce(d$obj, log_base = exp(1))))
    grDevices::pdf(NULL)
    withr::defer(grDevices::dev.off())
    set.seed(1)
    f_seurat <- quietly(scmageck_best_lambda(obj, d$barcode, "NTC",
        lambda_seq = c(0.01, 1)))
    set.seed(1)
    f_sce <- quietly(scmageck_best_lambda(sce, d$barcode, "NTC",
        lambda_seq = c(0.01, 1), log_base = exp(1)))
    expect_equal(f_sce, f_seurat)
})

test_that("without raw counts, GENE_FRAC drops genes that are never above 0", {
    d <- simulate_seurat()
    sce <- seurat_to_sce(d$obj)
    lc <- SummarizedExperiment::assay(sce, "logcounts")
    zero <- Matrix::Matrix(0, nrow = 1, ncol = ncol(lc), sparse = TRUE,
        dimnames = list("ZERO", colnames(lc)))
    with_counts <- SingleCellExperiment::SingleCellExperiment(assays = list(
        counts = rbind(SummarizedExperiment::assay(sce, "counts"), zero),
        logcounts = rbind(lc, zero)))
    no_counts <- SingleCellExperiment::SingleCellExperiment(
        assays = list(logcounts = rbind(lc, zero)))
    set.seed(1)
    l_counts <- quietly(scmageck_lr(d$barcode, with_counts, "NTC",
        PERMUTATION = 5, GENE_FRAC = 0.1))
    set.seed(1)
    l_none <- quietly(scmageck_lr(d$barcode, no_counts, "NTC",
        PERMUTATION = 5, GENE_FRAC = 0.1))
    expect_false("ZERO" %in% colnames(l_none$score))
    # log1p(x) > 0 exactly when x > 0: the same genes as the raw-count filter
    expect_identical(l_none$score, l_counts$score)
    expect_identical(l_none$pvalue, l_counts$pvalue)
})

test_that("current Seurat objects are not updated again", {
    d <- simulate_seurat()
    expect_silent(obj <- scMAGeCK:::.sc_load(d$obj))
    expect_identical(obj, d$obj)
})
