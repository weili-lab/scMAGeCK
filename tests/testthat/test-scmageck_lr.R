test_that("scmageck_lr runs on a Seurat v5 object and writes no files", {
    d <- simulate_seurat()
    expect_s4_class(d$obj[["RNA"]], "Assay5")
    wd <- withr::local_tempdir()
    withr::local_dir(wd)
    set.seed(1)
    res <- suppressMessages(scmageck_lr(d$barcode, d$obj, NEGCTRL = "NTC",
        PERMUTATION = 20, GENE_FRAC = 0.1))
    expect_named(res, c("score", "pvalue", "regression_matrix"))
    expect_true("G1" %in% res$score$Perturbedgene)
    expect_true("F1" %in% colnames(res$score))
    g1 <- res$score[res$score$Perturbedgene == "G1", "F1"]
    expect_lt(g1, 0)
    expect_length(list.files(wd, recursive = TRUE), 0)
})

test_that("scmageck_lr saves results when SAVEPATH is set", {
    d <- simulate_seurat()
    # a directory that does not exist yet is created
    out <- file.path(withr::local_tempdir(), "new", "dir")
    set.seed(1)
    suppressMessages(scmageck_lr(d$barcode, d$obj, NEGCTRL = "NTC",
        PERMUTATION = 5, GENE_FRAC = 0.1, LABEL = "x", SAVEPATH = out))
    expect_setequal(list.files(out), c("x_score.txt", "x_score_pval.txt"))
})
