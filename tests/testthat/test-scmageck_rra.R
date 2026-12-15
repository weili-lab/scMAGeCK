test_that("scmageck_rra tests every gene and returns one table", {
    d <- simulate_seurat()
    res <- suppressMessages(scmageck_rra(d$barcode, d$obj, GENE = "F1,F2",
        NEGCTRL = "NTC"))
    expect_s3_class(res, "data.frame")
    expect_identical(colnames(res)[1:2], c("target_gene", "Row.names"))
    expect_setequal(unique(res$target_gene), c("F1", "F2"))
    f1 <- res[res$target_gene == "F1", ]
    expect_identical(f1$Row.names[which.min(f1$p.low)], "G1")
})

test_that("scmageck_rra writes no files unless SAVEPATH is set", {
    d <- simulate_seurat()
    wd <- withr::local_tempdir()
    withr::local_dir(wd)
    suppressMessages(scmageck_rra(d$barcode, d$obj, GENE = "F1"))
    expect_length(list.files(wd, recursive = TRUE), 0)
    out <- file.path(wd, "out", "nested")
    suppressMessages(scmageck_rra(d$barcode, d$obj, GENE = "F1",
        LABEL = "x", SAVEPATH = out))
    expect_true(file.exists(file.path(out, "x_F1_RRA.txt")))
})

test_that("scmageck_rra handles missing genes", {
    d <- simulate_seurat()
    expect_warning(res <- suppressMessages(scmageck_rra(d$barcode, d$obj,
        GENE = "F1,NOPE")), "NOPE")
    expect_setequal(unique(res$target_gene), "F1")
    expect_error(suppressMessages(scmageck_rra(d$barcode, d$obj,
        GENE = "F1,NOPE", PATHWAY = TRUE)), "NOPE")
    expect_error(scmageck_rra(d$barcode, d$obj, GENE = "F1",
        ASSIGNMETHOD = "bogus"), "should be one of")
})

test_that("scmageck_rra tests gene signatures", {
    d <- simulate_seurat()
    gmt <- withr::local_tempfile(fileext = ".gmt")
    writeLines(c("SIG_A\tna\tF1\tF2\tF3", "SIG_B\tna\tF4\tF5"), gmt)
    res <- suppressMessages(scmageck_rra(d$barcode, d$obj, SIGNATURE = gmt))
    expect_identical(colnames(res)[1], "gene_set")
    expect_setequal(unique(res$gene_set), c("SIG_A", "SIG_B"))
})

test_that("deprecated RRA arguments warn", {
    d <- simulate_seurat()
    expect_warning(suppressMessages(scmageck_rra(d$barcode, d$obj,
        GENE = "F1", RRAPATH = "RRA")), "RRAPATH")
    expect_warning(suppressMessages(scmageck_rra(d$barcode, d$obj,
        GENE = "F1", KEEPTMP = TRUE)), "KEEPTMP")
})
