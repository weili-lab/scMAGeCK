test_that("match_cell_names strips a 10x suffix only when needed", {
    expect_identical(scMAGeCK:::match_cell_names(c("a-1", "b-1"),
        c("a-1", "b-1")), c("a-1", "b-1"))
    expect_message(out <- scMAGeCK:::match_cell_names(c("a-1", "b-1"),
        c("a", "b")), "do not match")
    expect_identical(out, c("a", "b"))
    expect_error(suppressMessages(scMAGeCK:::match_cell_names("x-1", "y")),
        "No cell names match")
})

test_that("assign_cell_identity matches barcode names with a -1 suffix", {
    d <- simulate_seurat()
    obj <- d$obj
    obj <- SeuratObject::RenameCells(obj,
        new.names = sub("-1$", "", colnames(obj)))
    res <- suppressMessages(assign_cell_identity(d$barcode, obj))
    expect_false(anyNA(res$gene))
    expect_identical(unname(res$gene[1]), "G1")
    expect_error(assign_cell_identity(d$barcode, obj, ASSIGNMETHOD = "x"),
        "should be one of")
})

test_that("scmageck_best_lambda needs an exact 'gene' metadata column", {
    # `$` on a data frame matches a prefix: a 'geneID' column must not be
    # taken for the guide assignments
    d <- simulate_seurat(n_cells = 60)
    obj <- d$obj
    expect_null(obj@meta.data[["gene"]])
    obj$geneID <- "NTC"
    expect_error(
        suppressWarnings(suppressMessages(scmageck_best_lambda(obj,
            d$barcode, non_target_ctrl = "NTC", lambda_seq = 1,
            pseudogene_num = 20))),
        "No 'gene' column"
    )
})

test_that("scmageck_best_lambda returns a false positive rate per lambda", {
    d <- simulate_seurat(n_cells = 60)
    obj <- suppressMessages(assign_cell_identity(d$barcode, d$obj))
    set.seed(1)
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off())
    res <- suppressWarnings(suppressMessages(scmageck_best_lambda(obj,
        d$barcode, non_target_ctrl = "NTC", lambda_seq = c(0.01, 1),
        pseudogene_num = 20)))
    expect_identical(colnames(res), c("fp", "log10(lambda)"))
    expect_identical(nrow(res), 2L)
    expect_true(all(res$fp >= 0 & res$fp <= 1))
})
