test_that("LR design matrix assigns guides by cell name", {
    d <- simulate_seurat()
    ind <- suppressMessages(scMAGeCK:::frame2indmatrix(d$barcode, d$obj))
    # a cell in the indicator matrix that is not in the expression layer
    extra <- matrix(TRUE, 1, ncol(ind), dimnames = list("ghost", colnames(ind)))
    ind2 <- rbind(extra, ind)
    res <- suppressMessages(scMAGeCK:::single_gene_matrix_regression(d$obj,
        ngctrlgene = "NTC", indmatrix = ind2, high_gene_frac = 0.1))
    Xmat <- res[[1]]
    expect_false("ghost" %in% rownames(Xmat))
    expect_identical(Xmat[, "G1"] == 1, ind[rownames(Xmat), "G1"])
})

test_that("scmageck_rra renames assigned cells like the barcode table", {
    d <- simulate_seurat()
    obj <- SeuratObject::RenameCells(d$obj,
        new.names = sub("-1$", "", colnames(d$obj)))
    # every cell has two guides: no cell is kept by ASSIGNMETHOD = "unique"
    bc <- rbind(d$barcode, transform(d$barcode, barcode = "extra-sg"))
    expect_null(suppressMessages(scmageck_rra(bc, obj, GENE = "F1",
        ASSIGNMETHOD = "unique")))
    res <- suppressMessages(scmageck_rra(d$barcode, obj, GENE = "F1",
        ASSIGNMETHOD = "unique"))
    expect_setequal(res$Row.names, c("G1", "G2", "G3", "G4", "NTC"))
})

test_that("guidematrix_to_triplet accepts a pattern sparse matrix", {
    d <- simulate_seurat()
    cells <- colnames(d$obj)[1:3]
    m <- matrix(c(1, 0, 1, 0, 1, 1), nrow = 2, byrow = TRUE,
        dimnames = list(c("sgA", "sgB"), cells))
    pat <- methods::as(Matrix::Matrix(m != 0, sparse = TRUE), "nMatrix")
    expect_s4_class(pat, "ngCMatrix")
    res <- suppressMessages(guidematrix_to_triplet(pat, d$obj))
    expect_equal(res, suppressMessages(guidematrix_to_triplet(m, d$obj)))
})

test_that("selectPlot picks one target from stacked RRA results", {
    one <- data.frame(Row.names = c("A", "B"), p.low = c(0.001, 0.5),
        p.high = c(0.9, 0.4), FDR.low = c(0.01, 0.9), FDR.high = c(1, 0.8),
        goodsgrna.low = c(50L, 50L), goodsgrna.high = c(50L, 50L))
    stacked <- rbind(cbind(target_gene = "X", one),
        cbind(target_gene = "Y", one))
    expect_error(selectPlot(RRA_re1 = stacked, TYPE = "rra"), "TARGET")
    p <- selectPlot(RRA_re1 = stacked, TYPE = "rra", TARGET = "Y")
    expect_s3_class(p, "ggplot")
    expect_setequal(as.character(p$data$markers), c("A", "B"))
    expect_error(selectPlot(RRA_re1 = stacked, TYPE = "rra", TARGET = "Z"),
        "not found")
})

test_that("featurePlot Den falls back to the summed guide counts", {
    skip_if_not_installed("uwot")
    d <- simulate_seurat()
    obj <- suppressWarnings(suppressMessages(pre_processRDS(d$barcode, d$obj)))
    obj <- suppressWarnings(suppressMessages(Seurat::RunPCA(obj,
        features = rownames(d$obj), npcs = 5, verbose = FALSE)))
    obj <- suppressWarnings(suppressMessages(Seurat::RunUMAP(obj, dims = 1:5,
        n.neighbors = 10, verbose = FALSE)))
    # G1 is in 1/5 of the cells: too few for a density estimate
    # the colours use the requested layer (SLOT), not the default one
    p <- suppressMessages(featurePlot(obj, TYPE = "Den", sgRNA = "G1",
        SLOT = "counts"))
    expect_s3_class(p, "ggplot")
    counts <- SeuratObject::FetchData(obj, "sgrna_G1", layer = "counts")[, 1]
    expect_equal(unname(p$data[[4]]),
        unname(counts[match(rownames(p$data), colnames(obj))]))
    # G1 and G2 together cover 2/5 of the cells: density plot
    p2 <- suppressMessages(featurePlot(obj, TYPE = "Den", sgRNA = "G1,G2"))
    expect_true(any(vapply(p2$layers, function(l) inherits(l$geom,
        "GeomDensity2d"), logical(1))))
})
