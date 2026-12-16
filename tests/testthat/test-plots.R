test_that("pre_processRDS returns the object with guide assays", {
    d <- simulate_seurat()
    obj <- suppressMessages(pre_processRDS(d$barcode, d$obj))
    expect_s4_class(obj, "Seurat")
    expect_true(all(c("sgRNA", "sgRNA_guides") %in% SeuratObject::Assays(obj)))
    expect_identical(unname(obj$gene[1]), "G1")
    obj2 <- suppressMessages(pre_processRDS(d$barcode, d$obj, scale = FALSE))
    expect_s4_class(obj2, "Seurat")
})

test_that("featurePlot returns ggplot objects", {
    d <- simulate_seurat()
    obj <- suppressMessages(pre_processRDS(d$barcode, d$obj))
    bc <- withr::local_tempfile(fileext = ".txt")
    utils::write.table(d$barcode, bc, sep = "\t", quote = FALSE,
        row.names = FALSE)
    expect_s3_class(suppressMessages(featurePlot(obj, TYPE = "Dis",
        BARCODE = bc)), "ggplot")
    expect_s3_class(suppressMessages(featurePlot(obj, TYPE = "Vln",
        GENE = "F1", sgRNA = "G1")), "ggplot")
    expect_error(featurePlot(obj, TYPE = "bogus"), "should be one of")
})

test_that("selectPlot uses QUALITY for the number of cells", {
    rra <- data.frame(Row.names = c("A", "B"), p.low = c(0.001, 0.5),
        p.high = c(0.9, 0.4), FDR.low = c(0.01, 0.9), FDR.high = c(1, 0.8),
        goodsgrna.low = c(5L, 50L), goodsgrna.high = c(5L, 50L))
    lab <- function(q) {
        p <- selectPlot(RRA_re1 = rra, CUTOFF = 0.05, QUALITY = q, TYPE = "rra")
        as.character(p$data[p$data$markers == "A", "FDR"])
    }
    expect_identical(lab(10), "other")
    expect_identical(lab(3), "<=0.05")
})

test_that("selectPlot plots LR results", {
    d <- simulate_seurat()
    set.seed(1)
    lr <- suppressMessages(scmageck_lr(d$barcode, d$obj, "NTC",
        PERMUTATION = 20, GENE_FRAC = 0.1))
    p <- selectPlot(GENE = "F1", lr_result = lr, TYPE = "lr")
    expect_s3_class(p, "ggplot")
    # one bar per perturbed gene; the NegCtrl intercept is not a perturbation
    expect_setequal(as.character(p$data$sgRNA),
        setdiff(rownames(lr$score), "NegCtrl"))
    # G1 lowers F1
    expect_identical(as.character(p$data$sgRNA[1]), "G1")
    p2 <- selectPlot(GENE = "F1,F2", lr_result = lr, TYPE = "lr", CUTOFF = 1)
    expect_s3_class(p2, "ggplot")
    expect_false("NegCtrl" %in% p2$data$sgRNA)
    expect_message(selectPlot(GENE = "NOPE", lr_result = lr, TYPE = "lr"),
        "couldn't be found")
})
