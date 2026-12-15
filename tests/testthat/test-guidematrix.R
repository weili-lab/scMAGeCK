test_that("guidematrix_to_triplet gives a barcode table with genes", {
    d <- simulate_seurat()
    cells <- colnames(d$obj)[1:3]
    m <- matrix(c(3, 0, 2, 0, 5, 1), nrow = 2, byrow = TRUE,
        dimnames = list(c("sgA", "sgB"), cells))
    map <- c(sgA = "GENE_A", sgB = "GENE_B")
    res <- guidematrix_to_triplet(m, d$obj, guide_to_gene = map)
    expect_identical(colnames(res),
        c("cell", "barcode", "gene", "read_count", "umi_count"))
    expect_identical(nrow(res), 4L)
    expect_identical(res$gene, unname(map[res$barcode]))
    expect_identical(res$cell, cells[c(1, 2, 3, 3)])
    sparse <- guidematrix_to_triplet(Matrix::Matrix(m, sparse = TRUE),
        d$obj, guide_to_gene = data.frame(barcode = names(map), gene = map))
    expect_equal(sparse, res)
    expect_message(own <- guidematrix_to_triplet(m, d$obj), "own target")
    expect_identical(own$gene, own$barcode)
    expect_error(guidematrix_to_triplet(m, d$obj, guide_to_gene = map[1]),
        "sgB")
    colnames(m) <- c("x", "y", "z")
    expect_error(guidematrix_to_triplet(m, d$obj), "do not match")
})
