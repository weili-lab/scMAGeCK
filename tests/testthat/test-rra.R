test_that("RRA lo-values match the pure-R reference", {
    set.seed(1)
    d <- simulate_rra_input()
    for (dir in c(1, -1)) {
        values <- dir * d$values
        res <- scMAGeCK:::get_rank_tables_from_rra(values, d$bc,
            negctrlgenelist = NULL, possel = FALSE)
        ref <- rra_reference_lo(values, d$bc[names(values), "gene"])
        # the C++ output is rounded to 5 significant digits
        expect_equal(res$lo_value, unname(signif(ref[rownames(res)], 5)),
            tolerance = 1e-4)
    }
})

test_that("RRA finds the perturbed gene in the right direction", {
    set.seed(2)
    d <- simulate_rra_input(shift = 2)
    res <- scMAGeCK:::get_rank_tables_from_rra(d$values, d$bc,
        negctrlgenelist = "NTC")
    rownames(res) <- res$Row.names
    expect_setequal(res$Row.names, paste0("G", 1:6))  # control gene dropped
    expect_lt(res["G1", "p.low"], 0.01)
    expect_gt(res["G1", "p.high"], 0.5)
    expect_true(all(res$p.low >= 0 & res$p.low <= 1))
    expect_true(all(res$FDR.low >= res$p.low - 1e-6))
})

test_that("RRA cells can belong to several genes", {
    set.seed(3)
    d <- simulate_rra_input(n_genes = 3)
    d$bc$gene[d$bc$gene == "G2"] <- "G2,G3"
    res <- scMAGeCK:::get_rank_tables_from_rra(d$values, d$bc,
        negctrlgenelist = NULL, possel = FALSE)
    expect_equal(res["G3", "items_in_group"], 80L)
    expect_equal(res["G2", "items_in_group"], 40L)
})

test_that("RRA warns when the control gene has no cells", {
    set.seed(4)
    d <- simulate_rra_input(n_genes = 3)
    expect_warning(scMAGeCK:::get_rank_tables_from_rra(d$values, d$bc,
        negctrlgenelist = "missing_control"), "uniform null")
})

test_that("rra_core rejects invalid input", {
    expect_error(scMAGeCK:::rra_core(c(1, NA), 1:2, c(1L, 1L), 1L,
        integer(0), FALSE, 0.3, 10000L), "finite")
    expect_error(scMAGeCK:::rra_core(c(1, 2), 1:2, c(1L, 2L), 1L,
        integer(0), FALSE, 0.3, 10000L), "out of range")
    expect_error(scMAGeCK:::rra_core(c(1, 2), 1:2, c(1L, 1L), 1L,
        integer(0), FALSE, 1.5, 10000L), "max_percentile")
})

test_that("RRA p-values follow set.seed()", {
    set.seed(5)
    d <- simulate_rra_input()
    run <- function(seed) {
        set.seed(seed)
        scMAGeCK:::get_rank_tables_from_rra(d$values, d$bc,
            negctrlgenelist = "NTC")
    }
    a <- run(1)
    expect_identical(run(1), a)
    b <- run(2)
    expect_identical(b$lo_value.low, a$lo_value.low)
    expect_false(identical(b$p.low, a$p.low))
    expect_equal(b$p.low, a$p.low, tolerance = 0.05)
})
