test_that("dense and sparse inputs give the same grouped sums without attaching Matrix", {
    expect_false("package:Matrix" %in% search())
    counts <- matrix(
        c(1, 0, 3, 4, 5, 6, 0, 8), ncol = 2L,
        dimnames = list(NULL, c("feature_1", "feature_2"))
    )
    groups <- c("B", "A", "B", "A")
    expected <- matrix(
        c(4, 4, 14, 5), ncol = 2L,
        dimnames = list(c("A", "B"), colnames(counts))
    )

    for (input in list(counts, Matrix::Matrix(counts, sparse = TRUE))) {
        result <- aggregate_matrix(input, groups, fun = "sum")
        expect_equal(as.matrix(result), expected)
        expect_identical(attr(result, "crosswalk"), c("A", "B"))
    }
})
