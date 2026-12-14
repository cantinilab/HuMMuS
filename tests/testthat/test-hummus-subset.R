test_that("[[ returns assays and names the available ones for unknown names", {
    hummus <- make_test_hummus()

    expect_s4_class(hummus[["RNA"]], "Assay5")
    expect_error(hummus[["not_an_assay"]], "not_an_assay.*not found in this HuMMuS object\\. Available assays:.*RNA.*peaks")
    expect_error(hummus[[99L]], "Invalid integer indexing")
    expect_error(hummus[[TRUE]], "'i' must be a character vector", fixed = TRUE)
})

test_that("printing a HuMMuS object counts its features, cells and assays", {
    hummus <- add_network(make_test_hummus(), data.frame(source = "G1", target = "G2"),
                          "net", "RNA", verbose = 0)

    output <- paste(capture.output(show(hummus)), collapse = "\n")

    expect_match(output, "1  multiplex networks", fixed = TRUE)
    expect_match(output, "4 features across 2 samples within 2 assays", fixed = TRUE)
    expect_match(output, "Active assay: RNA (2 features, 0 variable features)", fixed = TRUE)
    expect_match(output, "1 other assay present: peaks", fixed = TRUE)
})
