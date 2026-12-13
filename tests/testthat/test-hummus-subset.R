test_that("[[ returns assays and names the available ones for unknown names", {
    hummus <- make_test_hummus()

    expect_s4_class(hummus[["RNA"]], "Assay5")
    expect_error(hummus[["not_an_assay"]], "not_an_assay.*not found in this HuMMuS object\\. Available assays:.*RNA.*peaks")
    expect_error(hummus[[99L]], "Invalid integer indexing")
    expect_error(hummus[[TRUE]], "'i' must be a character vector", fixed = TRUE)
})
