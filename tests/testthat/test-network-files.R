test_that("saving a multilayer writes the multiplex and bipartite edge lists", {
    with_saved_toy_network(function(hummus, folder) {
        expect_setequal(list.files(folder, recursive = TRUE), c(
            "multiplex/TF/edges.tsv", "multiplex/peaks/edges.tsv", "multiplex/RNA/edges.tsv",
            "bipartite/tf_peaks.tsv", "bipartite/peaks_rna.tsv"
        ))
        expect_identical(readLines(file.path(folder, "multiplex/RNA/edges.tsv")), "G1\tG2")
        expect_identical(readLines(file.path(folder, "bipartite/tf_peaks.tsv")), c("T1\tP1", "T2\tP2"))
    })
})

test_that("ATAC network construction names missing optional packages", {
    packages <- c("cicero", "monocle3")
    missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
    skip_if(!length(missing), "Cicero and Monocle3 are both installed")

    hummus <- Initiate_Hummus_Object(list(RNA = matrix(1)))
    expect_error(
        compute_atac_peak_network(hummus, method = "cicero"),
        paste0("Cicero analysis requires the following R packages: ", paste(missing, collapse = ", ")),
        fixed = TRUE
    )
})
