# Fixture: peaks chr1-100-200 and chr1-300-400; genes G1 and G2 start at 100 and 300.
peak_gene_links <- function(hummus) {
    links <- hummus@multilayer@bipartites$atac_rna@network
    sort(paste(links$gene, links$peak))
}

test_that("peak-gene links follow the distance window around each TSS", {
    hummus <- make_test_hummus()

    near <- bipartite_peaks2genes(hummus, upstream = 0, downstream = 0)
    bipartite <- near@multilayer@bipartites$atac_rna
    expect_identical(bipartite@multiplex_left, "RNA")
    expect_identical(bipartite@multiplex_right, "peaks")
    expect_named(bipartite@network, c("gene", "peak"))
    expect_identical(peak_gene_links(near), c("G1 chr1-100-200", "G2 chr1-300-400"))

    wide <- bipartite_peaks2genes(hummus, upstream = 1000, downstream = 1000)
    expect_identical(peak_gene_links(wide), c(
        "G1 chr1-100-200", "G1 chr1-300-400", "G2 chr1-100-200", "G2 chr1-300-400"
    ))
})

test_that("peak-gene links need an annotated chromatin assay", {
    hummus <- Initiate_Hummus_Object(list(RNA = matrix(1), peaks = matrix(1)))
    expect_error(bipartite_peaks2genes(hummus), "not a ChromatinAssay")
    expect_error(bipartite_peaks2genes(make_test_hummus(), peak_assay = "ATAC"), "peak assay is not present")
})

test_that("bipartites are passed to hummuspy with their file names and layers", {
    with_saved_toy_network(function(hummus, folder) {
        bipartites <- format_bipartites_names(hummus)

        expect_named(bipartites, c("tf_peaks.tsv", "peaks_rna.tsv"))
        expect_identical(bipartites$tf_peaks.tsv, list(multiplex_right = "peaks", multiplex_left = "TF"))
        expect_identical(bipartites$peaks_rna.tsv, list(multiplex_right = "RNA", multiplex_left = "peaks"))
    })
})
