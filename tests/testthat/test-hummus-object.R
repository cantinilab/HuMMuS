two_cell_counts <- function(features, cells) {
    Matrix::sparseMatrix(
        i = c(1L, 2L, 2L), j = c(1L, 1L, 2L), x = c(1, 2, 3),
        dims = c(2L, 2L), dimnames = list(features, cells)
    )
}

make_test_rna <- function(cells) {
    counts <- two_cell_counts(c("G1", "G2"), cells)
    SeuratObject::CreateSeuratObject(
        counts = SeuratObject::CreateAssay5Object(counts), assay = "RNA"
    )
}

make_test_peaks <- function(cells) {
    counts <- two_cell_counts(c("chr1:100-200", "chr1:300-400"), cells)
    peaks <- Signac::CreateChromatinAssay(counts = counts, sep = c(":", "-"))
    annotation <- methods::slot(peaks, "ranges")
    S4Vectors::mcols(annotation) <- S4Vectors::DataFrame(
        gene_name = c("G1", "G2"), gene_id = c("g1", "g2"),
        gene_biotype = "protein_coding", type = "exon", tx_id = c("tx1", "tx2")
    )
    # Populate the fixture directly because Signac 1.17's annotation setter fails on Bioconductor 3.22.
    methods::slot(peaks, "annotation") <- annotation
    peaks
}

test_that("paired Seurat v5 assays and peak annotation are preserved", {
    cells <- c("cell1", "cell2")
    seurat <- make_test_rna(cells)
    peaks <- make_test_peaks(cells)
    seurat[["peaks"]] <- peaks

    hummus <- Initiate_Hummus_Object(seurat)

    expect_true(methods::validObject(hummus))
    expect_identical(DefaultAssay(hummus), "RNA")
    expect_s4_class(hummus[["RNA"]], "Assay5")
    expect_s4_class(hummus[["peaks"]], "ChromatinAssay")
    expect_identical(colnames(hummus[["RNA"]]), cells)
    expect_identical(colnames(hummus[["peaks"]]), cells)
    expect_equal(SeuratObject::LayerData(hummus[["RNA"]], layer = "counts"),
                 SeuratObject::LayerData(seurat[["RNA"]], layer = "counts"))
    expect_identical(Signac::Annotation(hummus[["peaks"]]), Signac::Annotation(peaks))
})

test_that("unpaired Seurat v5 assays retain distinct cells when raw barcodes overlap", {
    rna <- make_test_rna(c("shared", "rna_only"))
    peaks <- make_test_peaks(c("shared", "atac_only"))
    atac <- SeuratObject::CreateSeuratObject(counts = peaks, assay = "peaks")
    seurat <- merge(rna, y = atac, add.cell.ids = c("RNA", "ATAC"), merge.data = FALSE)

    hummus <- Initiate_Hummus_Object(seurat)

    expect_true(methods::validObject(hummus))
    expect_identical(colnames(hummus[["RNA"]]), c("RNA_shared", "RNA_rna_only"))
    expect_identical(colnames(hummus[["peaks"]]), c("ATAC_shared", "ATAC_atac_only"))
    expect_equal(unname(as.matrix(SeuratObject::LayerData(hummus[["peaks"]], layer = "counts"))),
                 unname(as.matrix(SeuratObject::LayerData(peaks, layer = "counts"))))
    expect_identical(Signac::Annotation(hummus[["peaks"]]), Signac::Annotation(peaks))
})

test_that("the bundled Chen example initializes with both assays", {
    example <- new.env(parent = emptyenv())
    utils::data("chen_dataset_subset", package = "HuMMuS", envir = example)

    hummus <- Initiate_Hummus_Object(example$chen_dataset_subset)

    expect_true(methods::validObject(hummus))
    expect_setequal(names(hummus@assays), c("RNA", "peaks"))
    expect_identical(DefaultAssay(hummus), "RNA")
})

test_that("the bundled human motifs and JASPAR2020 produce consistent mappings", {
    motifs <- get_tf2motifs(species = "human")
    mapping <- motifs@tf2motifs

    expect_true(methods::validObject(motifs))
    expect_length(motifs@motifs, 1503L)
    expect_named(mapping, c("motif", "tf"))
    expect_gt(nrow(mapping), 0L)
    expect_setequal(mapping$motif, names(motifs@motifs))
    expect_setequal(mapping$tf, motifs@tfs)
})
