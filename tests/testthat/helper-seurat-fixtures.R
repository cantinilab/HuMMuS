two_cell_counts <- function(features, cells) {
    Matrix::sparseMatrix(
        i = c(1L, 2L, 2L), j = c(1L, 1L, 2L), x = c(1, 2, 3),
        dims = c(2L, 2L), dimnames = list(features, cells)
    )
}

make_test_rna <- function(cells, features = c("G1", "G2")) {
    counts <- Matrix::sparseMatrix(
        i = seq_along(features), j = rep(1L, length(features)), x = 1,
        dims = c(length(features), length(cells)), dimnames = list(features, cells)
    )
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

make_test_hummus <- function(rna_features = c("G1", "G2")) {
    cells <- c("cell1", "cell2")
    seurat <- make_test_rna(cells, rna_features)
    seurat[["peaks"]] <- make_test_peaks(cells)
    Initiate_Hummus_Object(seurat)
}

# Two TFs with a motif each; only T1 is used as an expressed gene in the tests.
toy_motifs_db <- function() {
    methods::new("motifs_db", tf2motifs = data.frame(motif = c("M1", "M2"), tf = c("T1", "T2")),
                 tfs = c("T1", "T2"))
}
