test_that("add_network grows a multiplex and refuses duplicate or disconnected networks", {
    hummus <- Initiate_Hummus_Object(list(RNA = matrix(1)))
    hummus <- add_network(hummus, data.frame(source = "G1", target = "G2"), "net1", "RNA", verbose = 0)

    expect_error(
        add_network(hummus, data.frame(source = "G1", target = "G3"), "net1", "RNA", verbose = 0),
        "Network name already exists"
    )
    expect_error(
        add_network(hummus, data.frame(source = "X1", target = "X2"), "net2", "RNA", verbose = 0),
        "There is no features in common"
    )

    hummus <- add_network(hummus, data.frame(source = "G2", target = "G3"), "net2", "RNA",
                          weighted = TRUE, verbose = 0)
    rna <- hummus@multilayer@multiplex$RNA
    expect_named(rna@networks, c("net1", "net2"))
    expect_setequal(rna@features, c("G1", "G2", "G3"))
    expect_identical(rna@weighted, list(net1 = FALSE, net2 = TRUE))
})

test_that("the TF layer connects a given list of TFs to a fake node", {
    hummus <- compute_tf_network(make_test_hummus(), tfs = c("T1", "T2"), verbose = 0)
    tf_layer <- hummus@multilayer@multiplex$TF

    expect_identical(tf_layer@networks$TF_network,
                     data.frame(source = c("T1", "T2"), target = "fake_node"))
    expect_false(tf_layer@directed$TF_network)
    expect_false(tf_layer@weighted$TF_network)
})

test_that("without a TF list, the TF layer uses the expressed TFs that have a motif", {
    hummus <- make_test_hummus(rna_features = c("T1", "G1", "G2"))
    hummus@motifs_db <- toy_motifs_db()

    hummus <- compute_tf_network(hummus, gene_assay = "RNA", verbose = 0)

    expect_identical(hummus@multilayer@multiplex$TF@networks$TF_network$source, "T1")
})

test_that("get_tfs keeps expressed TFs with a motif and can write them", {
    hummus <- make_test_hummus(rna_features = c("T1", "G1", "G2"))
    hummus@motifs_db <- toy_motifs_db()
    output <- tempfile(fileext = ".tsv")
    on.exit(unlink(output), add = TRUE)

    expect_setequal(get_tfs(hummus, store_tfs = FALSE), c("T1", "T2"))
    expect_identical(get_tfs(hummus, assay = "RNA", output_file = output), "T1")
    expect_identical(readLines(output), "T1")
    expect_error(get_tfs(hummus, assay = "ATAC", store_tfs = FALSE), "not present")
})

test_that("the GENIE3 gene layer only uses TFs as regulators, even when silent", {
    skip_if_not_installed("GENIE3")
    tf <- rep(1:10, 3)
    counts <- rbind(T1 = tf, T2 = 11 - tf, G1 = 2 * tf, G2 = tf %% 4, G3 = tf^2)
    colnames(counts) <- paste0("cell", seq_len(ncol(counts)))
    seurat <- SeuratObject::CreateSeuratObject(
        counts = SeuratObject::CreateAssay5Object(Matrix::Matrix(counts, sparse = TRUE)), assay = "RNA"
    )
    hummus <- Initiate_Hummus_Object(seurat)
    hummus@motifs_db <- toy_motifs_db()

    set.seed(1)
    hummus <- compute_gene_network(hummus, gene_assay = "RNA", verbose = 0)
    rna <- hummus@multilayer@multiplex$RNA
    network <- rna@networks$RNA_GENIE3

    expect_true(all(as.character(network$regulatoryGene) %in% c("T1", "T2")))
    expect_true(all(c("G1", "G2", "G3") %in% as.character(network$targetGene)))
    expect_true(all(network$weight > 0))
    expect_true(rna@weighted$RNA_GENIE3)
    expect_false(rna@directed$RNA_GENIE3)
})
