with_saved_toy_network <- function(check) {
    edges <- function(source, target) data.frame(source = source, target = target)
    hummus <- Initiate_Hummus_Object(list(RNA = matrix(1)))
    hummus <- add_network(hummus, edges("T1", "T2"), "edges", "TF", verbose = 0)
    hummus <- add_network(hummus, edges("P1", "P2"), "edges", "peaks", verbose = 0)
    hummus <- add_network(hummus, edges("G1", "G2"), "edges", "RNA", verbose = 0)
    hummus@multilayer@bipartites <- list(
        tf_peaks = methods::new(
            "bipartite", network = edges(c("T1", "T2"), c("P1", "P2")),
            multiplex_left = "TF", multiplex_right = "peaks"
        ),
        peaks_rna = methods::new(
            "bipartite", network = edges(c("P1", "P2"), c("G1", "G2")),
            multiplex_left = "peaks", multiplex_right = "RNA"
        )
    )
    folder <- tempfile("hummus-toy-")
    on.exit(unlink(folder, recursive = TRUE), add = TRUE)
    save_multilayer(hummus, folder_name = folder, verbose = FALSE)
    check(hummus, folder)
}
