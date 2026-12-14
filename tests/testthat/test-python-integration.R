define_grn_on_loopback <- function(hummus, folder) {
    multilayer <- reticulate::import("hummuspy.create_multilayer", convert = FALSE)
    original_cluster <- multilayer$LocalCluster
    on.exit(reticulate::py_set_attr(multilayer, "LocalCluster", original_cluster), add = TRUE)
    functools <- reticulate::import("functools", convert = FALSE)
    cluster <- functools$partial(
        original_cluster, protocol = "tcp", host = "127.0.0.1", dashboard_address = "127.0.0.1:0"
    )
    reticulate::py_set_attr(multilayer, "LocalCluster", cluster)
    define_grn(hummus, multilayer_f = folder, njobs = 1L)
}

test_that("the R bridge returns the expected scores for a tiny multilayer", {
    skip_if(Sys.getenv("HUMMUS_TEST_PYTHON") != "true", "Requires an explicit HuMMuS Python test environment")

    with_saved_toy_network(function(hummus, folder) {
        result <- define_grn_on_loopback(hummus, folder)
        result <- result[order(result$gene, result$tf), ]

        expect_identical(result$gene, c("G1", "G1", "G2", "G2"))
        expect_identical(result$tf, c("T1", "T2", "T1", "T2"))
        expect_true(all(is.finite(result$score)))
        expect_equal(result$score, c(0.0120998936, 0.0047068291, 0.0047068291, 0.0120998936), tolerance = 1e-6)
    })
})
