# tf_null wrapper function for the tf_network function

This function is a wrapper for the tf_network function

## Usage

``` r
run_tf_null_wrapper(
  hummus = hummus,
  organism = organism,
  tfs = tfs,
  gene_assay = gene_assay,
  verbose = 1
)
```

## Arguments

- hummus:

  A hummus object

- organism:

  Not used; kept for the same interface as the Omnipath wrapper.

- tfs:

  (character) - TFs to connect to the fake node. If NA, the TFs are
  taken from the hummus object with `get_tfs`.

- gene_assay:

  (character) - Assay used by `get_tfs` to keep only expressed TFs when
  `tfs` is NA.

- verbose:

  (integer) - Display function messages. Set to 0 for no message
  displayed, \>= 1 for more details.
