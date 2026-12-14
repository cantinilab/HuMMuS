# Omnipath wrapper function for the compute_tf_network function

This function is a wrapper for the compute_tf_network function in
layers.R. It computes the TF network from using Omnipath database. It
returns a data frame with the TF network. The data frame is not weighted
and does not contain scores for the edges.

## Usage

``` r
run_omnipath_wrapper(
  hummus = hummus,
  organism = organism,
  tfs = tfs,
  gene_assay = gene_assay,
  source_target = source_target,
  verbose = 1
)
```

## Arguments

- hummus:

  A hummus object

- organism:

  (integer) - OmniPath organism identifier (e.g. 9606 for human).

- tfs:

  (character) - TFs to keep. If NA, the TFs are taken from the hummus
  object with `get_tfs`.

- gene_assay:

  (character) - Assay used by `get_tfs` to keep only expressed TFs when
  `tfs` is NA.

- source_target:

  ('AND'\|'OR') - Keep interactions between two of the TFs (`'AND'`), or
  between one of the TFs and any other protein (`'OR'`).

- verbose:

  (integer) - Display function messages. Set to 0 for no message
  displayed, \>= 1 for more details.
