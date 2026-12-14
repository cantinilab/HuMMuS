# Extract TF names from scRNA data and tf2motifs

Extract TF names from scRNA data and tf2motifs

## Usage

``` r
get_tfs(
  hummus,
  assay = NULL,
  store_tfs = TRUE,
  output_file = NULL,
  verbose = 0
)
```

## Arguments

- hummus:

  (Hummus_Object) - Hummus object with a motifs_db.

- assay:

  (character) - Name of the assay of expressed genes. Only TFs among its
  features are returned. If NULL, all TFs with a motif are returned.
  Default: NULL.

- store_tfs:

  (logical) - Write the TFs to `output_file`. Default: TRUE.

- output_file:

  (character) - Path to output file.

- verbose:

  (integer) - Verbosity level. Default: 0.

## Value

TFs (vector(character)) - List of TFs expressed with motifs.
