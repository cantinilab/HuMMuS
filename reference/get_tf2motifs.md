# Fetch online TF motifs from JASPAR2020 and chromVARmotifs

Fetch online TF motifs from JASPAR2020 and chromVARmotifs

## Usage

``` r
get_tf2motifs(species = "human")
```

## Arguments

- species:

  (character) - Species name (default: "human")

## Value

motifs_db (motifs_db object) - TF2motifs + motifs PWMs

## Examples

``` r
motifs_db = get_tf2motifs(species = "human")
```
