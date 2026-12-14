# Aggregate matrix over groups

Aggregate matrix over groups

## Usage

``` r
aggregate_matrix(x, groups = NULL, fun = "mean")
```

## Arguments

- x:

  A matrix (dense or sparse) whose rows are aggregated.

- groups:

  A character vector with the groups to aggregate over.

- fun:

  The summary function to be applied to each group.

## Value

A summary matrix.
