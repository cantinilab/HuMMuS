# Variable features of assays in Hummus_Object (based on Seurat)

Variable features of assays in Hummus_Object (based on Seurat)

## Usage

``` r
# S3 method for class 'Hummus_Object'
VariableFeatures(
  object,
  method = NULL,
  assay = NULL,
  nfeatures = NULL,
  layer = NA,
  simplify = TRUE,
  selection.method = lifecycle::deprecated(),
  ...
)

VariableFeatures(object, method = NULL, ...)

VariableFeatures(object, ...) <- value
```

## Arguments

- object:

  A Hummus_Object.

- method:

  Name of the variable-feature method, passed to
  [`SeuratObject::VariableFeatures`](https://satijalab.github.io/seurat-object/reference/VariableFeatures.html).

- assay:

  Name of the assay. Default: the default assay.

- nfeatures:

  Number of variable features to return. Default: all.

- layer:

  Layer to read the variable features from.

- simplify:

  Return a single vector of features (`TRUE`).

- selection.method:

  Deprecated, use `method`.

- ...:

  Passed to
  [`SeuratObject::VariableFeatures`](https://satijalab.github.io/seurat-object/reference/VariableFeatures.html).

- value:

  A character vector of variable features

## Value

`VariableFeatures`: a vector of the variable features
