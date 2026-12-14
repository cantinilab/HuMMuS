# Get Default assays of Hummus_Object (based on Seurat)

Get and set the default assay

## Usage

``` r
# S3 method for class 'Hummus_Object'
DefaultAssay(object, ...)

DefaultAssay(object, ...)

DefaultAssay(object, ...) <- value
```

## Arguments

- object:

  An object

- ...:

  Not used.

- value:

  Name of assay to set as default

## Value

`DefaultAssay`: The name of the default assay

`DefaultAssay<-`: An object with the default assay updated

## Examples

``` r
# Get current default assay
DefaultAssay(object = pbmc_small)
#> Error: object 'pbmc_small' not found
```
