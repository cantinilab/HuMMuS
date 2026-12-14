#' Human TF motifs from chromVARmotifs
#'
#' Human position weight matrices (\code{human_pwms_v2}) from the
#' chromVARmotifs collection. \code{get_tf2motifs(species = "human")} combines
#' them with the JASPAR2020 CORE motifs.
#'
#' @format A \code{TFBSTools::PWMatrixList}.
#' @source \url{https://github.com/GreenleafLab/chromVARmotifs}
#' @name human_pwms_v2
#' @docType data
#' @keywords datasets
NULL

#' Mouse TF motifs from chromVARmotifs
#'
#' Mouse position weight matrices (\code{mouse_pwms_v2}) from the
#' chromVARmotifs collection. \code{get_tf2motifs(species = "mouse")} combines
#' them with the JASPAR2020 CORE motifs.
#'
#' @format A \code{TFBSTools::PWMatrixList}.
#' @source \url{https://github.com/GreenleafLab/chromVARmotifs}
#' @name mouse_pwms_v2
#' @docType data
#' @keywords datasets
NULL

#' Chen et al. example dataset
#'
#' Example single-cell dataset from Chen et al. used in the HuMMuS tutorials.
#' \code{chen_dataset_subset} is a smaller version of it.
#'
#' @name chen_dataset
#' @docType data
#' @keywords datasets
NULL

#' Subset of the Chen et al. example dataset
#'
#' Seurat object with an scRNA-seq assay (\code{RNA}) and an scATAC-seq assay
#' (\code{peaks}), used in the HuMMuS tutorials. Pass it to
#' \code{Initiate_Hummus_Object} to start the workflow.
#'
#' @format A \code{Seurat} object.
#' @name chen_dataset_subset
#' @docType data
#' @keywords datasets
NULL

#' Completed HuMMuS object for the Chen et al. subset
#'
#' Hummus_Object built from \code{chen_dataset_subset} with all its layers and
#' bipartites already computed, as in the tutorial. It can be used to go
#' straight to the GRN definition step.
#'
#' @format A \code{Hummus_Object}.
#' @name chen_subset_hummus
#' @docType data
#' @keywords datasets
NULL
