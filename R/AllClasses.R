#-------------------------------------------------------------------------------
#' GraphSpaceExperiment class
#'
#' A \code{SingleCellExperiment} whose cells are the nodes of a graph. It
#' extends \code{SingleCellExperiment} and the
#' \code{\link[RGraphSpace]{GraphSpaceInterface-class}}, so Bioconductor
#' methods and \emph{RGraphSpace} functions both apply, and cells and nodes
#' stay aligned.
#'
#' @details
#' It behaves as a \code{SingleCellExperiment} (e.g. \code{$}, \code{[}, 
#' \code{colData()}), and the graph is reached with \emph{RGraphSpace} 
#' functions (e.g. \code{gs_coords()}, \code{gs_vertex_attr()}, 
#' \code{gs_subset_nodes()}). The graph parts (layout, graph attributes and 
#' geometries) are held in the interface slots, and the cell data in 
#' \code{colData()}. The
#' node features are one assay, the feature source
#' (\code{\link[RGraphSpace]{gs_fdata_type}}), read without copying. The
#' \code{misc} slot is reserved for the graph space; \code{metadata()}
#' stays for the user.
#' 
#' Cell data are kept in \code{colData()}, and graph data (including
#' geometries) in the graph. On construction, geometries found in
#' \code{colData()} go to the graph, and the node payloads of a
#' \code{GraphSpace} go to \code{colData()}.
#' 
#' @seealso \code{\link{GraphSpaceExperiment}}
#' @aliases GraphSpaceExperiment-class
#' @exportClass GraphSpaceExperiment
# Interface first: its methods win ties and S3 dispatch (e.g. ggplot)
setClass("GraphSpaceExperiment",
  contains = c( "GraphSpaceInterface","SingleCellExperiment"))

setValidity("GraphSpaceExperiment", function(object) {
  if (!isTRUE(gs_fdata_type(object) %in% assayNames(object))) {
    return("The feature source must name an assay.")
  }
  TRUE
})
