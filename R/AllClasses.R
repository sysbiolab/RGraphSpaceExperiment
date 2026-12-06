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
#' @section Subsetting:
#' As a Bioconductor container, a \code{GraphSpaceExperiment} follows the
#' \code{SingleCellExperiment} layout in \code{[}: genes are rows and cells
#' (nodes) are columns. In a \code{GraphSpace}, \code{[} selects nodes and
#' edges instead:
#' \tabular{lll}{
#'   \strong{Subsetting tasks} \tab \strong{GraphSpace} \tab 
#'     \strong{GraphSpaceExperiment} \cr
#'   By nodes/cells \tab \code{gs[i, ]} \tab \code{gse[, j]} \cr
#'   By genes \tab not available \tab \code{gse[i, ]} \cr
#'   By edges \tab \code{gs[, j]} \tab not available \cr
#' }
#' \code{gs_subset_nodes()} and \code{gs_subset_edges()} work the same way
#' on both classes, and accept unquoted predicates.
#' 
#' @section Accessing:
#' In a \code{GraphSpaceExperiment}, as in Bioconductor, \code{$} and
#' \code{[[} read the cell data in \code{colData()}; node attributes, kept
#' in the graph, are read with \code{gs_vertex_attr()}:
#' \tabular{lll}{
#'   \strong{Accessing tasks} \tab \strong{GraphSpace} \tab 
#'     \strong{GraphSpaceExperiment} \cr
#'   Node/cell names \tab \code{rownames(gs)} \tab \code{colnames(gse)} \cr
#'   Node/cell data \tab \code{gs$name}, \code{gs[["name"]]} \tab
#'     \code{gse$name}, \code{gse[["name"]]} \cr
#'   Node attributes \tab \code{gs$nodeSize} \tab
#'     \code{gs_vertex_attr(gse, "nodeSize")} \cr
#' }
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
