#-------------------------------------------------------------------------------
#' Methods for GraphSpaceExperiment objects
#'
#' Bioconductor methods that change cells or assays keep the graph aligned:
#' subsetting or reordering cells subsets or reorders the nodes; renaming
#' cells renames the nodes; replacing the source assay updates the node
#' features. Graph functions that remove nodes (e.g.
#' \code{\link[RGraphSpace]{gs_subset_nodes}}) remove the cells, and
#' renaming nodes (\code{gs_vertex_attr(x, "name") <- value}) renames the
#' cells. Cells can't be added or combined: combine the data first, then
#' create the \code{GraphSpaceExperiment}.
#'
#' @param x,object A \code{GraphSpaceExperiment} object.
#' @param i,j,drop,...,deparse.level See the methods of
#' \code{SingleCellExperiment}.
#' @param name,value See the methods of \code{SingleCellExperiment} and
#' \emph{RGraphSpace}.
#' @return The updated object.
#' @name GraphSpaceExperiment-methods
#' @aliases [,GraphSpaceExperiment,ANY,ANY,ANY-method
#' @aliases assay<-,GraphSpaceExperiment,character-method
#' @aliases assay<-,GraphSpaceExperiment,numeric-method
#' @aliases assay<-,GraphSpaceExperiment,missing-method
#' @aliases assays<-,GraphSpaceExperiment,SimpleList-method
#' @aliases assays<-,GraphSpaceExperiment,list-method
#' @aliases coerce,GraphSpaceExperiment,SpatialExperiment-method
#' @aliases [<-,GraphSpaceExperiment,ANY,ANY,GraphSpaceExperiment-method
#' @aliases [<-,GraphSpaceExperiment,ANY,ANY,SingleCellExperiment-method
#' @aliases [<-,GraphSpaceExperiment,ANY,ANY,SummarizedExperiment-method
#' @exportMethod assay<- assays<- [<-
NULL

#-------------------------------------------------------------------------------
#' @rdname GraphSpaceExperiment-methods
#' @export
setMethod("[", c("GraphSpaceExperiment", "ANY", "ANY", "ANY"),
  function(x, i, j, ..., drop = TRUE) {
    # Clearer errors for indices that SingleCellExperiment rejects anyway
    if ((!missing(i) && is.language(i)) || (!missing(j) && is.language(j))) {
      rlang::abort(c(
        "`[` on a GraphSpaceExperiment doesn't accept quoted predicates.",
        "i" = "Use `gs_subset_nodes()` or `gs_subset_edges()`."))
    }
    if (!missing(i) && is.character(i) && !any(i %in% rownames(x)) &&
        all(i %in% colnames(x))) {
      rlang::abort(c(
        "Node names were given as gene (row) indices.",
        "i" = paste("In a GraphSpaceExperiment, cells (nodes) are columns:",
          "use `x[, j]` or `gs_subset_nodes()`.")))
    }
    .gse_sync(callNextMethod())
  })

#-------------------------------------------------------------------------------
# Same value classes as the SingleCellExperiment and SummarizedExperiment
# methods, so that this one is selected
for (v in c("GraphSpaceExperiment", "SingleCellExperiment",
  "SummarizedExperiment")) {
  setReplaceMethod("[", c("GraphSpaceExperiment", "ANY", "ANY", v),
    function(x, i, j, ..., value) {
      .gse_sync(callNextMethod())
    })
}

#-------------------------------------------------------------------------------
#' @rdname GraphSpaceExperiment-methods
#' @export
setReplaceMethod("colnames", "GraphSpaceExperiment", function(x, value) {
  .gse_sync(callNextMethod())
})

#-------------------------------------------------------------------------------
#' @rdname GraphSpaceExperiment-methods
#' @export
setReplaceMethod("dimnames", c("GraphSpaceExperiment", "list"),
  function(x, value) {
    .gse_sync(callNextMethod())
  })

#-------------------------------------------------------------------------------
# Same signatures as the SummarizedExperiment methods, so that these are
# selected for a GraphSpaceExperiment
for (i in c("character", "numeric", "missing")) {
  setReplaceMethod("assay", c("GraphSpaceExperiment", i),
    function(x, i, withDimnames = TRUE, ..., value) {
      .gse_sync(callNextMethod())
    })
}

for (v in c("SimpleList", "list")) {
  setReplaceMethod("assays", c("GraphSpaceExperiment", v),
    function(x, withDimnames = TRUE, ..., value) {
      .gse_sync(callNextMethod())
    })
}

#-------------------------------------------------------------------------------
#' @rdname GraphSpaceExperiment-methods
#' @export
setReplaceMethod("assayNames", c("GraphSpaceExperiment", "character"),
  function(x, value) {
    # The source follows its assay; recorded before renaming, as the
    # renamed assays are checked against it
    set_type <- methods::selectMethod("gs_fdata_type<-", "GraphSpaceInterface")
    x <- set_type(x, value = value[match(gs_fdata_type(x), assayNames(x))])
    callNextMethod()
  })

#-------------------------------------------------------------------------------
#' @rdname GraphSpaceExperiment-methods
#' @export
setMethod("cbind", "GraphSpaceExperiment", function(..., deparse.level = 1) {
  .gse_abort_combine()
})

#-------------------------------------------------------------------------------
#' @rdname GraphSpaceExperiment-methods
#' @export
setMethod("rbind", "GraphSpaceExperiment", function(..., deparse.level = 1) {
  .gse_abort_combine()
})

.gse_abort_combine <- function() {
  rlang::abort(c("GraphSpaceExperiment objects can't be combined.",
    "i" = "Combine the data first, then create the GraphSpaceExperiment."))
}

#-------------------------------------------------------------------------------
# Spatial coordinates live in the graph; without this method, the
# SingleCellExperiment coercion would apply and drop them
#' @exportMethod coerce
setAs("GraphSpaceExperiment", "SpatialExperiment", function(from) {
  rlang::abort(c(paste("No coercion from 'GraphSpaceExperiment' to",
    "'SpatialExperiment'."), i = "Use `gs_to_spe(as.GraphSpace(x))`."))
})

#-------------------------------------------------------------------------------
# Completion for 'gse$': cell data, as in SpatialExperiment (IDEs look up
# this method on the object's own class)
#' @importFrom utils .DollarNames
#' @method .DollarNames GraphSpaceExperiment
#' @export
.DollarNames.GraphSpaceExperiment <- function(x, pattern = "") {
  grep(pattern, names(colData(x)), value = TRUE)
}
