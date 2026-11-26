#-------------------------------------------------------------------------------
# RGraphSpace interface: the methods an extension of GraphSpaceInterface
# adds. Everything else (accessors, transforms, plotting) is inherited.

#' @rdname GraphSpaceExperiment-methods
#' @export
setReplaceMethod("gs_fdata_type", "GraphSpaceExperiment", function(x, value) {
  .gse_sync(callNextMethod())
})

#-------------------------------------------------------------------------------
#' @rdname GraphSpaceExperiment-methods
#' @export
setMethod("gs_after_trim", "GraphSpaceExperiment", function(x, ...) {
  if (identical(colnames(x), rownames(x@nodes))) return(x)
  x[, rownames(x@nodes)]
})

#-------------------------------------------------------------------------------
#' @rdname GraphSpaceExperiment-methods
#' @export
setReplaceMethod("gs_vertex_attr", "GraphSpaceExperiment",
  function(x, name, value) {
    x <- callNextMethod()
    if (identical(name, "name")) colnames(x) <- rownames(x@nodes)
    x
  })

#-------------------------------------------------------------------------------
#' @rdname GraphSpaceExperiment-methods
#' @export
setMethod("gs_add_nodes", "GraphSpaceExperiment", function(x, value, ...) {
  .gse_abort_add_nodes()
})

#-------------------------------------------------------------------------------
#' @rdname GraphSpaceExperiment-methods
#' @export
setReplaceMethod("gs_add_nodes", "GraphSpaceExperiment", function(x, value) {
  .gse_abort_add_nodes()
})

#-------------------------------------------------------------------------------
.gse_abort_add_nodes <- function() {
  rlang::abort(c("Nodes can't be added to a GraphSpaceExperiment.",
    "i" = "Add the cells to the data first, then create the object."))
}

#-------------------------------------------------------------------------------
# Cell data, seen in aes() and kept by as.GraphSpace()
#' @rdname GraphSpaceExperiment-methods
#' @export
setMethod("gs_node_data", "GraphSpaceExperiment", function(x, ...) {
  colData(x)
})
