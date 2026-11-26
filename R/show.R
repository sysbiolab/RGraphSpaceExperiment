#-------------------------------------------------------------------------------
# SingleCellExperiment display, plus what plots can use from the graph; 
# summary(object) gives the full GraphSpace summary

#' @rdname GraphSpaceExperiment-methods
#' @export
setMethod("show", "GraphSpaceExperiment", function(object) {
  methods::selectMethod("show", "SingleCellExperiment")(object)
  summary(object, brief = TRUE)
})
