#-------------------------------------------------------------------------------
# Keeps the graph aligned with the cells (subset, reordered or renamed), 
# and @fdata on the source assay. Does nothing to the graph when cells and 
# nodes already match, so both sides can call it.
.gse_sync <- function(x) {
  cells <- colnames(x)
  nodes <- rownames(x@nodes)
  if (!identical(cells, nodes)) {
    if (anyDuplicated(cells)) {
      rlang::abort("Duplicated cells are not supported.")
    }
    if (all(cells %in% nodes)) {
      x <- gs_subset_nodes(x, !!cells)
    } else if (length(cells) == length(nodes)) {
      x <- .gse_rename_nodes(x, cells)
    } else {
      rlang::abort("Cells and graph nodes don't match.")
    }
  }
  source <- gs_fdata_type(x)
  if (!isTRUE(source %in% assayNames(x))) {
    rlang::abort(c(sprintf("The feature source '%s' is not an assay.", 
      source), "i" = "Switch it first with `gs_fdata_type(x) <- name`."))
  }
  x@fdata <- assay(x, source)
  x
}

#-------------------------------------------------------------------------------
# Nodes take the new cell names, by position, through the interface method
.gse_rename_nodes <- function(x, cells) {
  rename <- methods::selectMethod("gs_vertex_attr<-", "GraphSpaceInterface")
  old <- gs_vertex_attr(x, "name")
  rename(x, name = "name", value = cells[match(old, rownames(x@nodes))])
}
