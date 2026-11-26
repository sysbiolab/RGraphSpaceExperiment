#-------------------------------------------------------------------------------
#' Create a GraphSpaceExperiment object
#'
#' Adds a graph to a \code{SingleCellExperiment}, \code{SpatialExperiment}
#' or \code{SpatialFeatureExperiment}, or turns a \code{GraphSpace} into a
#' \code{GraphSpaceExperiment}.
#'
#' @details
#' The graph is built with \code{\link[RGraphSpace]{as.GraphSpace}} from the
#' spatial parts of \code{x} (spatial coordinates and geometries, or a
#' reduced dimension), which then stay only in the graph. Geometries move
#' to the graph; all other cell data stay in \code{colData()}.
#'
#' From a \code{SpatialExperiment}, an image in memory or in a local file
#' is imported with its scale factor (see \code{\link[RGraphSpace]{gs_image}}); 
#' other images (e.g. remote, or \code{SpatialFeatureExperiment} images) 
#' are not.
#'
#' The feature source is the assay used as node features, e.g. genes in
#' \code{aes()}; \code{\link[RGraphSpace]{gs_fdata_type}} gives it, and
#' setting it switches the assay.
#'
#' @param x A \code{SingleCellExperiment}, \code{SpatialExperiment},
#' \code{SpatialFeatureExperiment} or \code{GraphSpace}.
#' @param assay Assay used as feature source; if \code{NULL},
#' \code{"logcounts"} when present, else the first assay.
#' @param image_id Image of a \code{SpatialExperiment} to import; if
#' \code{NULL}, \code{"lowres"} when present, else the first image.
#' \code{FALSE} imports no image.
#' @param ... Passed to \code{\link[RGraphSpace]{as.GraphSpace}}, e.g.
#' \code{space}, \code{reduction} or \code{graph}.
#'
#' @return A \code{\link[=GraphSpaceExperiment-class]{GraphSpaceExperiment}}.
#'
#' @examples
#' counts <- matrix(rpois(40, 5), 4, 10,
#'   dimnames = list(paste0("g", 1:4), paste0("c", 1:10)))
#' spe <- SpatialExperiment::SpatialExperiment(
#'   assays = list(counts = counts),
#'   spatialCoords = cbind(x = 1:10, y = 10:1))
#' spe$grp <- rep(c("A", "B"), 5)
#' gse <- GraphSpaceExperiment(spe)
#' gse
#'
#' # Bioconductor subsetting; the graph follows the cells
#' gse <- gse[, gse$grp == "A"]
#' gs_vcount(gse)
#'
#' # Cell data and genes in aes()
#' ggplot(gse) + geom_nodespace(aes(colour = g1, shape = grp))
#'
#' @export
GraphSpaceExperiment <- function(x, assay = NULL, image_id = NULL, ...) {

  if (is(x, "GraphSpaceExperiment")) return(x)
  if (is(x, "GraphSpace")) return(.gse_from_gs(x))
  if (!is(x, "SingleCellExperiment")) {
    rlang::abort(paste("'x' must be a SingleCellExperiment,",
      "SpatialExperiment, SpatialFeatureExperiment or GraphSpace."))
  }

  if (is.null(assay)) {
    nms <- assayNames(x)
    assay <- if ("logcounts" %in% nms) "logcounts" else nms[1]
  }

  gs <- .gse_graph(x, ...)
  gs <- .gse_image(gs, x, image_id)
  .gse_new(.gse_data(x), gs, assay)

}

#-------------------------------------------------------------------------------
# A GraphSpaceExperiment from its data and graph parts; cells follow the
# node order, and the source assay becomes @fdata
.gse_new <- function(sce, gs, assay) {
  if (!isTRUE(assay %in% assayNames(sce))) {
    rlang::abort(if (length(assay)) sprintf("Assay '%s' not found.", assay)
      else "'x' has no features to use as feature source.")
  }
  if (!identical(colnames(sce), rownames(gs@nodes))) {
    sce <- sce[, rownames(gs@nodes)]
  }
  gs_fdata_type(gs) <- assay
  slots <- slotNames("GraphSpaceInterface")
  parts <- lapply(stats::setNames(nm = slots), function(s) slot(gs, s))
  parts$fdata <- assay(sce, assay)
  do.call(methods::new, c(list("GraphSpaceExperiment", sce), parts))
}

#-------------------------------------------------------------------------------
# The graph: from the spatial parts only (no assays, and only the
# geometry columns of the cell data); other columns a class keeps in
# colData() (e.g. 'sample_id') stay cell data
.gse_graph <- function(x, ...) {
  SummarizedExperiment::assays(x, withDimnames = FALSE) <- list()
  cd <- colData(x)
  colData(x) <- cd[, .gse_geometry_cols(cd), drop = FALSE]
  gs <- withCallingHandlers(as.GraphSpace(x, ...),
    message = function(m) {
      if (grepl("No assay data found", conditionMessage(m), fixed = TRUE)) {
        invokeRestart("muffleMessage")
      }
    })
  cells <- names(cd)[!.gse_geometry_cols(cd)]
  for (nm in intersect(names(gs_payload(gs)), cells)) {
    gs_payload(gs, nm) <- NULL
  }
  gs
}

#-------------------------------------------------------------------------------
# The image of a SpatialExperiment, with its scale factor; only images in
# memory or in a local file
.gse_image <- function(gs, x, image_id) {
  if (isFALSE(image_id)) return(gs)
  given <- !is.null(image_id)
  if (given && !(is(x, "SpatialExperiment") && is.character(image_id) &&
      length(image_id) == 1L)) {
    rlang::abort("'image_id' must be one image name of a SpatialExperiment.")
  }
  if (!is(x, "SpatialExperiment")) return(gs)
  ids <- SpatialExperiment::imgData(x)$image_id
  if (length(ids) == 0L && !given) return(gs)
  if (!given) image_id <- if ("lowres" %in% ids) "lowres" else ids[1]
  sid <- unique(x$sample_id)
  img <- SpatialExperiment::getImg(x, sample_id = sid, image_id = image_id)
  ok <- is(img, "LoadedSpatialImage") || (is(img, "StoredSpatialImage") &&
      file.exists(SpatialExperiment::imgSource(img)))
  if (!ok) {
    if (given) {
      why <- if (is.null(img)) "not found"
      else if (is(img, "StoredSpatialImage")) "file not found"
      else sprintf("class '%s' not supported", class(img)[1])
      rlang::abort(sprintf("Image '%s': %s.", image_id, why))
    }
    return(gs)
  }
  gs_image(gs) <- SpatialExperiment::imgRaster(img)
  gs_scale_factor(gs) <- SpatialExperiment::scaleFactors(x,
    sample_id = sid, image_id = image_id)
  gs
}

#-------------------------------------------------------------------------------
# The data: a SingleCellExperiment without the spatial parts and without
# the geometries, which the graph holds
.gse_data <- function(x) {
  sce <- as(x, "SingleCellExperiment")
  icd <- int_colData(sce)
  int_colData(sce) <- icd[, intersect(colnames(icd),
    c("reducedDims", "altExps", "colPairs", "sizeFactor")), drop = FALSE]
  imd <- int_metadata(sce)
  int_metadata(sce) <- imd[intersect(names(imd), "version")]
  cd <- colData(sce)
  colData(sce) <- cd[, !.gse_geometry_cols(cd), drop = FALSE]
  sce
}

#-------------------------------------------------------------------------------
.gse_geometry_cols <- function(cd) {
  vapply(cd, function(v) inherits(v, c("sfc", "sf")), logical(1))
}

#-------------------------------------------------------------------------------
# From a GraphSpace: the data part from gs_to_sce(); all node payloads
# (nested tables as nested tables) move to colData(), and graph attributes
# and geometries stay in the graph
.gse_from_gs <- function(gs) {
  sce <- gs_to_sce(gs)
  reducedDims(sce) <- list()
  pl <- gs_payload(gs)
  cd <- S4Vectors::make_zero_col_DFrame(nrow(pl))
  rownames(cd) <- rownames(pl)
  for (nm in names(pl)) {
    v <- pl[[nm]]
    if (is.data.frame(v)) v <- S4Vectors::DataFrame(v, check.names = FALSE)
    cd[[nm]] <- v
    gs_payload(gs, nm) <- NULL
  }
  colData(sce) <- cd[colnames(sce), , drop = FALSE]
  .gse_new(sce, gs, assayNames(sce)[1])
}
