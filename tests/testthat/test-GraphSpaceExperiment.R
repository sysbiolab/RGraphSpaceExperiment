make_gse <- function() {
  counts <- matrix(1:40, 4, 10,
    dimnames = list(paste0("g", 1:4), paste0("c", 1:10)))
  spe <- SpatialExperiment::SpatialExperiment(
    assays = list(counts = counts, logcounts = log2(counts + 1)),
    spatialCoords = cbind(x = 1:10, y = 10:1))
  spe$grp <- rep(c("A", "B"), 5)
  suppressMessages(GraphSpaceExperiment(spe))
}

test_that("GraphSpaceExperiment() aligns cells and nodes", {
  gse <- make_gse()
  expect_s4_class(gse, "GraphSpaceExperiment")
  expect_identical(gs_vertex_attr(gse, "name"), colnames(gse))
  expect_identical(gs_fdata_type(gse), "logcounts")
})

test_that("subsetting cells subsets the nodes", {
  gse <- make_gse()[, c("c5", "c2")]
  expect_identical(gs_vertex_attr(gse, "name"), c("c5", "c2"))
  # Clearer errors for cell names as genes, and for expressions
  expect_error(make_gse()[c("c5", "c2"), ], "as gene")
  expect_error(make_gse()[quote(x > 5), ], "quoted predicates")
  expect_error(make_gse()[, quote(x > 5)], "quoted predicates")
})

test_that("removing nodes removes the cells", {
  gse <- gs_subset_nodes(make_gse(), x > 5)
  expect_identical(colnames(gse), gs_vertex_attr(gse, "name"))
  expect_equal(ncol(gse), 5)
})

test_that("gs_fdata_type<- switches the feature source", {
  gse <- make_gse()
  gs_fdata_type(gse) <- "counts"
  expect_equal(gs_fetch_features(gse, "g1", as_df = TRUE)$g1,
    unname(assay(gse, "counts")["g1", ]))
})

test_that("coercions return the expected classes", {
  gse <- make_gse()
  expect_s4_class(as.GraphSpace(gse), "GraphSpace")
})

test_that("an SPE image is imported with its scale factor", {
  spe <- SpatialExperiment::SpatialExperiment(
    assays = list(counts = matrix(1:6, 2, 3,
      dimnames = list(c("g1", "g2"), paste0("c", 1:3)))),
    spatialCoords = cbind(x = c(100, 200, 300), y = c(40, 120, 60)))
  img <- function(nr, nc) {
    SpatialExperiment::SpatialImage(as.raster(matrix("#000000", nr, nc)))
  }
  SpatialExperiment::imgData(spe) <- S4Vectors::DataFrame(
    sample_id = "sample01", image_id = c("hires", "lowres"),
    data = I(list(img(100, 200), img(20, 40))), scaleFactor = c(0.5, 0.1))
  gse <- suppressMessages(GraphSpaceExperiment(spe))
  expect_equal(dim(gs_image(gse)), c(20L, 40L))
  expect_equal(gs_scale_factor(gse), 0.1)
  gse <- suppressMessages(GraphSpaceExperiment(spe, image_id = FALSE))
  expect_equal(gs_scale_factor(gse), 1)
})

test_that("GraphSpaceExperiment(gs) moves node payloads to colData", {
  gs <- suppressMessages(as.GraphSpace(make_gse()))
  gs_payload(gs, "tab") <- data.frame(score = 1:10)
  gse <- suppressMessages(GraphSpaceExperiment(gs))
  expect_s4_class(gse$tab, "DataFrame")
  expect_identical(gse$grp, rep(c("A", "B"), 5))
  expect_equal(ncol(gs_subset_nodes(gse, score > 5)), 5)
})

test_that("lrExpression() counts expressing cells, overall and per group", {
  counts <- rbind(L1 = c(1, 1, 0, 0), R1 = c(1, 1, 1, 0),
    R2 = c(0, 1, 1, 0))
  colnames(counts) <- paste0("c", 1:4)
  sce <- SingleCellExperiment::SingleCellExperiment(
    assays = list(counts = counts))
  sce$grp <- c("A", "A", "B", "B")
  lr <- data.frame(ligand = c("L1", "L1"), receptor = c("R1", "R1_R2"))
  res <- lrExpression(sce, lr, group = "grp")
  expect_equal(res$n_lig, c(2, 2))
  expect_equal(res$n_rec, c(3, 2))  # complex: least expressed subunit
  expect_equal(res$group_lig[1, ], c(A = 1, B = 0))
  expect_s3_class(lrExpressionPlot(res, view = "group"), "ggplot")
})
