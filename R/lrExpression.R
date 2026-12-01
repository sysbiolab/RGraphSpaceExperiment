#-------------------------------------------------------------------------------
#' Expression of ligands and receptors
#'
#' Counts the cells that express the ligand and the receptor of each
#' ligand-receptor (LR) pair in a table such as \emph{CellChatDB}, overall
#' and, optionally, per group of cells (e.g. cell types).
#'
#' @details
#' A cell expresses a gene when its value in \code{assay} is at least
#' \code{min_count}; with the default, 1, any count. Note that single counts
#' can come from neighboring cells or ambient RNA; a higher \code{min_count}
#' (e.g. 2) is stricter.
#'
#' Ligands and receptors made of several subunits, separated by \code{sep}
#' (e.g. \code{"TGFBR1_TGFBR2"}), take the count of their least expressed
#' subunit, overall and in each group:
#' \code{n(TGFBR1_TGFBR2) = min(n(TGFBR1), n(TGFBR2))}. This is the rule of
#' \emph{COMMOT}'s \code{filter_lr_database()} and of \emph{CellChat}'s
#' \code{"min"} option. Subunits are counted separately: the function does
#' not check that they are expressed in the same cells, so the count is an
#' upper bound of the cells expressing all subunits together. A ligand or
#' receptor with a subunit missing from \code{x} gets \code{NA}; the
#' \code{missing} column lists the subunits not found.
#'
#' Shares are reported, not filtered: to select LR pairs, subset the result,
#' e.g. \code{res[res$n_lig >= 100 & res$n_rec >= 100, ]}.
#'
#' @param x A \code{SummarizedExperiment}, e.g. a \code{SingleCellExperiment}
#' or a \code{GraphSpaceExperiment}, with genes as rows.
#' @param lr A \code{data.frame} or \code{DataFrame} with columns
#' \code{ligand} and \code{receptor} (gene identifiers matching
#' \code{rownames(x)}); other columns, e.g. \code{pathway}, are kept.
#' @param assay Assay used to call expression.
#' @param group Optional name of a \code{colData(x)} column with cell
#' groups, e.g. \code{"celltype"}; cells with no group (\code{NA}) are left
#' out of the group shares.
#' @param sep Delimiter between the subunits of a ligand or receptor.
#' @param min_count Minimum value in \code{assay} for a cell to express a
#' gene; meant for counts.
#'
#' @return A \code{DataFrame} with the columns of \code{lr} and:
#' \describe{
#'   \item{n_lig, n_rec}{Number of cells expressing the ligand and the
#'   receptor.}
#'   \item{pct_lig, pct_rec}{The same, as shares of all cells (0 to 1).}
#'   \item{pct_pair}{The lower of \code{pct_lig} and \code{pct_rec}.}
#'   \item{missing}{Subunits not found in \code{x}, comma-separated
#'   (\code{""} if none).}
#'   \item{group_lig, group_rec}{With \code{group}: matrices with the share
#'   of cells of each group (columns) expressing the ligand and the
#'   receptor.}
#' }
#'
#' @seealso \code{\link{lrExpressionPlot}}
#'
#' @examples
#' counts <- matrix(rpois(60, 1), 6, 10,
#'   dimnames = list(c("L1", "L2", "R1", "R2", "R3", "G6"),
#'   paste0("c", 1:10)))
#' sce <- SingleCellExperiment::SingleCellExperiment(
#'   assays = list(counts = counts))
#' sce$celltype <- rep(c("A", "B"), each = 5)
#' lr <- data.frame(ligand = c("L1", "L2", "L1"),
#'   receptor = c("R1", "R2_R3", "R4"), pathway = c("P1", "P1", "P2"))
#' res <- lrExpression(sce, lr, group = "celltype")
#' res
#' res$group_lig
#' @export
lrExpression <- function(x, lr, assay = "counts", group = NULL, sep = "_",
  min_count = 1) {
  .validate_lr_args(x, lr, assay, group, sep, min_count)
  lr$ligand <- as.character(lr$ligand)
  lr$receptor <- as.character(lr$receptor)
  
  # Ligands and receptors, and the genes of their subunits
  units <- unique(c(lr$ligand, lr$receptor))
  subunits <- strsplit(units, sep, fixed = TRUE)
  names(subunits) <- units
  genes <- intersect(unique(unlist(subunits)), rownames(x))
  if (length(genes) == 0) {
    rlang::warn(c("No ligand or receptor genes found in rownames(x).",
      "i" = "Check that both use the same gene identifiers, e.g. symbols."))
  }
  
  # Cells expressing each gene: overall and, if requested, per group
  expr <- SummarizedExperiment::assay(x, assay)[genes, , drop = FALSE] >=
    min_count
  n_gene <- Matrix::rowSums(expr)
  if (!is.null(group)) {
    cl <- droplevels(as.factor(SummarizedExperiment::colData(x)[[group]]))
    membership <- Matrix::fac2sparse(cl)
    n_group <- as.matrix(expr %*% Matrix::t(membership))
    pct_group <- sweep(n_group, 2, as.vector(table(cl)), "/")
  }
  
  # Ligands and receptors take the value of their least expressed subunit
  # (NA if a subunit is missing)
  n_unit <- vapply(subunits, function(g) min(n_gene[g]), numeric(1))
  
  res <- S4Vectors::DataFrame(lr, check.names = FALSE)
  res$n_lig <- unname(n_unit[lr$ligand])
  res$n_rec <- unname(n_unit[lr$receptor])
  res$pct_lig <- res$n_lig / ncol(x)
  res$pct_rec <- res$n_rec / ncol(x)
  res$pct_pair <- pmin(res$pct_lig, res$pct_rec)
  res$missing <- .lr_missing(lr, subunits, rownames(x))
  
  if (!is.null(group)) {
    pct_unit <- do.call(rbind, lapply(subunits, function(g) {
      if (!all(g %in% genes)) return(rep(NA_real_, nlevels(cl)))
      apply(pct_group[g, , drop = FALSE], 2, min)
    }))
    dimnames(pct_unit) <- list(units, levels(cl))
    res$group_lig <- unname(pct_unit[lr$ligand, , drop = FALSE])
    res$group_rec <- unname(pct_unit[lr$receptor, , drop = FALSE])
    colnames(res$group_lig) <- colnames(res$group_rec) <- levels(cl)
  }
  res
}

#-------------------------------------------------------------------------------
#' Plot the expression of ligands and receptors
#'
#' Plots the share of cells expressing the ligands and receptors returned
#' by \code{\link{lrExpression}}, per ligand-receptor (LR) pair or per
#' pathway, over all cells or per group of cells.
#'
#' @details
#' With \code{view = "overall"}, each row shows the share of all cells
#' expressing the ligand and the receptor, joined by a line; the lower of the
#' two limits the pair. With \code{view = "group"}, the left panel shows the
#' share of each group expressing the ligands (possible senders) and the
#' right panel the receptors (possible receivers); this needs
#' \code{lrExpression(..., group = )}.
#'
#' With \code{level = "pathway"}, each pathway is shown by its LR pair with
#' the highest \code{pct_pair} (\code{view = "overall"}), or by the highest
#' share among its ligands and among its receptors in each group
#' (\code{view = "group"}).
#'
#' To show part of \code{res}, e.g. one signaling type, subset it first:
#' \code{lrExpressionPlot(res[res$type == "Secreted Signaling", ])}.
#'
#' Rows are sorted by \code{pct_pair}, and only the \code{top} rows are
#' shown. LR pairs with a missing subunit (\code{NA}) are left out. Shares
#' use a square-root scale, which spreads out low values.
#'
#' @param res The result of \code{\link{lrExpression}}.
#' @param level Rows of the plot: \code{"pair"} (LR pairs) or
#' \code{"pathway"} (needs a \code{pathway} column in \code{res}).
#' @param view \code{"overall"} (all cells) or \code{"group"} (per group).
#' @param pathway Optional pathways to show (needs a \code{pathway} column).
#' @param top Maximum number of rows (LR pairs or pathways) to show.
#' @param threshold Share of cells (0 to 1) drawn as a dashed line with
#' \code{view = "overall"}, e.g. a filtering threshold; the default, 0.05,
#' is the default of \emph{COMMOT}'s \code{filter_lr_database()}.
#' \code{NULL} draws no line.
#'
#' @return A \code{ggplot} object.
#'
#' @seealso \code{\link{lrExpression}}
#'
#' @examples
#' counts <- matrix(rpois(60, 1), 6, 10,
#'   dimnames = list(c("L1", "L2", "R1", "R2", "R3", "G6"),
#'   paste0("c", 1:10)))
#' sce <- SingleCellExperiment::SingleCellExperiment(
#'   assays = list(counts = counts))
#' sce$celltype <- rep(c("A", "B"), each = 5)
#' lr <- data.frame(ligand = c("L1", "L2", "L1"),
#'   receptor = c("R1", "R2_R3", "R3"), pathway = c("P1", "P1", "P2"))
#' res <- lrExpression(sce, lr, group = "celltype")
#' lrExpressionPlot(res)
#' lrExpressionPlot(res, view = "group")
#' lrExpressionPlot(res, level = "pathway")
#' @importFrom rlang .data
#' @export
lrExpressionPlot <- function(res, level = c("pair", "pathway"),
  view = c("overall", "group"), pathway = NULL, top = 30, threshold = 0.05) {
  level <- match.arg(level)
  view <- match.arg(view)
  .validate_lr_plot_args(res, level, view, pathway, top, threshold)
  
  # LR pairs to show: complete, in the chosen pathways
  keep <- !is.na(res$pct_pair)
  if (!is.null(pathway)) keep <- keep & res$pathway %in% pathway
  res <- res[keep, , drop = FALSE]
  if (nrow(res) == 0) rlang::abort("No LR pairs to show.")
  
  # Rows: LR pairs, or pathways shown by their best LR pair
  res <- res[order(res$pct_pair, decreasing = TRUE), , drop = FALSE]
  if (level == "pair") {
    res$row <- paste(res$ligand, "-", res$receptor)
  } else {
    res$row <- res$pathway
  }
  rows <- utils::head(unique(res$row), top)
  res <- res[res$row %in% rows, , drop = FALSE]
  
  if (view == "overall") {
    .plot_lr_overall(res, rows, threshold, level)
  } else {
    .plot_lr_group(res, rows, level)
  }
}

#-------------------------------------------------------------------------------
# Ligand and receptor shares of each row, joined by a line
.plot_lr_overall <- function(res, rows, threshold, level) {
  # One LR pair per row (the first, i.e. the best, for pathways)
  res <- res[!duplicated(res$row), , drop = FALSE]
  df <- data.frame(
    row = factor(rep(res$row, 2), levels = rev(rows)),
    side = rep(c("Ligand", "Receptor"), each = nrow(res)),
    pct = c(res$pct_lig, res$pct_rec))
  p <- ggplot2::ggplot(df, ggplot2::aes(.data$pct, .data$row)) +
    ggplot2::geom_line(ggplot2::aes(group = .data$row), colour = "grey70") +
    ggplot2::geom_point(ggplot2::aes(colour = .data$side), size = 3)
  if (!is.null(threshold)) {
    p <- p + ggplot2::geom_vline(xintercept = threshold, linetype = "dashed")
  }
  p + ggplot2::scale_x_sqrt(limits = c(0, NA), breaks = .lr_breaks,
    labels = .lr_percent) +
    ggplot2::scale_colour_manual(name = "LR pair",
      values = c(Ligand = "#D55E00", Receptor = "#0072B2")) +
    ggplot2::labs(x = "Cells expressing\n(% of all cells)",
      y = if (level == "pair") "LR pair" else "Pathway (best LR pair)") +
    ggplot2::facet_wrap(~"Ligand and receptor") +
    ggplot2::theme_bw()
}

#-------------------------------------------------------------------------------
# Share of each group expressing the ligands (left) and receptors (right)
.plot_lr_group <- function(res, rows, level) {
  groups <- colnames(res$group_lig)
  side_data <- function(units, shares, side) {
    if (level == "pair") {
      # One row per ligand or receptor
      keep <- !duplicated(units)
      rows_side <- units[keep]
      shares <- shares[keep, , drop = FALSE]
    } else {
      # One row per pathway: highest share among its ligands or receptors
      rows_side <- rows
      shares <- t(vapply(rows, function(r) {
        apply(shares[res$row == r, , drop = FALSE], 2, max)
      }, numeric(length(groups))))
    }
    data.frame(row = rep(rows_side, length(groups)),
      group = rep(groups, each = length(rows_side)),
      pct = as.vector(shares), side = side)
  }
  df <- rbind(
    side_data(res$ligand, res$group_lig, "Ligand"),
    side_data(res$receptor, res$group_rec, "Receptor"))
  df$row <- factor(df$row, levels = rev(unique(df$row)))
  df$group <- factor(df$group, levels = groups)
  
  ggplot2::ggplot(df, ggplot2::aes(.data$group, .data$row)) +
    ggplot2::geom_point(ggplot2::aes(size = .data$pct, colour = .data$pct)) +
    ggplot2::facet_wrap(~ side, scales = "free_y") +
    ggplot2::scale_size_area(max_size = 6, labels = .lr_percent,
      name = "Cells expressing\n(% of the group)") +
    ggplot2::scale_colour_viridis_c(labels = .lr_percent, guide = "legend",
      name = "Cells expressing\n(% of the group)") +
    ggplot2::labs(x = NULL, y = if (level == "pathway") "Pathway") +
    ggplot2::theme_bw() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45,
      hjust = 1))
}

#-------------------------------------------------------------------------------
.lr_percent <- function(x) paste0(signif(100 * x, 3), "%")

# Breaks for shares on a square-root scale, denser at low values
.lr_breaks <- function(limits) {
  b <- c(0, 0.01, 0.05, 0.1, 0.2, 0.5, 1)
  b[b <= max(limits)]
}

#-------------------------------------------------------------------------------
.validate_lr_plot_args <- function(res, level, view, pathway, top,
  threshold) {
  if (!all(c("pct_lig", "pct_rec", "pct_pair") %in% colnames(res))) {
    rlang::abort("'res' must be the result of lrExpression().")
  }
  if ((level == "pathway" || !is.null(pathway)) &&
      !"pathway" %in% colnames(res)) {
    rlang::abort("'res' has no 'pathway' column.")
  }
  if (!is.numeric(top) || length(top) != 1 || top < 1) {
    rlang::abort("'top' must be a single number, 1 or more.")
  }
  if (!is.null(threshold) && (!is.numeric(threshold) ||
      length(threshold) != 1 || threshold < 0 || threshold > 1)) {
    rlang::abort("'threshold' must be a single share of cells, 0 to 1.")
  }
  if (view == "group" && !"group_lig" %in% colnames(res)) {
    rlang::abort(c("'res' has no group shares.",
      "i" = "Use lrExpression(..., group = ) first."))
  }
}

#-------------------------------------------------------------------------------
# Subunits of each LR pair not found in the data, comma-separated
.lr_missing <- function(lr, subunits, genes) {
  vapply(seq_len(nrow(lr)), function(k) {
    g <- c(subunits[[lr$ligand[k]]], subunits[[lr$receptor[k]]])
    paste(unique(setdiff(g, genes)), collapse = ", ")
  }, character(1))
}

#-------------------------------------------------------------------------------
.validate_lr_args <- function(x, lr, assay, group, sep, min_count) {
  if (!methods::is(x, "SummarizedExperiment")) {
    rlang::abort(c("'x' must be a SummarizedExperiment.",
      "i" = "E.g. a SingleCellExperiment or a GraphSpaceExperiment."))
  }
  if (!(is.data.frame(lr) || methods::is(lr, "DataFrame")) ||
      !all(c("ligand", "receptor") %in% colnames(lr))) {
    rlang::abort(
      "'lr' must be a data.frame with columns 'ligand' and 'receptor'.")
  }
  if (anyNA(lr$ligand) || anyNA(lr$receptor)) {
    rlang::abort("Columns 'ligand' and 'receptor' can't have missing values.")
  }
  if (!assay %in% SummarizedExperiment::assayNames(x)) {
    rlang::abort(sprintf("Assay '%s' not found.", assay))
  }
  if (!is.null(group) &&
      !group %in% colnames(SummarizedExperiment::colData(x))) {
    rlang::abort(sprintf("Column '%s' not found in colData(x).", group))
  }
  if (!is.character(sep) || length(sep) != 1) {
    rlang::abort("'sep' must be a single character string.")
  }
  if (!is.numeric(min_count) || length(min_count) != 1 || min_count <= 0) {
    rlang::abort("'min_count' must be a single number above 0.")
  }
}
