# Cross-species heatmaps: an overview of all significant matches plus a
# readable zoom on the top matches per query cluster.

# Reference label used in the combined comparison: "species | tissue | cell type",
# leaving out the tissue when the cell type already starts with it
# ("Root" + "Root cap" -> "species | Root cap").
ref_label <- function(species, tissue, cell_type, sep = " | ") {
  tl <- tolower(tissue); cl <- tolower(cell_type)
  drop <- cl == tl | startsWith(cl, paste0(tl, " "))
  ifelse(drop, paste(species, cell_type, sep = sep),
         paste(species, tissue, cell_type, sep = sep))
}

# "arabidopsis_thaliana" -> "A. thaliana"
species_short <- function(species) {
  vapply(strsplit(as.character(species), "_"), function(p)
    paste0(toupper(substr(p[1], 1, 1)), ". ", paste(p[-1], collapse = " ")),
    character(1))
}

# Query clusters in numeric order when they are numbers, otherwise by name.
order_clusters <- function(x) {
  x <- unique(as.character(x))
  x[order(suppressWarnings(as.numeric(x)), x)]
}

# Accept an omg() result, its $combined table, or compare_15species_all.csv.
as_combined <- function(result) {
  if (is.character(result)) result <- utils::read.csv(result, stringsAsFactors = FALSE)
  if (is.list(result) && !is.data.frame(result)) result <- result$combined
  if (is.null(result) || !is.data.frame(result) || nrow(result) == 0)
    stop("No combined comparison table found.")
  d <- as.data.frame(result, stringsAsFactors = FALSE)
  d$reference_cell_types <- as.character(d$reference_cell_types)
  d$query_clusters <- as.character(d$query_clusters)
  d$display <- if (all(c("species", "tissue", "cell_type") %in% names(d))) {
    ref_label(species_short(d$species), d$tissue, d$cell_type)
  } else {
    d$reference_cell_types
  }
  d
}

# Reference cell types with at least one significant match, ordered cluster by
# cluster and then by p-value, which gives the diagonal layout.
significant_order <- function(d, qc) {
  ref_order <- character(0)
  for (q in qc) {
    x <- d[d$query_clusters == q & d$significant == "Yes", , drop = FALSE]
    x <- x[order(x$p_value), , drop = FALSE]
    ref_order <- c(ref_order, setdiff(x$reference_cell_types, ref_order))
  }
  ref_order
}

heat_fill <- function(cap) {
  ggplot2::scale_fill_gradient(low = "#f7fcf5", high = "#00441b", limits = c(0, cap),
                               name = paste0("-log10(p)\n(capped at ", cap, ")"))
}

# Labelled heatmap of the given reference cell types (rows) by query cluster.
labelled_heatmap <- function(d, refs, qc, cap, title, subtitle, text_size = 3.6) {
  m <- d[d$reference_cell_types %in% refs, , drop = FALSE]
  lab <- stats::setNames(m$display, m$reference_cell_types)[refs]
  m$row <- factor(m$reference_cell_types, levels = rev(refs), labels = rev(unname(lab)))
  m$query_clusters <- factor(m$query_clusters, levels = qc)
  m$score <- pmin(m$negative_log10_p_value, cap)
  m$txt <- ifelse(m$significant == "Yes", m$number_OMGs, "")
  m$dark <- m$score > cap * 0.6
  ggplot2::ggplot(m, ggplot2::aes(x = query_clusters, y = row, fill = score)) +
    ggplot2::geom_tile(color = "white", linewidth = 0.5) +
    ggplot2::geom_text(ggplot2::aes(label = txt, color = dark), size = text_size,
                       fontface = "bold", show.legend = FALSE) +
    ggplot2::scale_color_manual(values = c(`FALSE` = "black", `TRUE` = "white")) +
    heat_fill(cap) +
    ggplot2::scale_x_discrete(position = "top") +
    ggplot2::theme_minimal(base_size = 13) +
    ggplot2::theme(axis.text.y = ggplot2::element_text(size = 11, color = "black"),
                   axis.text.x = ggplot2::element_text(size = 13, face = "bold", color = "black"),
                   panel.grid = ggplot2::element_blank()) +
    ggplot2::labs(x = "Query cluster", y = NULL, title = title, subtitle = subtitle)
}

#' Cross-species heatmap of OMG matches
#'
#' Draws the combined comparison from \code{omg()}. With \code{top_n} set, the
#' figure has two parts: (A) an overview of every reference cell type with a
#' significant match, small and unlabelled, sorted cluster by cluster and then
#' by p-value, with the top matches outlined; and (B) a labelled zoom on the
#' \code{top_n} best matches for each query cluster. With \code{top_n = NULL},
#' it draws all significant matches with labels.
#'
#' @param result An \code{omg()} result, its \code{$combined} table, or the
#'   path to a \code{compare_15species_all.csv} file.
#' @param top_n Number of top matches per query cluster to show in the zoom,
#'   or \code{NULL} for the full labelled heatmap of all significant matches.
#' @param file Optional output file (\code{.pdf} or \code{.png}).
#' @param cap Upper limit of the colour scale, in -log10(p).
#' @return The figure, invisibly: a ggplot, or a grid table for the overview
#'   and zoom figure (draw it with \code{grid::grid.draw()}).
#' @examples
#' \dontrun{
#' res <- omg("my_markers.csv")
#' omg_heatmap(res, top_n = 3, file = "heatmap_top3.pdf")
#' omg_heatmap(res, top_n = NULL, file = "heatmap_significant.pdf")
#' }
#' @export
omg_heatmap <- function(result, top_n = 3, file = NULL, cap = 20) {
  d <- as_combined(result)
  qc <- order_clusters(d$query_clusters)
  ref_order <- significant_order(d, qc)
  if (length(ref_order) == 0) {
    message("No significant matches to draw.")
    return(invisible(NULL))
  }
  n_all <- length(unique(d$reference_cell_types))

  if (is.null(top_n)) {
    p <- labelled_heatmap(
      d, ref_order, qc, cap,
      title = sprintf("All significant matches (%d of %d reference cell types)",
                      length(ref_order), n_all),
      subtitle = "Sorted by cluster, then p-value. Numbers = shared OMGs; blank = not significant",
      text_size = 3.2)
    h <- length(ref_order) * 0.22 + 2.5
    if (!is.null(file))
      ggplot2::ggsave(file, p, width = max(9, length(qc) * 0.6 + 6), height = h,
                      limitsize = FALSE, bg = "white")
    return(invisible(p))
  }

  sig <- d[d$significant == "Yes", , drop = FALSE]
  sig <- sig[order(match(sig$query_clusters, qc), sig$p_value), , drop = FALSE]
  top <- do.call(rbind, lapply(split(sig, factor(sig$query_clusters, levels = qc)),
                               function(x) utils::head(x, top_n)))
  top_refs <- unique(top$reference_cell_types)

  o <- d[d$reference_cell_types %in% ref_order, , drop = FALSE]
  o$ref <- factor(o$reference_cell_types, levels = ref_order)
  o$query_clusters <- factor(o$query_clusters, levels = rev(qc))
  o$score <- pmin(o$negative_log10_p_value, cap)
  top$ref <- factor(top$reference_cell_types, levels = ref_order)
  top$query_clusters <- factor(top$query_clusters, levels = rev(qc))

  p1 <- ggplot2::ggplot(o, ggplot2::aes(x = ref, y = query_clusters, fill = score)) +
    ggplot2::geom_tile() +
    heat_fill(cap) +
    ggplot2::geom_tile(data = top, ggplot2::aes(x = ref, y = query_clusters),
                       inherit.aes = FALSE, fill = NA, color = "#d7301f", linewidth = 0.7) +
    ggplot2::theme_minimal(base_size = 13) +
    ggplot2::theme(axis.text.x = ggplot2::element_blank(),
                   axis.ticks.x = ggplot2::element_blank(),
                   axis.text.y = ggplot2::element_text(size = 11, face = "bold", color = "black"),
                   panel.grid = ggplot2::element_blank(), legend.position = "none") +
    ggplot2::labs(
      x = sprintf("%d reference cell types with a significant match (of %d), sorted by cluster then p-value",
                  length(ref_order), n_all),
      y = "Cluster", title = "A. Overview: all significant matches",
      subtitle = sprintf("Red boxes = top %d matches per cluster, shown in B", top_n))

  p2 <- labelled_heatmap(
    d, top_refs, qc, cap,
    title = sprintf("B. Zoom: top %d matches per cluster", top_n),
    subtitle = "Numbers = shared OMGs; blank = not significant")

  h1 <- max(2.5, length(qc) * 0.25 + 1.5)
  h2 <- length(top_refs) * 0.32 + 2.5
  g <- gridExtra::arrangeGrob(p1, p2, ncol = 1, heights = c(h1, h2))
  if (!is.null(file))
    ggplot2::ggsave(file, g, width = max(12, length(qc) * 0.6 + 7), height = h1 + h2,
                    limitsize = FALSE, bg = "white")
  invisible(g)
}
