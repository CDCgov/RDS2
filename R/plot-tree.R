# The recruitment tree plot.
#
# RDS draws this with igraph's base-graphics plotting plus a hand-rolled
# spiral packer for seed subtrees (rds.data.frame-plots.R:145-350, ~200
# lines). Two departures:
#
#   * IT RETURNS A ggplot. Every other plot in this package does, and a plot
#     you cannot facet, theme, or save with ggsave alongside the others is a
#     poor citizen. The layout is computed here and rendered with
#     geom_segment + geom_point.
#   * NO igraph DEPENDENCY. The plan had igraph as a hard Import for
#     layout.reingold.tilford. The layout below computes the same thing for
#     trees -- leaves left to right in depth-first order, internal nodes
#     centred over their children -- in about twenty lines. igraph is a large
#     compiled dependency and this was its only call site, so taking it on for
#     one layout of a strictly tree-shaped graph is a poor trade. (Recorded as
#     a deviation in the plan; easy to reverse.)
#
# Iterative, not recursive, for the same reason the rest of R/tree.R is: RDS
# chains can be long and R's expression-nesting limit is not.

# Greedy shelf packing of k boxes into rows: boxes are placed left to right
# in the order given, wrapping when the next box would cross `target`. Row
# height is the tallest box in the row. Returns per-box offsets, each box's
# row, and the realised bounding box. Shared by .tree_layout and
# .radial_layout, which differ only in how they choose `target`.
.shelf_pack <- function(w, h, gap, target) {
  k <- length(w)
  row_of <- integer(k)
  x_off <- numeric(k)
  cur <- 0; row <- 1L
  for (s in seq_len(k)) {
    if (cur > 0 && cur + w[s] > target) { row <- row + 1L; cur <- 0 }
    row_of[s] <- row
    x_off[s] <- cur
    cur <- cur + w[s] + gap
  }
  row_height <- vapply(seq_len(max(row_of)), function(r)
    max(h[row_of == r]), numeric(1))
  y_off <- c(0, cumsum(row_height[-length(row_height)] + gap))
  list(row_of = row_of, x_off = x_off, y_off = y_off,
       width = max(x_off + w),
       height = sum(row_height) + gap * (length(row_height) - 1))
}

# (x, y) for every subject, plus the seed subtree each belongs to.
#
# Leaves are placed left to right in depth-first order and internal nodes are
# centred over their children, which is the standard tidy-tree layout and is
# non-overlapping for any tree. Subtrees are then packed into rows, because a
# study with twenty seeds laid end to end is a strip a thousand units wide and
# twelve tall.
.tree_layout <- function(id, recruiter_id, gap = 2) {
  n <- length(id)
  parent <- .parent_index(id, recruiter_id)
  depth <- .tree_wave(id, recruiter_id)
  kids <- split(seq_len(n), parent)          # names are parent row indices
  roots <- which(is.na(parent))

  x <- rep(NA_real_, n)
  subtree <- integer(n)
  width <- numeric(length(roots))

  for (s in seq_along(roots)) {
    leaf <- 0
    stack <- roots[s]
    seen <- integer(0)
    while (length(stack)) {
      v <- stack[length(stack)]
      stack <- stack[-length(stack)]
      seen <- c(seen, v)
      subtree[v] <- s
      ch <- kids[[as.character(v)]]
      if (is.null(ch)) {
        leaf <- leaf + 1
        x[v] <- leaf
      } else {
        stack <- c(stack, rev(ch))           # rev so children pop left first
      }
    }
    # Internal nodes bottom-up: centred over their children. Deepest first, so
    # a node's children always already have positions.
    for (d in sort(unique(depth[seen]), decreasing = TRUE)) {
      for (v in seen[depth[seen] == d & is.na(x[seen])]) {
        x[v] <- mean(x[kids[[as.character(v)]]])
      }
    }
    width[s] <- max(1, leaf)
  }

  # Pack subtrees into rows, aiming for a roughly square figure rather than a
  # strip. The analytic target is kept even though .radial_layout below now
  # chooses its wrap width by search -- switching this layout over would
  # change every existing tree figure, a call for the author, not a refactor.
  height <- vapply(seq_along(roots), function(s)
    max(depth[subtree == s]) + 1, numeric(1))
  target <- max(max(width), sqrt(sum(width) * max(height)))
  pk <- .shelf_pack(width, height, gap, target)

  data.frame(
    x = x + pk$x_off[subtree],
    y = -(depth + pk$y_off[pk$row_of[subtree]]),
    depth = depth,
    subtree = subtree,
    parent = parent,
    stringsAsFactors = FALSE
  )
}

# (x, y) for every subject: each seed at the centre of a starburst.
#
# A subject's polar coordinates come from the tidy layout of its chain: the
# angle is its tidy x rescaled to the full circle, the radius is its wave.
# The wedges inherit the tidy layout's guarantee that same-depth nodes never
# share an x, so no two subjects coincide (polar coordinates are unique off
# the origin, and only the seed sits at radius 0). The largest angle is
# 2*pi*(span - 1)/span rather than 2*pi, which leaves one leaf slot of
# angular clearance between the first and last chain at the wrap.
#
# Packing decisions, made 2026-08-25 (both reversible):
#   * Subtrees are packed IN SEED ORDER, like the tidy layout, not sorted for
#     shelf density. Radial boxes are near-squares of similar size, so the
#     density gain from sorting is small, and order lets a reader find seed k.
#   * `gap` is absolute in layout units, as in the tidy layout; here a unit
#     is one wave of radius.
#   * The wrap width is chosen by SEARCH, not by formula. The tidy layout's
#     sqrt(area) target undershoots here because shelf packing is lossy --
#     each row is as tall as its tallest box and the greedy wrap strands
#     width -- which produced 2.4:1 tall figures on rdscascade10000
#     (measured 2026-08-25: boxes 9-20 wide, target 39.2, figure 31 x 76).
#     Every achievable wrap width is the width of some contiguous run of
#     subtrees, so all k(k+1)/2 of them are tried and the packing whose
#     bounding box is closest to square wins, ties broken toward less area.
.radial_layout <- function(id, recruiter_id, gap = 2) {
  lay <- .tree_layout(id, recruiter_id)
  n <- nrow(lay)
  x <- numeric(n)
  y <- numeric(n)
  ntree <- max(lay$subtree)
  w <- h <- numeric(ntree)
  for (s in seq_len(ntree)) {
    sel <- which(lay$subtree == s)
    tx <- lay$x[sel]
    span <- diff(range(tx)) + 1
    theta <- 2 * pi * (tx - min(tx)) / span
    x[sel] <- lay$depth[sel] * cos(theta)
    y[sel] <- lay$depth[sel] * sin(theta)
    x[sel] <- x[sel] - min(x[sel])
    y[sel] <- y[sel] - max(y[sel])          # top edge at 0, extends downward
    w[s] <- diff(range(x[sel])) + 1
    h[s] <- diff(range(y[sel])) + 1
  }
  candidates <- numeric(0)
  for (i in seq_len(ntree)) {
    run <- -gap
    for (j in i:ntree) {
      run <- run + w[j] + gap
      candidates <- c(candidates, run)
    }
  }
  best <- NULL
  for (target in unique(candidates)) {
    pk <- .shelf_pack(w, h, gap, target)
    score <- max(pk$width, pk$height) / min(pk$width, pk$height)
    area <- pk$width * pk$height
    if (is.null(best) || score < best$score - 1e-9 ||
        (score < best$score + 1e-9 && area < best$area)) {
      best <- list(pk = pk, score = score, area = area)
    }
  }
  pk <- best$pk

  data.frame(
    x = x + pk$x_off[lay$subtree],
    y = y - pk$y_off[pk$row_of[lay$subtree]],
    depth = lay$depth,
    subtree = lay$subtree,
    parent = lay$parent,
    stringsAsFactors = FALSE
  )
}

#' Plot the recruitment tree
#'
#' Draws each seed's recruitment chain as a tree, packed into rows. The single
#' most useful diagnostic picture of an RDS study: it shows chain length,
#' branching, which seeds did the work, and how a trait travels along the
#' chains.
#'
#' @param id,recruiter_id The recruitment tree. Resolved from same-named
#'   columns of `data` when not supplied.
#' @param color Optional variable to colour nodes by.
#' @param size Optional variable to size nodes by -- `degree` is the usual
#'   choice.
#' @param data Optional data frame the variables are resolved against.
#' @param layout `"tree"` draws each seed's chain as a tidy tree with wave
#'   increasing down the page. `"radial"` places each seed at the centre of
#'   its chain, with each recruit at a radius equal to its wave and at the
#'   angular position its chain holds in the tidy layout.
#' @param point_size Node size, or the range `c(min, max)` when `size` is
#'   given.
#' @param edge_color,edge_width Edge appearance.
#' @return A `ggplot`.
#' @details
#' Under `layout = "tree"`, nodes are laid out with leaves left to right in
#' depth-first order and internal nodes centred over their children; depth is
#' recruitment wave, so the vertical axis reads as time. Under
#' `layout = "radial"`, wave is instead the distance from the seed. Both
#' layouts are deterministic, and both pack the seeds' chains into rows to
#' keep the figure roughly square.
#' @examples
#' data(rdscascade5000)
#' rds_tree_plot(id, recruiter_id, data = rdscascade5000)
#'
#' # Colour by cascade state and size by network size.
#' rds_tree_plot(id, recruiter_id, color = cascade, size = degree,
#'               data = rdscascade5000)
#'
#' # Each seed is the start of a vertical tree.
#' rds_tree_plot(id, recruiter_id, color = cascade, data = rdscascade5000,
#'               layout = "tree")
#' @export
rds_tree_plot <- function(id, recruiter_id, color = NULL, size = NULL,
                          data = NULL, layout = c("radial", "tree"),
                          point_size = c(.25, 1),
                          edge_color = "grey70", edge_width = .5) {
  layout <- match.arg(layout)
  .m <- c(id = missing(id), recruiter_id = missing(recruiter_id))
  id <- .getvar(if (.m[["id"]]) NULL else enquo(id), data, "id")
  recruiter_id <- .getvar(if (.m[["recruiter_id"]]) NULL else
                          enquo(recruiter_id), data, "recruiter_id")
  # Captured once each: the quosure supplies both the value and the axis label,
  # and enquo() twice on one argument would deparse the same promise twice.
  q_color <- rlang::enquo(color)
  q_size <- rlang::enquo(size)
  color_val <- .mask_eval(q_color, data)
  size_val <- .mask_eval(q_size, data)
  color_lab <- .arg_label(q_color)
  size_lab <- .arg_label(q_size)

  .validate_tree(id, recruiter_id)
  lay <- switch(layout,
                tree = .tree_layout(id, recruiter_id),
                radial = .radial_layout(id, recruiter_id),
                stop("unknown layout: ", layout))

  # Edges as segments from parent to child. Seeds have no incoming edge.
  has_parent <- !is.na(lay$parent)
  edges <- data.frame(
    x = lay$x[lay$parent[has_parent]], y = lay$y[lay$parent[has_parent]],
    xend = lay$x[has_parent], yend = lay$y[has_parent])

  nodes <- lay
  if (!is.null(color_val)) nodes$.color <- color_val
  if (!is.null(size_val)) nodes$.size <- as.numeric(size_val)

  p <- ggplot2::ggplot() +
    ggplot2::geom_segment(
      data = edges,
      ggplot2::aes(x = .data$x, y = .data$y, xend = .data$xend,
                   yend = .data$yend),
      colour = edge_color, linewidth = edge_width)

  aes_node <- if (is.null(color_val)) {
    ggplot2::aes(x = .data$x, y = .data$y)
  } else {
    ggplot2::aes(x = .data$x, y = .data$y, colour = .data$.color)
  }
  if (!is.null(size_val)) {
    aes_node <- utils::modifyList(aes_node,
                                  ggplot2::aes(size = .data$.size))
    p <- p + ggplot2::geom_point(data = nodes, aes_node) +
      ggplot2::scale_size(range = range(point_size), name = size_lab)
  } else {
    p <- p + ggplot2::geom_point(data = nodes, aes_node,
                                 size = point_size[length(point_size)])
  }
  if (!is.null(color_val)) p <- p + ggplot2::labs(colour = color_lab)

  p +
    ggplot2::coord_equal() +
    ggplot2::labs(
      title = sprintf("Recruitment tree: %d subjects, %d seeds, %d waves",
                      length(id), sum(is.na(lay$parent)), max(lay$depth))) +
    ggplot2::theme_void() +
    ggplot2::theme(legend.position = "right")
}

# Label for an optional NSE argument: the expression as written, or NULL when
# it was not supplied. Takes the quosure, so `.data$hiv` labels as written
# rather than as the value it resolved to.
.arg_label <- function(quo) {
  if (is.null(quo)) return(NULL)
  lab <- rlang::as_label(rlang::quo_get_expr(quo))
  if (identical(lab, "NULL")) NULL else lab
}

#' Recruitment diagnostics for a tree
#'
#' Four views of how recruitment actually went: how the sample accumulated,
#' whether network size drifted as chains lengthened, whether recruitment was
#' dying out, and how evenly the seeds contributed.
#'
#' @inheritParams rds_validate_tree
#' @param degree Network size. Resolved from a `degree` column of `data` when
#'   not supplied.
#' @return A `ggplot` object.
#' @details
#' Read the third panel against the first: mean recruits per subject falling
#' below one means each wave is smaller than the last and the chains are
#' burning out, which caps how far the sample can travel from its seeds. The
#' fourth panel is the seed-level version of the same worry -- a sample whose
#' mass sits on one or two chains has less independent information than its
#' `n` suggests.
#'
#' This describes the recruitment tree, not any fitted model, so it takes the
#' tree directly. Pair it with [rds_tree_plot()], which shows the same
#' structure subject by subject rather than in aggregate.
#' @seealso [rds_tree_plot()], [rds_convergence_plot()]
#' @examples
#' data(rdswest)
#' rds_recruitment_plot(id, recruiter_id, degree, data = rdswest)
#' @export
rds_recruitment_plot <- function(id, recruiter_id, degree, data = NULL) {
  .m <- c(id = missing(id), recruiter_id = missing(recruiter_id),
          degree = missing(degree))
  id <- .getvar(if (.m[["id"]]) NULL else enquo(id), data, "id")
  recruiter_id <- .getvar(if (.m[["recruiter_id"]]) NULL else
                          enquo(recruiter_id), data, "recruiter_id")
  degree <- .getvar(if (.m[["degree"]]) NULL else enquo(degree), data,
                    "degree")
  .validate_tree(id, recruiter_id)

  wave <- .tree_wave(id, recruiter_id)
  n_rec <- .tree_n_recruits(id, recruiter_id)
  seed <- .tree_seed_id(id, recruiter_id)

  waves <- sort(unique(wave))
  chain <- sort(table(seed), decreasing = TRUE)
  by_wave <- function(v, fn) vapply(split(v, wave), fn, numeric(1))[
    as.character(waves)]

  # x is DISCRETE throughout: the by-wave panels are indexed by wave, an
  # integer, and a continuous axis would put breaks at 2.5 waves. It also lets
  # the last panel carry seed ids on the same column. Levels are set
  # explicitly because "10" sorts before "2" as a string, and because the
  # seeds are ordered by chain size rather than by name.
  lev <- c(as.character(waves), names(chain))
  panel <- function(lab, xx, yy) {
    data.frame(panel = lab, x = factor(as.character(xx), levels = lev),
               y = as.numeric(yy))
  }
  dat <- rbind(
    panel("Subjects recruited, by wave", waves, table(wave)[as.character(waves)]),
    panel("Mean network size, by wave", waves, by_wave(degree, mean)),
    panel("Mean recruits per subject, by wave", waves, by_wave(n_rec, mean)),
    panel("Chain size, by seed", names(chain), chain))
  dat$panel <- factor(dat$panel, levels = unique(dat$panel))

  ggplot2::ggplot(dat, ggplot2::aes(x = .data$x, y = .data$y)) +
    ggplot2::geom_col(fill = "grey35") +
    ggplot2::facet_wrap(~ .data$panel, scales = "free") +
    ggplot2::labs(x = NULL, y = NULL,
                  title = sprintf("Recruitment diagnostics: n = %d, %d seeds, %d waves",
                                  length(id), length(chain), max(wave))) +
    ggplot2::theme_bw() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(size = 7))
}
