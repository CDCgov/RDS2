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
  # strip. Greedy left-to-right with a wrap at `target`.
  height <- vapply(seq_along(roots), function(s)
    max(depth[subtree == s]) + 1, numeric(1))
  target <- max(max(width), sqrt(sum(width) * max(height)))
  row_of <- integer(length(roots))
  x_off <- numeric(length(roots))
  cur <- 0; row <- 1L
  for (s in seq_along(roots)) {
    if (cur > 0 && cur + width[s] > target) { row <- row + 1L; cur <- 0 }
    row_of[s] <- row
    x_off[s] <- cur
    cur <- cur + width[s] + gap
  }
  row_height <- vapply(seq_len(max(row_of)), function(r)
    max(height[row_of == r]), numeric(1))
  y_off <- c(0, cumsum(row_height[-length(row_height)] + gap))

  data.frame(
    x = x + x_off[subtree],
    y = -(depth + y_off[row_of[subtree]]),
    depth = depth,
    subtree = subtree,
    parent = parent,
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
#' @param point_size Node size, or the range `c(min, max)` when `size` is
#'   given.
#' @param edge_color,edge_width Edge appearance.
#' @return A `ggplot`.
#' @details
#' Nodes are laid out with leaves left to right in depth-first order and
#' internal nodes centred over their children; seeds are packed into rows to
#' keep the figure roughly square. Depth is recruitment wave, so the vertical
#' axis reads as time.
#' @examples
#' data(rdscascade5000)
#' rds_tree_plot(id, recruiter_id, data = rdscascade5000)
#'
#' # Colour by cascade state and size by network size.
#' rds_tree_plot(id, recruiter_id, color = cascade, size = degree,
#'               data = rdscascade5000)
#' @export
rds_tree_plot <- function(id, recruiter_id, color = NULL, size = NULL,
                          data = NULL, point_size = c(1, 4),
                          edge_color = "grey70", edge_width = 0.3) {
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
  lay <- .tree_layout(id, recruiter_id)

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
