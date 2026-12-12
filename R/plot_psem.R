#' Plotting of Piecewise Structural Equation Models
#'
#' @description Draws a path diagram of a [psem()] fit, or of a table of
#'   coefficients in the format returned by [coefs()] (e.g. saved with
#'   `write.csv()` and read back with `read.csv()`), so a model can be plotted
#'   without refitting it. In an interactive
#'   session it opens an editor (Shiny) where variables and
#'   coefficient labels can be dragged and relabelled, and line widths and
#'   colours can be toggled; on "Done" the static figure is drawn and the
#'   layout is returned. Otherwise a static figure is drawn with ggplot2.
#'   Correlated errors (`%~~%`) are drawn as curved two-headed arrows between
#'   the same variable boxes.
#'
#' @param x a [psem()] object, or a data frame with the [coefs()] columns
#'   `Response`, `Predictor`, `Estimate`, `Std.Estimate` and `P.Value`
#'   (correlated errors keep their `~~` prefix; other columns are ignored)
#' @param layout optional layout from a previous call: a list with `nodes`
#'   (name, x, y, label), `labels` (from, to, t, d, text) and `options`
#'   (alpha, scale_width, color_sign, min_width, max_width, head_scale,
#'   font_scale, colors)
#' @param interactive open the editor? Defaults to [base::interactive()]
#' @param show `"std"` (standardized) or `"unstd"` coefficients
#' @param ns_dashed if `TRUE`, paths with P > `alpha` are dashed
#' @param alpha significance level for `ns_dashed` and `color_sign`
#' @param digits decimal places shown for coefficients
#' @param scale_width if `TRUE`, line width is proportional to the absolute
#'   standardized coefficient (capped at 1); paths without one keep the default width
#' @param color_sign if `TRUE`, positive paths are blue, negative paths are
#'   vermillion, and paths with P > `alpha` are grey (Okabe-Ito colours)
#' @param min_width line width at a standardized coefficient of 0, when
#'   `scale_width = TRUE`, so small effects stay visible
#' @param max_width line width at an absolute standardized coefficient of 1,
#'   when `scale_width = TRUE`; arrowheads grow with line width
#' @param head_scale multiplier for arrowhead size (arrowheads also grow
#'   with line width)
#' @param font_scale multiplier for text size; boxes and the default
#'   coefficient offsets grow with it
#' @param colors named vector of colours for `pos`itive, `neg`ative and
#'   non-significant (`ns`) paths, used when `color_sign = TRUE`
#' @param ... ignored
#'
#' @details Settings stored in `layout$options` are used unless
#'   `alpha`, `scale_width`, `color_sign`, `min_width`, `max_width`, `head_scale`,
#'   `font_scale` or `colors` are given explicitly.
#'   In the editor, double-click a variable or coefficient to edit its text.
#'
#' @return Static mode: a ggplot object. Editor mode: the layout (invisibly),
#'   which can be passed back as `layout`.
#'
#' @examples
#' data(keeley)
#'
#' mod <- psem(
#'   lm(rich ~ cover, data = keeley),
#'   lm(cover ~ firesev, data = keeley),
#'   lm(firesev ~ age, data = keeley),
#'   data = keeley
#' )
#'
#' plot(mod, interactive = FALSE)
#'
#' plot(mod, interactive = FALSE, scale_width = FALSE, color_sign = FALSE)
#'
#' # from a saved coefficient table, without refitting
#' f <- tempfile(fileext = ".csv")
#' write.csv(coefs(mod), f, row.names = FALSE)
#' plot_psem(read.csv(f), interactive = FALSE)
#'
#' \dontrun{
#' lay <- plot(mod)                 # opens the editor
#' plot(mod, layout = lay, interactive = FALSE)
#' }
#'
#' @importFrom ggplot2 .data
#' @export
plot_psem <- function(x, layout = NULL, interactive = base::interactive(),
                      show = "std", ns_dashed = TRUE, alpha = 0.05,
                      digits = 3, scale_width = TRUE, color_sign = TRUE,
                      min_width = 0.4, max_width = 5, head_scale = 1, font_scale = 1.3,
                      colors = c(pos = "#0072B2", neg = "#D55E00", ns = "#999999"),
                      ...) {
  
  # settings saved by the editor, unless given explicitly
  opt <- layout$options
  if (!is.null(opt)) {
    if (missing(alpha)       && !is.null(opt$alpha))       alpha       <- opt$alpha
    if (missing(scale_width) && !is.null(opt$scale_width)) scale_width <- opt$scale_width
    if (missing(color_sign)  && !is.null(opt$color_sign))  color_sign  <- opt$color_sign
    if (missing(min_width)   && !is.null(opt$min_width))   min_width   <- opt$min_width
    if (missing(max_width)   && !is.null(opt$max_width))   max_width   <- opt$max_width
    if (missing(head_scale)  && !is.null(opt$head_scale))  head_scale  <- opt$head_scale
    if (missing(font_scale)  && !is.null(opt$font_scale))  font_scale  <- opt$font_scale
    if (missing(colors)      && !is.null(opt$colors))      colors      <- opt$colors
  }
  
  if (interactive && !requireNamespace("shiny", quietly = TRUE)) {
    message("Install 'shiny' to use the editor; drawing a static plot instead.")
    interactive <- FALSE
  }
  
  if (!interactive)
    return(psem_static_plot(x, layout, show, ns_dashed, alpha, digits,
                            scale_width, color_sign, max_width, colors, head_scale,
                            font_scale, min_width))
  
  lay <- psem_editor(x, layout, show, ns_dashed, alpha, digits,
                     scale_width, color_sign, max_width, colors, head_scale,
                     font_scale, min_width)
  o <- lay$options
  print(psem_static_plot(x, lay, show, ns_dashed, o$alpha, digits,
                         o$scale_width, o$color_sign, o$max_width, o$colors,
                         o$head_scale, o$font_scale, o$min_width))
  invisible(lay)
}


#' @rdname plot_psem
#' @method plot psem
#' @export
plot.psem <- function(x, ...) plot_psem(x, ...)


# path table shared by the static plot and the editor
psem_plot_data <- function(x, show, ns_dashed, alpha, digits) {
  
  if (inherits(x, "psem")) {
    ctab <- coefs(x)
  } else {
    if (!is.data.frame(x))
      stop("'x' must be a psem object or a data frame of coefficients as returned by coefs()")
    need <- c("Response", "Predictor", "Estimate", "Std.Estimate", "P.Value")
    miss <- setdiff(need, names(x))
    if (length(miss) > 0)
      stop("coefficient table is missing column(s): ", paste(miss, collapse = ", "))
    ctab <- x
  }
  
  # correlated errors are listed as ~~var: strip prefix, flag as two-headed
  cor_err <- grepl("^~~", as.character(ctab$Predictor))
  from <- sub("^~~", "", as.character(ctab$Predictor))
  to   <- sub("^~~", "", as.character(ctab$Response))
  
  est  <- suppressWarnings(as.numeric(if (show == "std") ctab$Std.Estimate else ctab$Estimate))
  pval <- suppressWarnings(as.numeric(ctab$P.Value))
  
  # direction and size of effect from the standardized coefficient
  b   <- suppressWarnings(as.numeric(ctab$Std.Estimate))
  dir <- sign(ifelse(is.na(b), suppressWarnings(as.numeric(ctab$Estimate)), b))
  
  data.frame(
    from    = from,
    to      = to,
    cor_err = cor_err,
    text    = ifelse(is.na(est), "", formatC(est, format = "f", digits = digits)),
    dashed  = ns_dashed & !is.na(pval) & pval > alpha,
    b       = b,
    dir     = dir,
    sig     = !is.na(pval) & pval <= alpha
  )
}


# line colour and width for each path
psem_edge_style <- function(pd, scale_width, color_sign, max_width,
                            colors = c(pos = "#0072B2", neg = "#D55E00", ns = "#999999"),
                            min_width = 0.4) {
  list(
    col = if (color_sign) ifelse(!pd$sig, colors[["ns"]],
                                 ifelse(pd$dir > 0, colors[["pos"]], colors[["neg"]]))
    else rep("black", nrow(pd)),
    lw  = if (scale_width) ifelse(is.na(pd$b), max(0.5, min_width),
                                  min_width + (max_width - min_width) * pmin(abs(pd$b), 1))
    else rep(0.5, nrow(pd))
  )
}


# box size in layout units, shared by the static plot and the editor
psem_box_width  <- function(label, font_scale = 1) pmax(1, 0.13 * nchar(label) + 0.5) * font_scale
psem_box_height <- function(font_scale = 1) 0.6 * font_scale


# layered (Sugiyama) layout, exogenous on the left; correlated errors excluded
psem_default_layout <- function(vars, from, to) {
  
  depth <- stats::setNames(rep(0, length(vars)), vars)
  for (i in seq_along(vars)) for (j in seq_along(from))
    depth[to[j]] <- max(depth[to[j]], depth[from[j]] + 1)
  
  ig  <- igraph::graph_from_data_frame(data.frame(from, to),
                                       vertices = data.frame(name = vars))
  nm  <- igraph::V(ig)$name
  sug <- igraph::layout_with_sugiyama(ig, layers = depth[nm] + 1)
  
  data.frame(name = nm, x = unname(depth[nm]) * 3, y = -sug$layout[, 1] * 1.5,
             label = nm)
}


# coefficient labels are anchored to their path: t = position along it (0-1),
# d = sideways offset (layout units, + = left of the from -> to direction),
# c = extra sideways offset per unit path length (the bulge of correlated-error arcs)
psem_anchor_xy <- function(nl, ll) {
  f <- match(ll$from, nl$name); t <- match(ll$to, nl$name)
  vx <- nl$x[t] - nl$x[f]; vy <- nl$y[t] - nl$y[f]
  len <- sqrt(vx^2 + vy^2)
  off <- ll$d + ll$c * len
  ll$x <- nl$x[f] + ll$t * vx - off * vy / len
  ll$y <- nl$y[f] + ll$t * vy + off * vx / len
  ll
}

# inverse: anchor (t, d) from a label position
psem_anchor_td <- function(nl, ll) {
  f <- match(ll$from, nl$name); t <- match(ll$to, nl$name)
  vx <- nl$x[t] - nl$x[f]; vy <- nl$y[t] - nl$y[f]
  len <- sqrt(vx^2 + vy^2)
  wx <- ll$x - nl$x[f]; wy <- ll$y - nl$y[f]
  ll$t <- (wx * vx + wy * vy) / len^2
  ll$d <- (-wx * vy + wy * vx) / len - ll$c * len
  ll
}

# sides each path attaches to: "auto" (directed: where the straight line meets
# the box edge) or "top"/"bottom"/"left"/"right" (midpoint of that side).
# Correlated errors on "auto" attach both ends to the same outward-facing side:
# left/right when the boxes are stacked vertically, top/bottom when side by side.
psem_sides <- function(pd, nl, layout, resolve = TRUE) {
  
  sd <- data.frame(from = pd$from, to = pd$to,
                   from_side = "auto", to_side = "auto")
  
  sp <- layout$paths
  if (!is.null(sp)) {
    i   <- match(paste(sd$from, sd$to), paste(sp$from, sp$to))
    hit <- !is.na(i)
    sd$from_side[hit] <- as.character(sp$from_side[i[hit]])
    sd$to_side[hit]   <- as.character(sp$to_side[i[hit]])
  }
  if (!resolve) return(sd)
  
  f <- match(pd$from, nl$name); t <- match(pd$to, nl$name)
  cx <- mean(range(nl$x)); cy <- mean(range(nl$y))
  vert <- abs(nl$y[t] - nl$y[f]) > abs(nl$x[t] - nl$x[f])
  
  # pick the side with fewer other paths leaving the two boxes that way;
  # on a tie, the side facing out from the centre of the diagram
  busy <- function(i, side) {
    ends <- c(pd$from[i], pd$to[i])
    other <- which(!pd$cor_err & (pd$from %in% ends | pd$to %in% ends))
    a <- match(ifelse(pd$from[other] %in% ends, pd$from[other], pd$to[other]), nl$name)
    b <- match(ifelse(pd$from[other] %in% ends, pd$to[other], pd$from[other]), nl$name)
    ddx <- nl$x[b] - nl$x[a]; ddy <- nl$y[b] - nl$y[a]
    sum(switch(side, right = ddx > 0, left = ddx < 0, top = ddy > 0, bottom = ddy < 0))
  }
  out <- rep(NA_character_, nrow(pd))
  for (i in which(pd$cor_err)) {
    mx <- (nl$x[f[i]] + nl$x[t[i]]) / 2; my <- (nl$y[f[i]] + nl$y[t[i]]) / 2
    cand <- if (vert[i]) c("right", "left") else c("bottom", "top")
    tie  <- if (vert[i]) { if (mx >= cx) "right" else "left" } else { if (my <= cy) "bottom" else "top" }
    n1 <- busy(i, cand[1]); n2 <- busy(i, cand[2])
    out[i] <- if (n1 < n2) cand[1] else if (n2 < n1) cand[2] else tie
  }
  
  for (k in c("from_side", "to_side"))
    sd[[k]] <- ifelse(pd$cor_err & sd[[k]] == "auto", out, sd[[k]])
  sd
}

# midpoint of a box side, and the outward direction from it
psem_port <- function(x, y, w, h, side) {
  switch(side,
         right  = c(x + w / 2, y,         1,  0),
         left   = c(x - w / 2, y,        -1,  0),
         top    = c(x,         y + h / 2,  0,  1),
         bottom = c(x,         y - h / 2,  0, -1))
}

# geometry of every path: points along it and arrowhead tips/directions
# (layout units). Heads are trimmed off the line so it stops at their base.
psem_geometry <- function(pd, nl, sd, h, hl) {
  
  f <- match(pd$from, nl$name); t <- match(pd$to, nl$name)
  out <- vector("list", nrow(pd))
  
  for (i in seq_len(nrow(pd))) {
    a <- f[i]; b <- t[i]
    dx <- nl$x[b] - nl$x[a]; dy <- nl$y[b] - nl$y[a]
    
    # end points: side midpoint if a side is set, else where the line meets the edge
    end_pt <- function(j, sgn, side) {
      if (side != "auto") return(psem_port(nl$x[j], nl$y[j], nl$w[j], h, side))
      s <- min(nl$w[j] / 2 / abs(dx), h / 2 / abs(dy))
      c(nl$x[j] + sgn * dx * s, nl$y[j] + sgn * dy * s, sgn * dx, sgn * dy)
    }
    A <- end_pt(a,  1, sd$from_side[i])
    B <- end_pt(b, -1, sd$to_side[i])
    
    if (!pd$cor_err[i]) {
      # straight path; head at B pointing along the line
      u <- c(B[1] - A[1], B[2] - A[2]); L <- sqrt(sum(u^2)); u <- u / L
      hh <- min(hl[i], 0.45 * L)
      out[[i]] <- list(x = c(A[1], B[1] - u[1] * hh), y = c(A[2], B[2] - u[2] * hh),
                       heads = list(c(B[1], B[2], u, hh)),
                       mid = c((A[1] + B[1]) / 2, (A[2] + B[2]) / 2), n = NULL)
    } else {
      # correlated error: cubic arc leaving and entering along the side normals
      nA <- A[3:4] / sqrt(sum(A[3:4]^2)); nB <- B[3:4] / sqrt(sum(B[3:4]^2))
      D  <- sqrt((B[1] - A[1])^2 + (B[2] - A[2])^2)
      k  <- 0.3 * D + 0.4 * h / 0.6
      P1 <- A[1:2] + nA * k; P2 <- B[1:2] + nB * k
      tt <- seq(0, 1, length.out = 80)
      bx <- (1 - tt)^3 * A[1] + 3 * (1 - tt)^2 * tt * P1[1] + 3 * (1 - tt) * tt^2 * P2[1] + tt^3 * B[1]
      by <- (1 - tt)^3 * A[2] + 3 * (1 - tt)^2 * tt * P1[2] + 3 * (1 - tt) * tt^2 * P2[2] + tt^3 * B[2]
      hh <- min(hl[i], 0.3 * D)
      keep <- sqrt((bx - A[1])^2 + (by - A[2])^2) > hh & sqrt((bx - B[1])^2 + (by - B[2])^2) > hh
      nm <- nA + nB; nm <- if (sum(nm^2) > 1e-9) nm / sqrt(sum(nm^2)) else nA
      out[[i]] <- list(x = c(A[1] + nA[1] * hh, bx[keep], B[1] + nB[1] * hh),
                       y = c(A[2] + nA[2] * hh, by[keep], B[2] + nB[2] * hh),
                       heads = list(c(A[1], A[2], -nA, hh), c(B[1], B[2], -nB, hh)),
                       mid = c(bx[41], by[41]), n = nm)
    }
  }
  out
}

# node layout and label anchors/positions in layout units
psem_layout <- function(pd, layout, font_scale = 1) {
  
  vars <- unique(c(pd$from, pd$to))
  
  nl <- layout$nodes
  if (is.null(nl))
    nl <- psem_default_layout(vars, pd$from[!pd$cor_err], pd$to[!pd$cor_err])
  if (is.null(nl$label)) nl$label <- nl$name
  nl$w <- psem_box_width(nl$label, font_scale)
  h <- psem_box_height(font_scale)
  
  sd <- psem_sides(pd, nl, layout)
  f <- match(pd$from, nl$name); t <- match(pd$to, nl$name)
  vx <- nl$x[t] - nl$x[f]; vy <- nl$y[t] - nl$y[f]
  
  # default anchors: middle of a directed path, 0.25 units above it
  # (right of a vertical one); correlated errors just outside their arc
  off <- 0.25 * font_scale
  up  <- vx > 0 | (vx == 0 & vy < 0)
  ll <- data.frame(from = pd$from, to = pd$to, text = pd$text,
                   t = 0.5, d = ifelse(up, off, -off), c = 0, moved = FALSE)
  
  if (any(pd$cor_err)) {
    g <- psem_geometry(pd, nl, sd, h, rep(0, nrow(pd)))
    ce <- which(pd$cor_err)
    pos <- t(vapply(g[ce], function(z) z$mid + z$n * off, numeric(2)))
    tmp <- psem_anchor_td(nl, data.frame(from = pd$from[ce], to = pd$to[ce], c = 0,
                                         x = pos[, 1], y = pos[, 2]))
    ll$t[ce] <- tmp$t; ll$d[ce] <- tmp$d
  }
  
  # saved labels: anchors (t, d), or older absolute positions (x, y)
  sl <- layout$labels
  if (!is.null(sl)) {
    i   <- match(paste(ll$from, ll$to), paste(sl$from, sl$to))
    hit <- !is.na(i)
    if (!is.null(sl$t) && !is.null(sl$d)) {
      pl <- hit; pl[hit] <- !is.na(sl$t[i[hit]])      # NA anchor = default position
      ll$t[pl] <- sl$t[i[pl]]; ll$d[pl] <- sl$d[i[pl]]; ll$moved[pl] <- TRUE
    } else if (!is.null(sl$x) && !is.null(sl$y)) {
      tmp <- ll[hit, ]; tmp$x <- sl$x[i[hit]]; tmp$y <- sl$y[i[hit]]
      tmp <- psem_anchor_td(nl, tmp)
      ll$t[hit] <- tmp$t; ll$d[hit] <- tmp$d; ll$moved[hit] <- TRUE
    }
    if (!is.null(sl$text)) ll$text[hit] <- sl$text[i[hit]]
  }
  
  list(nodes = nl, labels = psem_anchor_xy(nl, ll), sides = sd,
       sides_raw = psem_sides(pd, nl, layout, resolve = FALSE))
}


# arrowhead length in layout units
psem_head_length <- function(lw, head_scale) (0.25 + 0.12 * lw) * head_scale

# line width in layout units (lw is the width scale used by the editor too)
psem_line_width <- function(lw) 0.04 * lw

# filled arrowhead triangle with its tip at (x, y), pointing along (ux, uy);
# always at least 1.6 x as wide as its line
psem_head <- function(x, y, ux, uy, len, id, line_w = 0) {
  bx <- x - ux * len; by <- y - uy * len
  hw <- max(0.45 * len, 0.8 * line_w)
  data.frame(x = c(x, bx - uy * hw, bx + uy * hw),
             y = c(y, by + ux * hw, by - ux * hw),
             id = id)
}

# a path of width w (layout units) as filled polygons, split into dashes if needed
psem_ribbon <- function(x, y, w, dashed, id) {
  
  sl  <- sqrt(diff(x)^2 + diff(y)^2)
  cum <- c(0, cumsum(sl)); total <- cum[length(cum)]
  if (total <= 0) return(NULL)
  
  at <- function(s) {                               # point at distance s along the path
    j <- min(max(findInterval(s, cum, rightmost.closed = TRUE), 1), length(sl))
    f <- if (sl[j] > 0) (s - cum[j]) / sl[j] else 0
    c(x[j] + f * (x[j + 1] - x[j]), y[j] + f * (y[j + 1] - y[j]))
  }
  
  if (dashed) {
    on <- max(0.22, 4 * w); off <- max(0.14, 2.5 * w)
    starts <- seq(0, total, by = on + off)
    pieces <- lapply(starts, function(a) c(a, min(a + on, total)))
  } else pieces <- list(c(0, total))
  
  polys <- lapply(seq_along(pieces), function(k) {
    a <- pieces[[k]][1]; b <- pieces[[k]][2]
    inner <- which(cum > a & cum < b)
    px <- c(at(a)[1], x[inner], at(b)[1]); py <- c(at(a)[2], y[inner], at(b)[2])
    n  <- length(px); if (n < 2) return(NULL)
    tx <- c(px[2] - px[1], px[3:n] - px[1:(n - 2)], px[n] - px[n - 1])[seq_len(n)]
    ty <- c(py[2] - py[1], py[3:n] - py[1:(n - 2)], py[n] - py[n - 1])[seq_len(n)]
    if (n == 2) { tx <- rep(px[2] - px[1], 2); ty <- rep(py[2] - py[1], 2) }
    tl <- sqrt(tx^2 + ty^2); nx <- -ty / tl * w / 2; ny <- tx / tl * w / 2
    data.frame(x = c(px + nx, rev(px - nx)), y = c(py + ny, rev(py - ny)),
               id = paste0(id, "_", k))
  })
  do.call(rbind, polys)
}

# static figure drawn with ggplot2 at the exact layout coordinates
psem_static_plot <- function(x, layout = NULL, show = "std",
                             ns_dashed = TRUE, alpha = 0.05, digits = 3,
                             scale_width = TRUE, color_sign = TRUE,
                             max_width = 5,
                             colors = c(pos = "#0072B2", neg = "#D55E00", ns = "#999999"),
                             head_scale = 1, font_scale = 1.3, min_width = 0.4) {
  
  pd  <- psem_plot_data(x, show, ns_dashed, alpha, digits)
  st  <- psem_edge_style(pd, scale_width, color_sign, max_width, colors, min_width)
  lay <- psem_layout(pd, layout, font_scale)
  nl  <- lay$nodes
  ll  <- lay$labels
  h   <- psem_box_height(font_scale)
  
  g <- psem_geometry(pd, nl, lay$sides, h, psem_head_length(st$lw, head_scale))
  
  lw_u <- psem_line_width(st$lw)
  
  lines <- do.call(rbind, lapply(seq_along(g), function(i) {
    r <- psem_ribbon(g[[i]]$x, g[[i]]$y, lw_u[i], pd$dashed[i], paste0("l", i))
    if (!is.null(r)) r$col <- st$col[i]
    r
  }))
  heads <- do.call(rbind, unlist(lapply(seq_along(g), function(i)
    lapply(seq_along(g[[i]]$heads), function(j) {
      hd <- g[[i]]$heads[[j]]
      cbind(psem_head(hd[1], hd[2], hd[3], hd[4], hd[5], paste0("h", i, "_", j), lw_u[i]),
            col = st$col[i])
    })), recursive = FALSE))
  
  ggplot2::ggplot() +
    ggplot2::geom_polygon(data = lines,
                          mapping = ggplot2::aes(x = .data$x, y = .data$y, group = .data$id,
                                                 fill = .data$col),
                          colour = NA) +
    ggplot2::geom_polygon(data = heads,
                          mapping = ggplot2::aes(x = .data$x, y = .data$y, group = .data$id,
                                                 fill = .data$col),
                          colour = NA) +
    ggplot2::geom_rect(data = nl,
                       mapping = ggplot2::aes(xmin = .data$x - .data$w / 2, xmax = .data$x + .data$w / 2,
                                              ymin = .data$y - h / 2, ymax = .data$y + h / 2),
                       fill = "white", colour = "black") +
    ggplot2::geom_text(data = nl, mapping = ggplot2::aes(x = .data$x, y = .data$y, label = .data$label),
                       size = 4 * font_scale) +
    ggplot2::geom_text(data = ll, mapping = ggplot2::aes(x = .data$x, y = .data$y, label = .data$text),
                       size = 3.5 * font_scale) +
    ggplot2::scale_fill_identity() +
    ggplot2::coord_equal(clip = "off") +
    ggplot2::theme_void()
}


# browser side of the editor: an SVG canvas that draws paths with the same
# geometry as psem_static_plot() (see psem_sides, psem_geometry, psem_layout)
psem_editor_js <- r"---(
(function() {
  var NS = 'http://www.w3.org/2000/svg';
  var S = null, svg = null, root = null, vb = null, drag = null, selected = -1;

  function el(tag, a, parent) {
    var e = document.createElementNS(NS, tag);
    for (var k in a) e.setAttribute(k, a[k]);
    if (parent) parent.appendChild(e);
    return e;
  }
  function N(name) { return S.idx[name]; }
  function boxW(n) { return Math.max(1, 0.13 * n.label.length + 0.5) * S.fs; }
  function boxH() { return 0.6 * S.fs; }
  function lwU(p) { return 0.04 * p.lw; }
  function headLen(p) { return (0.25 + 0.12 * p.lw) * S.hs; }

  // ---- sides: same rules as psem_sides()
  function busy(i, side) {
    var p = S.paths[i], ends = [p.from, p.to], cnt = 0;
    S.paths.forEach(function(q) {
      if (q.cor) return;
      var fi = ends.indexOf(q.from) >= 0, ti = ends.indexOf(q.to) >= 0;
      if (!fi && !ti) return;
      var a = N(fi ? q.from : q.to), b = N(fi ? q.to : q.from);
      var dx = b.x - a.x, dy = b.y - a.y;
      if ((side === 'right' && dx > 0) || (side === 'left' && dx < 0) ||
          (side === 'top' && dy > 0) || (side === 'bottom' && dy < 0)) cnt++;
    });
    return cnt;
  }
  function outward(i) {
    var p = S.paths[i], a = N(p.from), b = N(p.to);
    var xs = S.nodes.map(function(n) { return n.x; }), ys = S.nodes.map(function(n) { return n.y; });
    var cx = (Math.min.apply(null, xs) + Math.max.apply(null, xs)) / 2;
    var cy = (Math.min.apply(null, ys) + Math.max.apply(null, ys)) / 2;
    var vert = Math.abs(b.y - a.y) > Math.abs(b.x - a.x);
    var mx = (a.x + b.x) / 2, my = (a.y + b.y) / 2;
    var cand = vert ? ['right', 'left'] : ['bottom', 'top'];
    var tie = vert ? (mx >= cx ? 'right' : 'left') : (my <= cy ? 'bottom' : 'top');
    var n1 = busy(i, cand[0]), n2 = busy(i, cand[1]);
    return n1 < n2 ? cand[0] : (n2 < n1 ? cand[1] : tie);
  }
  function side(i, which) {
    var s = S.paths[i][which];
    return (s === 'auto' && S.paths[i].cor) ? outward(i) : s;
  }

  // ---- geometry: same as psem_port() / psem_geometry()
  function port(n, s) {
    var w = boxW(n), h = boxH();
    if (s === 'right')  return [n.x + w / 2, n.y, 1, 0];
    if (s === 'left')   return [n.x - w / 2, n.y, -1, 0];
    if (s === 'top')    return [n.x, n.y + h / 2, 0, 1];
    return [n.x, n.y - h / 2, 0, -1];
  }
  function endPt(n, sgn, s, dx, dy) {
    if (s !== 'auto') return port(n, s);
    var t = Math.min(boxW(n) / 2 / Math.abs(dx), boxH() / 2 / Math.abs(dy));
    return [n.x + sgn * dx * t, n.y + sgn * dy * t, sgn * dx, sgn * dy];
  }
  function geom(i) {
    var p = S.paths[i], a = N(p.from), b = N(p.to);
    var dx = b.x - a.x, dy = b.y - a.y;
    var A = endPt(a, 1, side(i, 'from_side'), dx, dy);
    var B = endPt(b, -1, side(i, 'to_side'), dx, dy);
    var hl = headLen(p);
    if (!p.cor) {
      var ux = B[0] - A[0], uy = B[1] - A[1], L = Math.hypot(ux, uy); ux /= L; uy /= L;
      var hh = Math.min(hl, 0.45 * L);
      return { pts: [[A[0], A[1]], [B[0] - ux * hh, B[1] - uy * hh]],
               heads: [[B[0], B[1], ux, uy, hh]], A: A, B: B };
    }
    var la = Math.hypot(A[2], A[3]), lb = Math.hypot(B[2], B[3]);
    var nA = [A[2] / la, A[3] / la], nB = [B[2] / lb, B[3] / lb];
    var D = Math.hypot(B[0] - A[0], B[1] - A[1]), k = 0.3 * D + 0.4 * boxH() / 0.6;
    var P1 = [A[0] + nA[0] * k, A[1] + nA[1] * k], P2 = [B[0] + nB[0] * k, B[1] + nB[1] * k];
    var h2 = Math.min(hl, 0.3 * D), pts = [[A[0] + nA[0] * h2, A[1] + nA[1] * h2]], mid = null;
    for (var j = 0; j < 80; j++) {
      var t = j / 79, u = 1 - t;
      var x = u * u * u * A[0] + 3 * u * u * t * P1[0] + 3 * u * t * t * P2[0] + t * t * t * B[0];
      var y = u * u * u * A[1] + 3 * u * u * t * P1[1] + 3 * u * t * t * P2[1] + t * t * t * B[1];
      if (j === 40) mid = [x, y];
      if (Math.hypot(x - A[0], y - A[1]) > h2 && Math.hypot(x - B[0], y - B[1]) > h2) pts.push([x, y]);
    }
    pts.push([B[0] + nB[0] * h2, B[1] + nB[1] * h2]);
    var nm = [nA[0] + nB[0], nA[1] + nB[1]], ln = Math.hypot(nm[0], nm[1]);
    nm = ln > 1e-9 ? [nm[0] / ln, nm[1] / ln] : nA;
    return { pts: pts, heads: [[A[0], A[1], -nA[0], -nA[1], h2], [B[0], B[1], -nB[0], -nB[1], h2]],
             A: A, B: B, mid: mid, n: nm };
  }
  function headPts(h, lineW) {
    var bx = h[0] - h[2] * h[4], by = h[1] - h[3] * h[4], hw = Math.max(0.45 * h[4], 0.8 * lineW);
    return [[h[0], h[1]], [bx - h[3] * hw, by + h[2] * hw], [bx + h[3] * hw, by - h[2] * hw]]
      .map(function(q) { return q[0] + ',' + (-q[1]); }).join(' ');
  }

  // ---- coefficient labels: anchored to their path (psem_anchor_xy / _td)
  function anchorXY(p) {
    var a = N(p.from), b = N(p.to), vx = b.x - a.x, vy = b.y - a.y, L = Math.hypot(vx, vy);
    var off = p.d + p.c * L;
    return [a.x + p.t * vx - off * vy / L, a.y + p.t * vy + off * vx / L];
  }
  function anchorTD(p, x, y) {
    var a = N(p.from), b = N(p.to), vx = b.x - a.x, vy = b.y - a.y, L = Math.hypot(vx, vy);
    var wx = x - a.x, wy = y - a.y;
    p.t = (wx * vx + wy * vy) / (L * L);
    p.d = (-wx * vy + wy * vx) / L - p.c * L;
  }
  function defaultAnchor(i) {
    var p = S.paths[i], a = N(p.from), b = N(p.to), vx = b.x - a.x, vy = b.y - a.y, off = 0.25 * S.fs;
    p.c = 0;
    if (!p.cor) { var up = vx > 0 || (vx === 0 && vy < 0); p.t = 0.5; p.d = up ? off : -off; return; }
    var g = geom(i);
    anchorTD(p, g.mid[0] + g.n[0] * off, g.mid[1] + g.n[1] * off);
  }

  // ---- drawing
  function render() {
    S.paths.forEach(function(p, i) { if (!p.moved) defaultAnchor(i); });
    while (root.firstChild) root.removeChild(root.firstChild);
    var gP = el('g', {}, root), gB = el('g', {}, root), gL = el('g', {}, root), gH = el('g', {}, root);
    var font = 'font-family:Helvetica,Arial,sans-serif;user-select:none';

    S.paths.forEach(function(p, i) {
      var g = geom(i), w = lwU(p);
      var d = 'M' + g.pts.map(function(q) { return q[0] + ',' + (-q[1]); }).join(' L');
      var a = { d: d, fill: 'none', stroke: p.col, 'stroke-width': w, 'stroke-linecap': 'butt' };
      if (p.dashed) a['stroke-dasharray'] = Math.max(0.22, 4 * w) + ' ' + Math.max(0.14, 2.5 * w);
      el('path', a, gP);
      g.heads.forEach(function(h) { el('polygon', { points: headPts(h, w), fill: p.col }, gP); });
      var hit = el('path', { d: d, fill: 'none', stroke: 'transparent',
                             'stroke-width': Math.max(w, 0.25 * S.fs), style: 'cursor:pointer' }, gP);
      hit.addEventListener('mousedown', function(e) { e.stopPropagation(); selected = i; render(); });
      if (selected === i) {
        [['from_side', g.A], ['to_side', g.B]].forEach(function(z) {
          var c = el('circle', { cx: z[1][0], cy: -z[1][1], r: 0.1 * S.fs, fill: 'white',
                                 stroke: '#222', 'stroke-width': 0.03 * S.fs, style: 'cursor:move' }, gH);
          c.addEventListener('mousedown', function(e) {
            e.stopPropagation(); drag = { type: 'end', i: i, which: z[0] }; render();
          });
        });
      }
    });

    S.nodes.forEach(function(n) {
      var w = boxW(n), h = boxH();
      var g = el('g', { style: 'cursor:move' }, gB);
      el('rect', { x: n.x - w / 2, y: -n.y - h / 2, width: w, height: h,
                   fill: 'white', stroke: 'black', 'stroke-width': 0.02 * S.fs }, g);
      var t = el('text', { x: n.x, y: -n.y, 'text-anchor': 'middle', 'dominant-baseline': 'central',
                           'font-size': 0.19 * S.fs, style: font }, g);
      t.textContent = n.label;
      g.addEventListener('mousedown', function(e) {
        e.stopPropagation(); selected = -1;
        drag = { type: 'node', n: n, start: pt(e), x0: n.x, y0: n.y };
      });
      g.addEventListener('dblclick', function() { Shiny.setInputValue('dbl', n.name, { priority: 'event' }); });
    });

    S.paths.forEach(function(p, i) {
      var xy = anchorXY(p);
      var t = el('text', { x: xy[0], y: -xy[1], 'text-anchor': 'middle', 'dominant-baseline': 'central',
                           'font-size': 0.17 * S.fs, style: font + ';cursor:move' }, gL);
      t.textContent = p.text;
      t.addEventListener('mousedown', function(e) {
        e.stopPropagation(); drag = { type: 'label', i: i, start: pt(e), xy0: xy };
      });
      t.addEventListener('dblclick', function() {
        Shiny.setInputValue('dbl', 'lab_' + (i + 1), { priority: 'event' });
      });
    });

    // while dragging an arrow end: the sides it can snap to
    if (drag && drag.type === 'end') {
      var p = S.paths[drag.i], n = N(drag.which === 'from_side' ? p.from : p.to);
      candidates(n).forEach(function(c) {
        el('circle', { cx: c.x, cy: -c.y, r: 0.07 * S.fs, fill: c.s === 'auto' ? '#bbb' : '#E69F00',
                       stroke: 'none', 'pointer-events': 'none' }, gH);
      });
    }
  }

  function candidates(n) {
    return ['top', 'bottom', 'left', 'right'].map(function(s) {
      var q = port(n, s); return { s: s, x: q[0], y: q[1] };
    }).concat([{ s: 'auto', x: n.x, y: n.y }]);
  }

  // ---- interaction
  function pt(e) {
    var P = svg.createSVGPoint(); P.x = e.clientX; P.y = e.clientY;
    var q = P.matrixTransform(svg.getScreenCTM().inverse());
    return [q.x, -q.y];
  }
  function setVB() { svg.setAttribute('viewBox', [vb.x, vb.y, vb.w, vb.h].join(' ')); }
  function fit() {
    var x0 = Infinity, x1 = -Infinity, y0 = Infinity, y1 = -Infinity;
    S.nodes.forEach(function(n) {
      var w = boxW(n) / 2 + 0.5, h = boxH() / 2 + 0.8;
      x0 = Math.min(x0, n.x - w); x1 = Math.max(x1, n.x + w);
      y0 = Math.min(y0, -n.y - h); y1 = Math.max(y1, -n.y + h);
    });
    vb = { x: x0, y: y0, w: x1 - x0, h: y1 - y0 }; setVB();
  }
  function zoom(f) {
    var cx = vb.x + vb.w / 2, cy = vb.y + vb.h / 2;
    vb.w *= f; vb.h *= f; vb.x = cx - vb.w / 2; vb.y = cy - vb.h / 2; setVB();
  }
  function sendState() {
    Shiny.setInputValue('psem_state', {
      x: S.nodes.map(function(n) { return n.x; }), y: S.nodes.map(function(n) { return n.y; }),
      t: S.paths.map(function(p) { return p.t; }), d: S.paths.map(function(p) { return p.d; }),
      moved: S.paths.map(function(p) { return p.moved; }),
      from_side: S.paths.map(function(p) { return p.from_side; }),
      to_side: S.paths.map(function(p) { return p.to_side; })
    }, { priority: 'event' });
  }

  function onMove(e) {
    if (!drag) return;
    if (drag.type === 'pan') {
      var k = vb.w / svg.clientWidth, kk = vb.h / svg.clientHeight, s = Math.max(k, kk);
      vb.x = drag.vb0.x - (e.clientX - drag.cx) * s; vb.y = drag.vb0.y - (e.clientY - drag.cy) * s;
      setVB(); return;
    }
    var m = pt(e);
    if (drag.type === 'node') {
      drag.n.x = drag.x0 + m[0] - drag.start[0]; drag.n.y = drag.y0 + m[1] - drag.start[1];
    } else if (drag.type === 'label') {
      var p = S.paths[drag.i]; p.moved = true;
      anchorTD(p, drag.xy0[0] + m[0] - drag.start[0], drag.xy0[1] + m[1] - drag.start[1]);
    } else if (drag.type === 'end') {
      var q = S.paths[drag.i], n = N(drag.which === 'from_side' ? q.from : q.to), best = null, bd = Infinity;
      candidates(n).forEach(function(c) {
        var dd = Math.hypot(c.x - m[0], c.y - m[1]); if (dd < bd) { bd = dd; best = c.s; }
      });
      q[drag.which] = best;
    }
    render();
  }
  function onUp() {
    if (drag && drag.type !== 'pan') { drag = null; render(); sendState(); }
    drag = null;
  }

  function init(m) {
    S = m; S.idx = {};
    S.nodes.forEach(function(n) { S.idx[n.name] = n; });
    svg = document.getElementById('psem_svg');
    if (!root) {
      root = el('g', {}, svg);
      svg.addEventListener('mousedown', function(e) {
        selected = -1; drag = { type: 'pan', cx: e.clientX, cy: e.clientY, vb0: { x: vb.x, y: vb.y } }; render();
      });
      window.addEventListener('mousemove', onMove);
      window.addEventListener('mouseup', onUp);
      document.getElementById('psem_zin').onclick = function() { zoom(0.8); };
      document.getElementById('psem_zout').onclick = function() { zoom(1.25); };
      document.getElementById('psem_fit').onclick = fit;
    }
    fit(); render(); sendState();
  }

  Shiny.addCustomMessageHandler('psem_init', init);
  Shiny.addCustomMessageHandler('psem_style', function(m) {
    S.paths.forEach(function(p, i) { p.col = m.col[i]; p.lw = m.lw[i]; p.dashed = m.dashed[i]; });
    S.hs = m.hs; S.fs = m.fs; render(); sendState();
  });
  Shiny.addCustomMessageHandler('psem_text', function(m) {
    if (m.id.indexOf('lab_') === 0) S.paths[+m.id.slice(4) - 1].text = m.text;
    else S.idx[m.id].label = m.text;
    render();
  });
})();
)---"


# Shiny editor; returns the layout when "Done" is pressed
psem_editor <- function(x, layout = NULL, show = "std",
                        ns_dashed = TRUE, alpha = 0.05, digits = 3,
                        scale_width = TRUE, color_sign = TRUE,
                        max_width = 5,
                        colors = c(pos = "#0072B2", neg = "#D55E00", ns = "#999999"),
                        head_scale = 1, font_scale = 1.3, min_width = 0.4) {
  
  pd  <- psem_plot_data(x, show, ns_dashed, alpha, digits)
  st  <- psem_edge_style(pd, scale_width, color_sign, max_width, colors, min_width)
  lay <- psem_layout(pd, layout, font_scale)
  nl  <- lay$nodes
  ll  <- lay$labels
  sd  <- lay$sides_raw
  
  # Okabe-Ito colours plus neutrals; keep any user-supplied colour selectable
  pal <- c("Blue" = "#0072B2", "Vermillion" = "#D55E00", "Orange" = "#E69F00",
           "Sky blue" = "#56B4E9", "Bluish green" = "#009E73", "Yellow" = "#F0E442",
           "Reddish purple" = "#CC79A7", "Black" = "#000000", "Grey" = "#999999",
           "Light grey" = "#CCCCCC")
  extra <- setdiff(unname(colors), pal)
  pal <- c(pal, stats::setNames(extra, extra))
  
  init_msg <- list(
    fs = font_scale, hs = head_scale,
    nodes = lapply(seq_len(nrow(nl)), function(i)
      list(name = nl$name[i], label = nl$label[i], x = nl$x[i], y = nl$y[i])),
    paths = lapply(seq_len(nrow(pd)), function(i)
      list(from = pd$from[i], to = pd$to[i], cor = pd$cor_err[i], dashed = pd$dashed[i],
           col = st$col[i], lw = st$lw[i], text = ll$text[i],
           t = ll$t[i], d = ll$d[i], c = ll$c[i], moved = ll$moved[i],
           from_side = sd$from_side[i], to_side = sd$to_side[i]))
  )
  
  btn <- "margin-right:4px"
  ui <- shiny::fluidPage(
    shiny::tags$script(shiny::HTML(psem_editor_js)),
    shiny::sidebarLayout(
      shiny::sidebarPanel(
        width = 3,
        shiny::numericInput("alpha", "Significance level (alpha)", alpha,
                            min = 0, max = 1, step = 0.01),
        shiny::checkboxInput("scale_width", "Scale width by standardized coefficient", scale_width),
        shiny::sliderInput("min_width", "Minimum line width", min = 0.1, max = 3,
                           value = min_width, step = 0.1),
        shiny::sliderInput("max_width", "Maximum line width", min = 1, max = 10,
                           value = max_width, step = 0.5),
        shiny::sliderInput("font_scale", "Text size", min = 0.5, max = 3,
                           value = font_scale, step = 0.1),
        shiny::sliderInput("head_scale", "Arrowhead size", min = 0.5, max = 3,
                           value = head_scale, step = 0.25),
        shiny::checkboxInput("color_sign", "Colour by effect direction", color_sign),
        shiny::selectInput("col_pos", "Positive", pal, selected = colors[["pos"]]),
        shiny::selectInput("col_neg", "Negative", pal, selected = colors[["neg"]]),
        shiny::selectInput("col_ns", "Non-significant", pal, selected = colors[["ns"]]),
        shiny::hr(),
        shiny::helpText("Drag boxes and coefficients. Click an arrow, then drag one of its",
                        "end handles to a box side to reattach it (grey dot = automatic).",
                        "Double-click any text to edit it. Drag the background to pan."),
        shiny::hr(),
        shiny::actionButton("preview", "Preview figure"),
        shiny::hr(),
        shiny::selectInput("save_fmt", "Save as", c("PDF" = "pdf", "PNG" = "png")),
        shiny::fluidRow(
          shiny::column(6, shiny::numericInput("save_w", "Width (in)", 7, min = 1, step = 0.5)),
          shiny::column(6, shiny::numericInput("save_h", "Height (in)", 5, min = 1, step = 0.5))),
        shiny::downloadButton("save", "Save figure"),
        shiny::hr(),
        shiny::actionButton("done", "Done", class = "btn-primary")
      ),
      shiny::mainPanel(
        width = 9,
        shiny::div(style = "margin-bottom:4px",
                   shiny::tags$button(id = "psem_zin",  type = "button", class = "btn btn-default btn-sm", style = btn, "+"),
                   shiny::tags$button(id = "psem_zout", type = "button", class = "btn btn-default btn-sm", style = btn, shiny::HTML("&minus;")),
                   shiny::tags$button(id = "psem_fit",  type = "button", class = "btn btn-default btn-sm", "Fit")),
        shiny::tags$svg(id = "psem_svg", xmlns = "http://www.w3.org/2000/svg",
                        style = "width:100%;height:82vh;border:1px solid #ddd;background:white")
      )
    )
  )
  
  server <- function(input, output, session) {
    
    lab_id <- paste0("lab_", seq_len(nrow(ll)))
    rv <- shiny::reactiveValues(
      lab   = stats::setNames(c(nl$label, ll$text), c(nl$name, lab_id)),
      state = list(x = nl$x, y = nl$y, t = ll$t, d = ll$d, moved = ll$moved,
                   from_side = sd$from_side, to_side = sd$to_side))
    
    session$sendCustomMessage("psem_init", init_msg)
    
    shiny::observeEvent(input$psem_state, {
      s <- input$psem_state
      rv$state <- lapply(s, unlist)
    })
    
    # restyle live when the sidebar settings change
    cur_cols <- shiny::reactive(c(pos = input$col_pos, neg = input$col_neg, ns = input$col_ns))
    cur_alpha <- shiny::reactive({
      a <- input$alpha
      if (is.null(a) || is.na(a) || a < 0 || a > 1) alpha else a
    })
    shiny::observeEvent(list(cur_alpha(), input$scale_width, input$color_sign,
                             input$min_width, input$max_width,
                             input$head_scale, input$font_scale, cur_cols()), {
                               pd2 <- psem_plot_data(x, show, ns_dashed, cur_alpha(), digits)
                               s <- psem_edge_style(pd2, input$scale_width, input$color_sign, input$max_width,
                                                    cur_cols(), input$min_width)
                               session$sendCustomMessage("psem_style", list(col = I(s$col), lw = I(s$lw),
                                                                            dashed = I(pd2$dashed),
                                                                            hs = input$head_scale, fs = input$font_scale))
                             }, ignoreInit = TRUE)
    
    # double-click: popup to edit the text of a variable or coefficient
    shiny::observeEvent(input$dbl, {
      rv$editing <- input$dbl
      shiny::showModal(shiny::modalDialog(
        shiny::textInput("edit_txt", "Label", value = rv$lab[[input$dbl]]),
        footer = shiny::tagList(shiny::modalButton("Cancel"),
                                shiny::actionButton("edit_ok", "OK", class = "btn-primary")),
        easyClose = TRUE, size = "s"))
    })
    shiny::observeEvent(input$edit_ok, {
      rv$lab[[rv$editing]] <- input$edit_txt
      session$sendCustomMessage("psem_text", list(id = rv$editing, text = input$edit_txt))
      shiny::removeModal()
    })
    
    # current layout from the editor state
    current_layout <- function() {
      s <- rv$state
      list(
        nodes   = data.frame(name = nl$name, x = s$x, y = s$y,
                             label = unname(rv$lab[nl$name])),
        labels  = data.frame(from = ll$from, to = ll$to,
                             t = ifelse(s$moved, s$t, NA), d = ifelse(s$moved, s$d, NA),
                             text = unname(rv$lab[lab_id])),
        paths   = data.frame(from = pd$from, to = pd$to,
                             from_side = s$from_side, to_side = s$to_side),
        options = list(alpha       = cur_alpha(),
                       scale_width = input$scale_width,
                       color_sign  = input$color_sign,
                       min_width   = input$min_width,
                       max_width   = input$max_width,
                       head_scale  = input$head_scale,
                       font_scale  = input$font_scale,
                       colors      = cur_cols())
      )
    }
    
    current_figure <- function() {
      l <- current_layout(); o <- l$options
      psem_static_plot(x, l, show, ns_dashed, o$alpha, digits, o$scale_width,
                       o$color_sign, o$max_width, o$colors, o$head_scale, o$font_scale,
                       o$min_width)
    }
    
    shiny::observeEvent(input$preview, {
      output$preview_plot <- shiny::renderPlot(current_figure(), res = 96)
      shiny::showModal(shiny::modalDialog(
        shiny::plotOutput("preview_plot", height = "70vh"),
        easyClose = TRUE, size = "l", footer = shiny::modalButton("Close")))
    })
    
    output$save <- shiny::downloadHandler(
      filename = function() paste0("psem_path_diagram.", input$save_fmt),
      content  = function(file)
        ggplot2::ggsave(file, current_figure(), width = input$save_w,
                        height = input$save_h, dpi = 300)
    )
    
    shiny::observeEvent(input$done, shiny::stopApp(current_layout()))
  }
  
  shiny::runApp(shiny::shinyApp(ui, server))
}