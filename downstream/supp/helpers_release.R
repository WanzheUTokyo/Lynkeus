# Helpers of the supplementary scripts: placement of names beside points, text sizes in millimetres, keys drawn with grid, a symmetric logarithmic axis.
# Sourced after common/lynkeus_common.R; place_labels() of this file replaces the map placer of the common file in the scripts that source it.
place_labels <- function(px, py, w, h, ox, oy, orad, xlim, ylim, pad = .45, dists = c(0, 1.2, 2.6, 4.4, 6.5), cross_w = 0, up_w = 0, amb_w = 0) {
  amb <- rep(FALSE, length(px))
  n <- length(px); cx <- rep(NA_real_, n); cy <- rep(NA_real_, n); used <- rep(NA_real_, n)
  crowd <- vapply(seq_len(n), function(i) sum((ox - px[i])^2 + (oy - py[i])^2 < 6^2), 0)
  placed <- list()
  ovl <- function(ax0, ax1, ay0, ay1, bx0, bx1, by0, by1) pmax(0, pmin(ax1, bx1) - pmax(ax0, bx0)) * pmax(0, pmin(ay1, by1) - pmax(ay0, by0))
  for (i in order(-crowd, -w)) {
    best <- c(Inf, NA, NA, NA); best_amb <- FALSE
    r0 <- orad[which.min((ox - px[i])^2 + (oy - py[i])^2)]
    for (d in dists) for (a in seq(0, 315, by = 45) * pi / 180) {
      gx <- cos(a); gy <- sin(a)
      x <- px[i] + gx * (r0 + pad + d + w[i] / 2 * (abs(gx) > .3)) ; y <- py[i] + gy * (r0 + pad + d + h[i] / 2 * (abs(gy) > .3))
      x0 <- x - w[i] / 2 - pad / 2; x1 <- x + w[i] / 2 + pad / 2; y0 <- y - h[i] / 2 - pad / 2; y1 <- y + h[i] / 2 + pad / 2
      c_pts <- sum(ovl(x0, x1, y0, y1, ox - orad, ox + orad, oy - orad, oy + orad))
      c_lab <- if (length(placed)) sum(vapply(placed, function(b) ovl(x0, x1, y0, y1, b[1], b[2], b[3], b[4]), 0)) else 0
      c_out <- (x0 < xlim[1]) + (x1 > xlim[2]) + (y0 < ylim[1]) + (y1 > ylim[2])
      c_cross <- 0
      if (cross_w > 0 && d > 0) { vx <- x - px[i]; vy <- y - py[i]; L2 <- vx^2 + vy^2
        tt <- pmin(1, pmax(0, ((ox - px[i]) * vx + (oy - py[i]) * vy) / L2))
        dd2 <- (ox - (px[i] + tt * vx))^2 + (oy - (py[i] + tt * vy))^2
        c_cross <- sum(dd2 < (orad + .35)^2 & tt > .08) }
      d_own <- sqrt((x - px[i])^2 + (y - py[i])^2); d_oth <- sqrt((ox - x)^2 + (oy - y)^2)
      is_amb <- any(d_oth < d_own - 1e-6 & ((ox - px[i])^2 + (oy - py[i])^2) > 1e-6)
      cost <- 1000 * (c_pts + c_lab) + 1e5 * c_out + d + .05 * (gy < 0) + cross_w * c_cross + up_w * (1 - gy) / 2 + amb_w * is_amb
      if (cost < best[1]) best_amb <- is_amb
      if (cost < best[1]) best <- c(cost, x, y, d)
    }
    cx[i] <- best[2]; cy[i] <- best[3]; used[i] <- best[4]
    amb[i] <- best_amb
    placed[[length(placed) + 1]] <- c(cx[i] - w[i] / 2 - pad / 2, cx[i] + w[i] / 2 + pad / 2, cy[i] - h[i] / 2 - pad / 2, cy[i] + h[i] / 2 + pad / 2)
    if (best[1] >= 1000) message(sprintf("place_labels: label %d keeps an overlap (cost %.1f)", i, best[1]))
  }
  data.frame(cx = cx, cy = cy, dist = used, ambiguous = amb, cost_ok = TRUE)
}
txt_w_mm <- function(s, pt, italic = FALSE, bold = FALSE) systemfonts::string_width(s, family = "Arial", italic = italic, bold = bold, size = pt, res = 72) / 72 * 25.4
txt_h_mm <- function(pt) pt * .74 / 72 * 25.4
panel_mm <- function(p, w_mm, h_mm) {
  tf <- tempfile(fileext = ".svg")
  svglite::svglite(tf, width = w_mm / 25.4, height = h_mm / 25.4, pointsize = 6, system_fonts = list(sans = "Arial", serif = "Arial", mono = "Arial"))
  on.exit({ invisible(grDevices::dev.off()); unlink(tf) })
  g <- ggplot2::ggplotGrob(p)
  ws <- .eye_units_mm(g$widths, w_mm, TRUE); hs <- .eye_units_mm(g$heights, h_mm, FALSE)
  L <- g$layout[grepl("^panel", g$layout$name), ]
  c(w = sum(ws[L$l[1]:L$r[1]]), h = sum(hs[L$t[1]:L$b[1]]))
}
# obstacles along a straight line from (x0, y0) to (x1, y1) mm, one every `step` mm
line_obs <- function(x0, y0, x1, y1, step = .45, r = .28) { n <- max(2, ceiling(sqrt((x1 - x0)^2 + (y1 - y0)^2) / step))
  t <- seq(0, 1, length.out = n); data.frame(x = x0 + t * (x1 - x0), y = y0 + t * (y1 - y0), r = r) }
# hand-drawn key (grid, absolute mm on the full panel): entries = list(list(type, label, ...)); returns the box c(x0, y0, x1, y1)
key_text <- function(label, x, y, size = 5.2, face = "plain", col = "#222222", just = "left")
  grid.text(label, x = unit(x, "mm"), y = unit(y, "mm"), just = c(just, "centre"), gp = gpar(fontsize = size, fontfamily = "Arial", fontface = face, col = col))
key_pt <- function(x, y, fill, col, size_mm = 1.6, lwd = .55, pch = 21)
  grid.points(unit(x, "mm"), unit(y, "mm"), pch = pch, size = unit(size_mm, "mm"), gp = gpar(fill = fill, col = col, lwd = lwd))

sym_t <- function(x) ifelse(abs(x) <= 10, .6 * x / 10, sign(x) * (.6 + log10(abs(x) / 10)))
sym_i <- function(y) ifelse(abs(y) <= .6, 10 * y / .6, sign(y) * 10 * 10^(abs(y) - .6))
symlog <- scales::new_transform("symlog10", transform = sym_t, inverse = sym_i, domain = c(-Inf, Inf))
