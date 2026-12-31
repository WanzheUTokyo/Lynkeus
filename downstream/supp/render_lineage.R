#!/usr/bin/env Rscript
# Supplementary Figs. 5 to 12: subgroups, state readouts and perturbation responses of one lineage per page (rods, cones, amacrine cells, retinal ganglion
# cells, Mueller glia, horizontal cells, fibroblasts of the anterior segment, ciliary epithelium).
# The page is named by LYNKEUS_FIGURE (SuppFig_05 ... SuppFig_12); every panel is a slot of supp/pages/SuppFig_NN.json:
# umap, alluvial, markers, ridges, heldout or programmes, regulons, volcano or unitrepro, replication, dose, age, region or typecontrast, network.
options(warn = 1)
HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(HERE, "..", "common", "lynkeus_common.R"))
suppressPackageStartupMessages({ library(ggalluvial); library(igraph) })
ST <- Sys.getenv("LYNKEUS_FIGURE")
LINS <- c(SuppFig_05 = "Rod", SuppFig_06 = "Cone", SuppFig_07 = "AC", SuppFig_08 = "RGC", SuppFig_09 = "MG", SuppFig_10 = "HC", SuppFig_11 = "OutflowFib", SuppFig_12 = "CiliaryEpi")
stopifnot(ST %in% names(LINS)); LIN <- LINS[[ST]]
RELIN <- "analyses/figure_inputs/lineage_figures_S5_to_S12"
D <- rel_path(file.path(RELIN, "data", LIN)); SCN <- rel_path(file.path(RELIN, "scenic"))
NETWORKS <- src_path("inputs", "lineage_networks")
SRC <- src_path(ST); OUT <- NULL; SCRIPT <- "supp/render_lineage.R"; MD <- file.path(src_path("maps_lineage"), LIN)
SPEC <- page_spec(ST)
PAN <- rbindlist(lapply(SPEC$rows, function(r) rbindlist(lapply(r, function(p) data.table(letter = p$letter, slot = p$slot, W = p$w, H = p$h)))))
stopifnot(!anyNA(PAN$slot), !anyDuplicated(PAN$slot))
only <- PAN$slot[vapply(PAN$letter, want, TRUE)]
LET <- stats::setNames(PAN$letter, PAN$slot); PWd <- stats::setNames(PAN$W, PAN$slot); PHt <- stats::setNames(PAN$H, PAN$slot)
stem <- function(slot) paste0(ST, LET[[slot]])
PROV <- list(); LOG <- list()
panel <- function(id, expr) tryCatch(expr, error = function(e) { cat(sprintf("PANEL %s FAILED: %s\n", id, conditionMessage(e))); LOG[[paste0("failed_", id)]] <<- conditionMessage(e) })
prov <- function(fn) list(script = SCRIPT, lineage = LIN, panel = fn)
wt <- function(d, n) { dir.create(SRC, showWarnings = FALSE, recursive = TRUE); tmp <- file.path(SRC, paste0(".", n, ".tmp")); fwrite(d, tmp, sep = "\t", na = "NA"); stopifnot(file.rename(tmp, file.path(SRC, n))) }
tname <- function(slot, what) sprintf("%s_%s.tsv", stem(slot), what)
lwp <- function(pt) pt / (0.75 * .pt)
fmt <- function(v) format(v, big.mark = ",", trim = TRUE)
lgl <- function(x) as.logical(as.character(x))
cap1 <- function(s) paste0(toupper(substr(s, 1, 1)), substring(s, 2))
txt <- function(x, y, label, pt = 5, colour = "#222222", hjust = 0.5, vjust = 0.5, angle = 0, face = "plain", lineheight = 1.0) annotate("text", x = x, y = y, label = label, family = "Arial", size = pt / .pt, colour = colour, hjust = hjust, vjust = vjust, angle = angle, fontface = face, lineheight = lineheight)
seg <- function(x, y, xend, yend, pt = 0.3, colour = "#333333", lty = "solid") annotate("segment", x = x, y = y, xend = xend, yend = yend, linewidth = lwp(pt), colour = colour, linetype = lty)
ramp_of <- function(stops) { cr <- grDevices::colorRamp(stops); function(t) { q <- cr(pmin(pmax(t, 0), 1)); grDevices::rgb(q[, 1], q[, 2], q[, 3], maxColorValue = 255) } }
# axes on a millimetre canvas: line, ticks of 0.5 mm, numbers
axis_left <- function(x, y0, y1, pos, labels) list(seg(x, y0, x, y1, 0.3), geom_segment(data = data.table(xa = x - 0.5, xb = x, y = pos), aes(x = xa, xend = xb, y = y, yend = y), colour = "#333333", linewidth = lwp(0.25), inherit.aes = FALSE),
  geom_text(data = data.table(xa = x - 0.9, y = pos, t = labels), aes(x = xa, y = y, label = t), hjust = 1, vjust = 0.5, family = "Arial", size = A5, colour = "#292929", inherit.aes = FALSE))
axis_bottom <- function(y, x0, x1, pos, labels) list(seg(x0, y, x1, y, 0.3), geom_segment(data = data.table(x = pos, ya = y - 0.5, yb = y), aes(x = x, xend = x, y = ya, yend = yb), colour = "#333333", linewidth = lwp(0.25), inherit.aes = FALSE),
  geom_text(data = data.table(x = pos, ya = y - 0.9, t = labels), aes(x = x, y = ya, label = t), hjust = 0.5, vjust = 1, family = "Arial", size = A5, colour = "#292929", inherit.aes = FALSE))
nice_ticks <- function(lo, hi, m = 4) { t <- labeling::extended(lo, hi, m = m); t[t >= lo - 1e-9 & t <= hi + 1e-9] }
ticks3 <- function(lo, hi) { for (m in 3:7) { t <- nice_ticks(lo, hi, m); if (length(t) >= 3) return(t) }; t }      # round numbers inside the range, at least three
wrap2 <- function(s, pt, wmax) {                                            # at most two lines no wider than wmax mm (break at the space that balances the lines)
  if (text_w(s, pt) <= wmax || !grepl(" ", s, fixed = TRUE)) return(s)
  w <- strsplit(s, " ", fixed = TRUE)[[1]]; best <- NULL
  for (i in seq_len(length(w) - 1)) { a <- paste(w[seq_len(i)], collapse = " "); b <- paste(w[-seq_len(i)], collapse = " "); m <- max(text_w(a, pt), text_w(b, pt)); if (is.null(best) || m < best[[1]]) best <- list(m, paste0(a, "\n", b)) }
  best[[2]]
}

# ---------------------------------------------------------------- the lineage: subgroups, colours, names
meta <- fromJSON(file.path(D, "meta.json")); units <- fread(file.path(D, "units.tsv")); NU <- nrow(units)
stopifnot(NU == meta$n_units, !anyDuplicated(units$label), identical(units$order, seq_len(NU)))
VP <- fromJSON(file.path(D, "values_py.json"), simplifyVector = FALSE)
VRf <- file.path(D, "lineage_r_log_bcgikl.json"); VR <- if (file.exists(VRf)) fromJSON(VRf, simplifyVector = FALSE) else list()
ucls0 <- vapply(strsplit(units$unit_id, ":", fixed = TRUE), `[`, "", 3); TYPES <- unique(ucls0); stopifnot(all(TYPES %in% names(EYE_BROAD19_COL)))
stopifnot(NU <= 16); UC <- stats::setNames(unname(eye_set("subgroup16"))[seq_len(NU)], units$label)
NICE <- c(ML_Cone = "ML cone", S_Cone = "S cone", MG_OFF = "Midget OFF", MG_ON = "Midget ON", PG_OFF = "Parasol OFF", PG_ON = "Parasol ON", CB_Fibro = "CB fibroblast", BeamA = "Beam A", BeamB = "Beam B")
nice <- function(s) { for (k in names(NICE)) s <- gsub(k, NICE[[k]], s, fixed = TRUE); gsub("_", " ", s, fixed = TRUE) }
ULAB <- stats::setNames(nice(units$label), units$label); stopifnot(!anyDuplicated(ULAB))
ulab <- function(u) { o <- unname(ULAB[u]); ifelse(is.na(o), nice(u), o) }
th <- theme_eye() + theme(axis.line = element_line(linewidth = .3), axis.ticks = element_line(linewidth = .25),
                          axis.text = element_text(size = 5.0, colour = "#292929"), axis.title = element_text(size = 5.4),
                          legend.text = element_text(size = 5.0), legend.title = element_text(size = 5.1, face = "plain"), plot.margin = margin(3, .8, .6, .6, "mm"))
DIV <- eye_ramp("ramp_diverging"); EXPR <- eye_ramp("ramp_expression"); SCORE <- eye_ramp("ramp_score")
UPC <- DIV[5]; DNC <- DIV[1]; NS <- "#C8C8C8"; INK <- "#111111"; GREY <- "#4D4D4D"
AXS <- EYE_PROGRAMME_LABEL
ax_short <- function(a) { k <- programme_id(a); ifelse(k %in% names(AXS), AXS[k], a) }

place_pts <- function(px, py, w, h, ox, oy, orad, xlim, ylim, pad = .45, dists = c(0, 1.2, 2.6, 4.4, 6.5), cross_w = 0, up_w = 0, amb_w = 0, ang_step = 45) {
  amb <- rep(FALSE, length(px))
  n <- length(px); cx <- rep(NA_real_, n); cy <- rep(NA_real_, n); used <- rep(NA_real_, n)
  crowd <- vapply(seq_len(n), function(i) sum((ox - px[i])^2 + (oy - py[i])^2 < 6^2), 0)
  placed <- list()
  ovl <- function(ax0, ax1, ay0, ay1, bx0, bx1, by0, by1) pmax(0, pmin(ax1, bx1) - pmax(ax0, bx0)) * pmax(0, pmin(ay1, by1) - pmax(ay0, by0))
  for (i in order(-crowd, -w)) {
    best <- c(Inf, NA, NA, NA); best_amb <- FALSE
    r0 <- orad[which.min((ox - px[i])^2 + (oy - py[i])^2)]
    for (d in dists) for (a in seq(0, 360 - ang_step, by = ang_step) * pi / 180) {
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
    if (best[1] >= 1000) message(sprintf("place_pts: label %d keeps an overlap (cost %.1f)", i, best[1]))
  }
  data.frame(cx = cx, cy = cy, dist = used, ambiguous = amb, cost_ok = TRUE)
}
place_safe <- function(px, py, w, h, ox, oy, orad, xlim, ylim, pri, droppable, npts, ...) {
  keep <- seq_along(px); po <- seq_len(npts)
  repeat {
    pl <- suppressMessages(place_pts(px[keep], py[keep], w[keep], h[keep], ox, oy, orad, xlim, ylim, ...))
    x0 <- pl$cx - w[keep] / 2; x1 <- pl$cx + w[keep] / 2; y0 <- pl$cy - h[keep] / 2; y1 <- pl$cy + h[keep] / 2
    bad <- vapply(seq_along(keep), function(i) {
      a_p <- pmax(0, pmin(x1[i], ox[po] + orad[po]) - pmax(x0[i], ox[po] - orad[po])) * pmax(0, pmin(y1[i], oy[po] + orad[po]) - pmax(y0[i], oy[po] - orad[po]))
      a_l <- if (length(keep) > 1) pmax(0, pmin(x1[i], x1[-i]) - pmax(x0[i], x0[-i])) * pmax(0, pmin(y1[i], y1[-i]) - pmax(y0[i], y0[-i])) else 0
      any(a_p > .02) || any(a_l > .02) }, TRUE)
    if (!any(bad)) break
    cand <- keep[bad & droppable[keep]]
    if (!length(cand)) cand <- keep[droppable[keep]]
    if (!length(cand)) break
    keep <- setdiff(keep, cand[which.min(pri[cand])])
    if (!length(keep)) break
  }
  if (length(keep) < length(px)) message(sprintf("place_safe: %d of %d labels kept", length(keep), length(px)))
  list(keep = keep, pl = pl)
}
txt_w_mm <- function(s, pt, italic = FALSE, bold = FALSE) systemfonts::string_width(s, family = "Arial", italic = italic, weight = if (bold) "bold" else "normal", size = pt, res = 72) / 72 * 25.4
panel_mm <- function(p, w_mm, h_mm) {
  tf <- tempfile(fileext = ".svg")
  svglite::svglite(tf, width = w_mm / 25.4, height = h_mm / 25.4, pointsize = 6, system_fonts = list(sans = "Arial", serif = "Arial", mono = "Arial"))
  on.exit({ invisible(grDevices::dev.off()); unlink(tf) })
  g <- ggplot2::ggplotGrob(p)
  ws <- .eye_units_mm(g$widths, w_mm, TRUE); hs <- .eye_units_mm(g$heights, h_mm, FALSE)
  L <- g$layout[grepl("^panel", g$layout$name), ]
  c(w = sum(ws[L$l[1]:L$r[1]]), h = sum(hs[L$t[1]:L$b[1]]), x0 = sum(ws[seq_len(L$l[1] - 1)]), y1 = h_mm - sum(hs[seq_len(L$t[1] - 1)]))   # x0, y1: left and top edge of the plotting area, mm from the bottom left of the drawing
}
line_obs <- function(x0, y0, x1, y1, step = .45, r = .28) { n <- max(2, ceiling(sqrt((x1 - x0)^2 + (y1 - y0)^2) / step))
  t <- seq(0, 1, length.out = n); data.frame(x = x0 + t * (x1 - x0), y = y0 + t * (y1 - y0), r = r) }
key_text <- function(label, x, y, size = 5.2, face = "plain", col = "#222222", just = "left")
  grid.text(label, x = unit(x, "mm"), y = unit(y, "mm"), just = c(just, "centre"), gp = gpar(fontsize = size, fontfamily = "Arial", fontface = face, col = col))
key_pt <- function(x, y, fill, col, size_mm = 1.6, lwd = .55, pch = 21)
  grid.points(unit(x, "mm"), unit(y, "mm"), pch = pch, size = unit(size_mm, "mm"), gp = gpar(fill = fill, col = col, lwd = lwd))
sym_t <- function(x) ifelse(abs(x) <= 10, .6 * x / 10, sign(x) * (.6 + log10(abs(x) / 10)))
sym_i <- function(y) ifelse(abs(y) <= .6, 10 * y / .6, sign(y) * 10 * 10^(abs(y) - .6))
symlog <- scales::new_transform("symlog10", transform = sym_t, inverse = sym_i, domain = c(-Inf, Inf))

best_names <- function(labdt, own, W, H, ...) {
  n <- nrow(labdt); sz <- own[, .N, by = island][match(labdt$island, island)]$N
  ords <- c(list(NULL, order(sz), order(-sz)), lapply(1:4, function(s) { set.seed(100 + s); sample.int(n) })); best <- NULL
  for (o in ords) {
    lab <- tryCatch(place_labels(labdt, own, W, H, ..., on_fail = "skip", ord = o), error = function(e) NULL); if (is.null(lab)) next
    miss <- sum(is.na(lab$x)); len <- sum(lab[leader == TRUE, sqrt((lx - tx)^2 + (ly - ty)^2)]); sc <- miss * 1000 + len
    if (is.null(best) || sc < best$sc) best <- list(lab = lab, sc = sc, miss = miss, len = len)
  }
  if (is.null(best)) { lab <- labdt[, .(label, island)]; lab[, `:=`(x = NA_real_, y = NA_real_, lx = NA_real_, ly = NA_real_, tx = NA_real_, ty = NA_real_, leader = FALSE)]; return(lab) }
  cat(sprintf("names: %d of %d on white beside their cells (lines together %.1f mm), %d without such a place\n", n - best$miss, n, best$len, best$miss)); best$lab
}
# A subgroup of one cell class has no island of its own: its cells lie among those of the other subgroups.  Its name then stands on a white ground
# where the subgroup is densest and purest: of all places of the name on the subgroup's own dots, the one with the largest (own dots under the
# name)^2 / (all dots under the name); ties: nearest to the median of the subgroup.  It keeps off the names and lines placed before and off 'boxes'.
at_core <- function(lab, own, W, H, boxes = NULL, pt = 5, face = "plain", pad = 0.3, res = 0.1, step = 0.3) {
  nx <- ceiling(W / res); ny <- ceiling(H / res)
  sat <- function(d) { ix <- pmin(pmax(ceiling(d$x / res), 1), nx); iy <- pmin(pmax(ceiling(d$y / res), 1), ny)
    m <- matrix(tabulate(ix + (iy - 1L) * nx, nbins = nx * ny), nx, ny); S <- matrix(0, nx + 1, ny + 1); S[-1, -1] <- t(apply(apply(m, 2, cumsum), 1, cumsum)); S }
  bsum <- function(S, x0, y0, x1, y1) { a <- pmin(pmax(floor(x0 / res), 0), nx); b <- pmin(pmax(ceiling(x1 / res), 0), nx); c <- pmin(pmax(floor(y0 / res), 0), ny); d <- pmin(pmax(ceiling(y1 / res), 0), ny)
    S[cbind(b + 1, d + 1)] - S[cbind(a + 1, d + 1)] - S[cbind(b + 1, c + 1)] + S[cbind(a + 1, c + 1)] }
  Sall <- sat(own); nis <- own[, .N, by = island]
  placed <- attr(lab, "placed"); if (!is.null(boxes)) placed <- rbind(placed, boxes[, .(x0, y0, x1, y1)])
  segs <- attr(lab, "segs")
  sp <- if (is.null(segs) || !nrow(segs)) NULL else rbindlist(lapply(seq_len(nrow(segs)), function(s) { t <- seq(0, 1, length.out = max(2, ceiling(sqrt((segs[s, 3] - segs[s, 1])^2 + (segs[s, 4] - segs[s, 2])^2) / 0.3))); data.table(x = segs[s, 1] + t * (segs[s, 3] - segs[s, 1]), y = segs[s, 2] + t * (segs[s, 4] - segs[s, 2])) }))
  box <- NULL; todo <- which(is.na(lab$x)); todo <- todo[order(nis$N[match(lab$island[todo], nis$island)])]                              # the subgroups with the fewest dots choose first
  for (i in todo) {
    me <- own[island == lab$island[i]]; Sme <- sat(me); w <- text_w(lab$label[i], pt, face) / 2 + pad; h <- pt * 25.4 / 72 * 0.46 + pad
    xr <- c(max(min(me$x) - w, w + 0.5), min(max(me$x) + w, W - w - 0.5)); yr <- c(max(min(me$y) - h, h + 0.5), min(max(me$y) + h, H - h - 0.5))
    cand <- CJ(x = seq(xr[1], max(xr), step), y = seq(yr[1], max(yr), step))
    cand[, `:=`(n_own = bsum(Sme, x - w, y - h, x + w, y + h), n_all = bsum(Sall, x - w, y - h, x + w, y + h))]; cand <- cand[n_own > 0]
    if (!is.null(placed)) for (k in seq_len(nrow(placed))) cand <- cand[x + w < placed$x0[k] - 0.25 | x - w > placed$x1[k] + 0.25 | y + h < placed$y0[k] - 0.25 | y - h > placed$y1[k] + 0.25]
    if (!is.null(sp)) for (j in seq_len(nrow(sp))) cand <- cand[!(abs(x - sp$x[j]) < w + 0.3 & abs(y - sp$y[j]) < h + 0.3)]
    if (!nrow(cand)) stop("no place for ", lab$label[i], " on its own cells")
    cx <- stats::median(me$x); cy <- stats::median(me$y)
    cand[, score := n_own^2 / n_all]; z <- cand[order(-round(score, 1), (x - cx)^2 + (y - cy)^2)][1]
    set(lab, i, "x", z$x); set(lab, i, "y", z$y)
    bx <- data.table(x0 = z$x - w, y0 = z$y - h, x1 = z$x + w, y1 = z$y + h); placed <- rbind(placed, bx)
    box <- rbind(box, cbind(bx, island = lab$island[i], own_dots_under_the_name = z$n_own, all_dots_under_the_name = z$n_all, share_of_the_subgroup_under_the_name = z$n_own / nrow(me)))
  }
  list(lab = lab, box = box)
}
white_grounds <- function(box) if (is.null(box)) NULL else geom_rect(data = box, aes(xmin = x0, xmax = x1, ymin = y0, ymax = y1), fill = "#FFFFFF", colour = NA)

# ======================================================================================================================= umap
if ("umap" %in% only) panel("umap", {
  W <- PWd[["umap"]]; H <- PHt[["umap"]]
  s <- fread(file.path(MD, "map_cells.tsv.gz")); mrec <- fromJSON(file.path(MD, "record.json")); mu <- fread(file.path(MD, "map_units.tsv"))
  stopifnot(nrow(s) == mrec$cells_in_the_map, identical(mu$unit_id, units$unit_id), all(s$unit %in% (seq_len(NU) - 1L)), !anyNA(s$x), !anyNA(s$y))
  s[, key := units$label[unit + 1L]]
  bx0 <- c(3.2, 2.6, W - 3.2, H - 4.4); ANGS <- seq(0, 355, by = 5); x00 <- s$x; y00 <- s$y
  turn <- function(a) { r <- a * pi / 180; list(x = x00 * cos(r) - y00 * sin(r), y = x00 * sin(r) + y00 * cos(r)) }
  scs <- vapply(ANGS, function(a) { t <- turn(a); fit_map(t$x, t$y, bx0)$s }, 0)
  cand <- ANGS[order(-scs, ANGS)]; cand <- cand[scs[match(cand, ANGS)] >= 0.98 * max(scs)]; if (0 %in% cand) cand <- 0
  ncorner <- vapply(cand, function(a) { t <- turn(a); m <- fit_map(t$x, t$y, bx0); sum(m$fx(t$x) < 14.6 & m$fy(t$y) < 10.2) }, 0)
  ANG <- cand[if (any(ncorner == 0)) which(ncorner == 0)[1] else which.min(ncorner)]; t <- turn(ANG); s[, `:=`(ux = t$x, uy = t$y)]
  cat(sprintf("map turned by %d degrees: scale %.3f mm per unit (not turned %.3f, largest %.3f)\n", as.integer(ANG), scs[match(ANG, ANGS)], scs[1], max(scs)))
  for (band in c(0, 3, 6, 9.9)) {                                            # the corner of the UMAP arrows must hold no cell; else the map leaves a band under it
    m <- fit_map(s$ux, s$uy, c(3.2, 2.6 + band, W - 3.2, H - 4.4)); s[, `:=`(x = m$fx(ux), y = m$fy(uy))]
    g <- print_grid(s, 0.145); n_arrow <- g[x < 14.4 & y < 10.0, .N]
    if (n_arrow == 0) break
  }
  stopifnot(n_arrow == 0); g[, col := unname(UC[key])]
  cat(sprintf("cells %d, dots drawn %d, band under the map %.1f mm, map box (mm) %s\n", nrow(s), nrow(g), band, paste(round(m$box, 1), collapse = " ")))
  # dashed outlines around the published types that are the main type of a subgroup, where the lineage has several (mascarade::generateMask on all cells of the map)
  topt <- unique(units$top_published); st <- s[fine %in% topt]; msk <- NULL; osh <- NULL
  if (uniqueN(st$fine) >= 2) { io <- island_outlines(st$x, st$y, st$fine, st$fine, minSize = 50); msk <- io$mask; osh <- io$share
    cat(sprintf("outlines: %d published types, %d closed lines; share of the cells of a type inside its outline %.2f to %.2f\n", uniqueN(msk$cl), uniqueN(msk$group), min(osh$inside), max(osh$inside))) }
  LEG <- data.table(x0 = c(0, 0), y0 = c(H - 4.2, 0), x1 = c(4.2, 14.4), y1 = c(H, 10.0))                                              # panel letter, UMAP arrows
  tl <- data.table(label = unname(ULAB[units$label]), island = units$label); tl <- tl[island %in% g$key]; own <- g[, .(x, y, island = key)]
  koff <- if (is.null(msk)) NULL else msk[, .(x, y)]                                                                          # a name does not stand on an outline
  lab <- best_names(tl, own, W, H, boxes = LEG, pt = 5, dia = 0.17, pad = 0.35, max_d = 7, cross_ok = TRUE, clear = TRUE, max_fh = 0, leader_clear = 1.2, keep_off = koff)
  # a name without a line must stand beside cells of its own subgroup: of the dots within 1.2 mm of the name at least 60 % are its own; else it goes to a white ground
  hw <- function(i) text_w(lab$label[i], 5) / 2 + 0.35; hh <- 5 * 25.4 / 72 * 0.46 + 0.35
  pure <- vapply(seq_len(nrow(lab)), function(i) { if (is.na(lab$x[i])) return(NA_real_); q <- own[abs(x - lab$x[i]) < hw(i) + 1.2 & abs(y - lab$y[i]) < hh + 1.2]; if (!nrow(q)) 1 else mean(q$island == lab$island[i]) }, 0)
  drop <- which(!is.na(lab$x) & !lab$leader & pure < 0.6); how <- ifelse(is.na(lab$x) | seq_len(nrow(lab)) %in% drop, "on a white ground where the subgroup is densest", ifelse(lab$leader, "on white beside its cells, with a line", "on white beside its cells"))
  if (length(drop)) for (cc in c("x", "y")) set(lab, drop, cc, NA_real_)
  keepi <- which(!is.na(lab$x))
  data.table::setattr(lab, "placed", if (length(keepi)) data.table(x0 = lab$x[keepi] - vapply(keepi, hw, 0), y0 = lab$y[keepi] - hh, x1 = lab$x[keepi] + vapply(keepi, hw, 0), y1 = lab$y[keepi] + hh) else NULL)
  sg <- lab[keepi][leader == TRUE]; data.table::setattr(lab, "segs", if (nrow(sg)) as.matrix(sg[, .(lx, ly, tx, ty)]) else NULL)
  ac <- at_core(lab, own, W, H, boxes = LEG); lab <- ac$lab; stopifnot(!anyNA(lab$x))
  cat(sprintf("names: %d beside their cells (%d with a line), %d on a white ground (%d of them moved there because the cells beside the name were mostly of other subgroups)\n",
              sum(how != "on a white ground where the subgroup is densest"), sum(how == "on white beside its cells, with a line"), sum(how == "on a white ground where the subgroup is densest"), length(drop)))
  RH <- 2.15; rs <- 0.5; gx <- ceiling(W / rs); gy <- ceiling(H / rs); tbc <- fmt(units$n_cells); tbs <- units$short_name
  mark <- function(o, x, y, k) { ix <- ceiling(x / rs); iy <- ceiling(y / rs); for (dx in -k:k) for (dy in -k:k) { a_ <- ix + dx; b_ <- iy + dy; ok <- a_ >= 1 & a_ <= gx & b_ >= 1 & b_ <= gy; o[cbind(a_[ok], b_[ok])] <- 1L }; o }
  mrect <- function(o, x0, y0, x1, y1) { a_ <- max(1, floor(x0 / rs)):min(gx, ceiling(x1 / rs)); b_ <- max(1, floor(y0 / rs)):min(gy, ceiling(y1 / rs)); o[a_, b_] <- 1L; o }
  occ <- mark(matrix(0L, gx, gy), g$x, g$y, 3L); if (!is.null(msk)) occ <- mark(occ, msk$x, msk$y, 4L)
  for (i in seq_len(nrow(lab))) { occ <- mrect(occ, lab$x[i] - hw(i) - 1, lab$y[i] - hh - 1, lab$x[i] + hw(i) + 1, lab$y[i] + hh + 1)
    if (isTRUE(lab$leader[i])) { nq <- max(2, ceiling(sqrt((lab$tx[i] - lab$lx[i])^2 + (lab$ty[i] - lab$ly[i])^2) / 0.4)); tq <- seq(0, 1, length.out = nq); occ <- mark(occ, lab$lx[i] + tq * (lab$tx[i] - lab$lx[i]), lab$ly[i] + tq * (lab$ty[i] - lab$ly[i]), 3L) } }
  occ <- mrect(mrect(occ, 0, H - 5.4, 5.4, H), 0, 0, 15.6, 11.2)                                                                        # panel letter, UMAP arrows
  tblocks <- if (anyDuplicated(tbs)) unname(lapply(split(seq_len(NU), factor(ucls0, unique(ucls0))), function(ix) list(ix = ix, head = sub("^CB_", "", ucls0[ix[1]]), key = FALSE))) else list(list(ix = seq_len(NU), head = "Subgroup", key = FALSE))
  TWb <- 2.6 + max(text_w(c(tbs, vapply(tblocks, function(b) b$head, "")), 5)) + 2.2 + max(text_w(c(tbc, "Cells"), 5)) + 0.4; if (!is.null(msk)) TWb <- max(TWb, 2.6 + text_w("Published type", 5) + 0.4)
  place_blocks <- function(blocks) {                                         # a free rectangle for every block (the highest first), or NULL
    if (!is.null(msk)) blocks[[length(blocks)]]$key <- TRUE                  # the last block also explains the dashed outline
    o <- occ; out <- vector("list", length(blocks)); twc <- ceiling(TWb / rs); hs <- vapply(blocks, function(b) (length(b$ix) + 1 + (if (isTRUE(b$key)) 1 else 0)) * RH + 0.6, 0)
    for (bi in order(-hs)) { thc <- ceiling(hs[bi] / rs); i1 <- floor(1 / rs) + 1; i2 <- gx - twc - floor(1 / rs); j2 <- gy - thc - floor(1 / rs); if (i2 <= i1 || j2 <= i1) return(NULL)
      ii <- i1:i2; jj <- i1:j2; Ss <- matrix(0, gx + 1, gy + 1); Ss[-1, -1] <- t(apply(apply(o, 2, cumsum), 1, cumsum))
      bsum <- function(e) Ss[pmin(ii + twc + e, gx + 1), pmin(jj + thc + e, gy + 1), drop = FALSE] - Ss[pmax(ii - e, 1), pmin(jj + thc + e, gy + 1), drop = FALSE] - Ss[pmin(ii + twc + e, gx + 1), pmax(jj - e, 1), drop = FALSE] + Ss[pmax(ii - e, 1), pmax(jj - e, 1), drop = FALSE]   # what lies in the block widened by e grid steps on every side
      fr <- which(bsum(0) == 0, arr.ind = TRUE); if (!nrow(fr)) return(NULL)
      for (e in seq(2, 24, by = 2)) { f2 <- which(bsum(e) == 0, arr.ind = TRUE); if (!nrow(f2)) break; fr <- f2 }                    # the places with the widest clear margin (up to 12 mm) around the block
      cbx <- (ii[fr[, 1]] - 1) * rs; cby <- (jj[fr[, 2]] - 1) * rs; ccx <- cbx + TWb / 2; ccy <- cby + hs[bi] / 2
      kk <- which.min(pmin(sqrt(ccx^2 + ccy^2), sqrt((W - ccx)^2 + ccy^2), sqrt(ccx^2 + (H - ccy)^2), sqrt((W - ccx)^2 + (H - ccy)^2)))
      out[[bi]] <- c(blocks[[bi]], list(x0 = cbx[kk], y0 = cby[kk], h = hs[[bi]])); o <- mrect(o, cbx[kk] - 1, cby[kk] - 1, cbx[kk] + TWb + 1, cby[kk] + hs[[bi]] + 1) }
    out }
  PB <- place_blocks(tblocks)
  if (is.null(PB) && length(tblocks) == 1 && NU >= 6) { h1 <- seq_len(ceiling(NU / 2)); PB <- place_blocks(list(list(ix = h1, head = "Subgroup", key = FALSE), list(ix = setdiff(seq_len(NU), h1), head = "Subgroup", key = FALSE))) }
  TB <- NULL; tbox <- list(); tx5 <- function(x, y, label, hjust) annotate("text", x = x, y = y, label = label, hjust = hjust, vjust = 0.5, family = "Arial", size = A5, colour = "#222222")
  if (!is.null(PB)) for (b in PB) { hy <- b$y0 + b$h - 0.3 - RH * 0.5; yrow <- hy - RH * seq_along(b$ix)
    TB <- c(TB, list(tx5(b$x0 + 2.6, hy, b$head, 0), tx5(b$x0 + TWb - 0.4, hy, "Cells", 1), annotate("point", x = b$x0 + 1.1, y = yrow, colour = unname(UC[units$label[b$ix]]), size = pt_mm(1.3), stroke = 0, shape = 16),
                     tx5(b$x0 + 2.6, yrow, tbs[b$ix], 0), tx5(b$x0 + TWb - 0.4, yrow, tbc[b$ix], 1)),
            if (isTRUE(b$key)) list(annotate("segment", x = b$x0 + 0.2, xend = b$x0 + 2.0, y = min(yrow) - RH, yend = min(yrow) - RH, colour = "#475569", linewidth = 0.2, linetype = "42"), tx5(b$x0 + 2.6, min(yrow) - RH, "Published type", 0)))
    tbox[[length(tbox) + 1]] <- c(b$x0, H - b$y0 - b$h, b$x0 + TWb, H - b$y0) }
  cat(if (is.null(PB)) sprintf("table of the subgroups: no free rectangles in the panel (blocks %.1f mm wide), not drawn\n", TWb) else sprintf("table of the subgroups: %d block(s), %.1f mm wide, at %s (mm from the bottom left)\n", length(PB), TWb, paste(vapply(PB, function(b) sprintf("(%.1f, %.1f)", b$x0, b$y0), ""), collapse = " ")))
  pa <- mm_canvas(W, H) + dots(g, g$col, 0.17) + (if (!is.null(msk)) geom_path(data = msk, aes(x, y, group = group), colour = "#475569", linewidth = 0.2, linetype = "42")) +
    white_grounds(ac$box) + label_layers(lab, colour = INK, pt = 5, lead = "#6B7280") + umap_arrows(names = c("UMAP 1", "UMAP 2")) + TB
  nc <- s[, .N, by = key][match(units$label, key)]$N; nd <- g[, .N, by = key][match(units$label, key)]$N; j <- match(units$label, lab$island); bj <- if (is.null(ac$box)) rep(NA_integer_, NU) else match(units$label, ac$box$island)
  wt(data.table(subgroup = units$label, name_in_the_panel = unname(ULAB[units$label]), cells_in_the_lineage = units$n_cells, cells_in_the_map = nc, dots = nd, colour = unname(UC[units$label]),
                name_x_mm = round(lab$x[j], 2), name_y_mm = round(lab$y[j], 2), name_stands = how[j], share_of_the_cells_beside_the_name_that_are_its_own = round(pure[j], 3),
                share_of_the_subgroup_under_the_white_ground = if (is.null(ac$box)) NA_real_ else round(ac$box$share_of_the_subgroup_under_the_name[bj], 4)), tname("umap", "subgroups"))
  if (!is.null(osh)) wt(osh[, .(published_type = nice(sub("^CB_", "", sub(".*::", "", cl))), cells_of_the_type_inside_its_outline = round(inside, 4))], tname("umap", "outlines"))
  PROV$umap <- prov("slot umap")
  save_panel(pa, stem("umap"), W, H, legends = tbox, provenance = PROV$umap)
  LOG$umap <- list(cells = nrow(s), dots = nrow(g), band_mm = band, turned_by_degrees = as.integer(ANG), names = data.table(label = lab$label, how = how))
})

if ("alluvial" %in% only) panel("alluvial", {
  W <- PWd[["alluvial"]]; H <- PHt[["alluvial"]]
  s <- fread(file.path(D, "s1_umap.tsv"))
  multi <- uniqueN(s$fine) > 1
  ucls <- sub("^CB_", "", sub("^lynkeus:subgroup:([^:]+):.*$", "\\1", units$unit_id))
  UL <- if (!multi) units$label else if (anyDuplicated(units$short_name)) paste(ucls, units$short_name) else units$short_name   # unique; published type is the right axis
  pt <- function(z) sub("^CB_", "", sub(".*::", "", z))
  s[, unit_label := UL[unit + 1]]
  s[, right := if (multi) pt(fine) else region]
  if (!multi) s <- s[right %in% c("fovea", "macula", "periphery")]
  a <- s[, .N, by = .(unit_label, right)]
  a[, N := as.numeric(N)][, N := N / sum(N), by = unit_label]              # every subgroup drawn with equal height; ribbons = share of its cells
  if (multi) {                                                             # right axis: published types that are the top type of a subgroup and hold >= 4 % of the height; the rest pooled
    topt <- unique(pt(units$top_published))
    a[!(right %in% topt), right := "Other"]
    fr <- a[, .(f = sum(N)), by = right][, f := f / sum(f)]
    a[right %in% fr[f < .04 & right != "Other"]$right, right := "Other"]
    a <- a[, .(N = sum(N)), by = .(unit_label, right)]
  }
  a[, unit_label := factor(unit_label, levels = UL)]
  rl <- unique(if (multi) c(intersect(pt(units$top_published), unique(a$right)), intersect("Other", unique(a$right))) else intersect(c("fovea", "macula", "periphery"), unique(a$right)))
  RN <- if (multi) nice(rl) else cap1(rl); RN[RN == "Fibro"] <- "CB fibroblast"; stopifnot(!anyDuplicated(RN))
  a[, right := factor(right, levels = rl, labels = RN)]
  Lw <- max(txt_w_mm(c(UL, RN), 5.0)) + 1.4; SWb <- max(1 / 5, Lw / ((W - 1.5) / 1.36)); ADD <- 0.18     # stratum width fits the longest label
  if (SWb / 2 + 0.02 > ADD) { SWb <- 1.04 * Lw / ((W - 1.4) - Lw); ADD <- SWb / 2 + 0.02 }             # a long name (S11: "CB fibroblast"): the strata are widened and the axis with them, so that they stay inside the panel
  ADDR <- ADD
  hr <- a[, .(f = sum(N)), by = right]; hr[, f := f / sum(f)]; OUTR <- any(hr$f * (H - 9.4) < 1.95)
  if (OUTR) { LwL <- max(txt_w_mm(UL, 5.0)) + 1.4; RWm <- max(txt_w_mm(RN, 5.0)) + 2.6
    LRm <- max(LwL / 2 + 0.5, txt_w_mm("Subgroup", 5.2) / 2 + 1.0); RRm <- LwL / 2 + RWm; DST <- W - 1.4 - LRm - RRm; stopifnot(DST > 18)   # room left of the first axis (half a stratum, or half the axis name) and right of the second (half a stratum and the names); DST: distance of the two axes (mm)
    SWb <- LwL / DST; ADD <- LRm / DST; ADDR <- RRm / DST }
  TOPM <- if (0.6 + (ADD - SWb / 2) * (W - 1.4) / (1 + ADD + ADDR) < 4.8) 4.6 else 3                    # strata that reach the corner of the panel letter start under it
  mk_b <- function(lay = NULL) ggplot(a, aes(y = N, axis1 = unit_label, axis2 = right)) +
    geom_alluvium(aes(fill = unit_label), colour = NA, width = SWb, knot.pos = .4, alpha = 1) +
    geom_stratum(width = SWb, fill = "white", colour = "#777777", linewidth = .15) +
    (if (OUTR) geom_text(stat = "stratum", aes(label = after_stat(ifelse(x == 1, as.character(stratum), ""))), size = 5.0 / .pt, family = "Arial", colour = INK)
     else geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = 5.0 / .pt, family = "Arial", colour = INK)) + lay +
    scale_fill_manual(values = stats::setNames(blend_hex(unname(UC), .55), UL), guide = "none") +
    scale_x_discrete(limits = c("Subgroup", if (multi) "Published type" else "Region"), expand = expansion(add = c(ADD, ADDR))) +
    scale_y_continuous(expand = expansion(mult = 0)) + labs(x = NULL, y = NULL) + th +
    theme(axis.line = element_blank(), axis.ticks = element_blank(), axis.text.y = element_blank(), axis.text.x = element_text(size = 5.2), plot.margin = margin(TOPM, .8, .6, .6, "mm"))
  pb <- mk_b()
  if (OUTR) {
    sd <- as.data.table(ggplot_build(pb)$data[[2]]); sd <- sd[x == 2, .(stratum = as.character(stratum), ymin, ymax)]; stopifnot(nrow(sd) == length(RN), setequal(sd$stratum, RN))
    hmm <- panel_mm(pb, W, H)[["h"]]; tot <- max(sd$ymax); gp <- 2.15 / hmm * tot; sd[, yc := (ymin + ymax) / 2]; setorder(sd, -yc); y_ <- sd$yc
    for (k in seq_along(y_)[-1]) y_[k] <- min(y_[k], y_[k - 1] - gp)                                    # from the top: no name nearer to the one above than a line
    if (min(y_) < gp / 2) { y_[length(y_)] <- gp / 2; for (k in rev(seq_along(y_))[-1]) y_[k] <- max(y_[k], y_[k + 1] + gp) }
    stopifnot(max(y_) <= tot - gp / 4); sd[, ly := y_]
    pb <- mk_b(list(geom_segment(data = sd, aes(x = 2 + SWb / 2, xend = 2 + SWb / 2 + 1.5 / DST, y = yc, yend = ly), colour = "#777777", linewidth = .13, inherit.aes = FALSE),
                    geom_text(data = sd, aes(x = 2 + SWb / 2 + 2.0 / DST, y = ly, label = stratum), hjust = 0, size = 5.0 / .pt, family = "Arial", colour = INK, inherit.aes = FALSE)))
  }
  wt(a[, .(subgroup = as.character(unit_label), right_axis = as.character(right), share_of_the_subgroup = round(N, 5))], tname("alluvial", "flows"))
  PROV$alluvial <- prov("slot alluvial")
  save_r_panel(pb, stem("alluvial"), W, H, OUT, provenance = PROV$alluvial)
  LOG$alluvial <- list(right = if (multi) "published type" else "region", strata_right = RN)
})

if ("markers" %in% only) panel("markers", {
  W <- PWd[["markers"]]; H <- PHt[["markers"]]
  xe <- fread(file.path(MD, "marker_expression_cells.tsv.gz")); mk <- fread(file.path(D, "s3_markers.tsv")); d0 <- fread(file.path(D, "s3_dots.tsv")); mrk <- fromJSON(file.path(src_path("maps_lineage"), "marker_expression_record.json"))$lineages[[LIN]]
  per <- if (nrow(units) > 12) 1 else if (nrow(units) > 8) 2 else 3
  if (length(VR$c$per_unit)) stopifnot(per == VR$c$per_unit)
  mk[, rk := seq_len(.N), by = unit]; keepm <- mk[rk <= per][order(unit, rk)]; genes <- unique(keepm$gene); stopifnot(identical(genes, unlist(mrk$genes)), all(genes %in% names(xe)), nrow(xe) == mrk$cells_read)
  labg <- unique(d0[lgl(is_label_gene)]$gene); gl <- ifelse(genes %in% labg, paste0(genes, "†"), genes)
  vd <- melt(xe, id.vars = "unit", measure.vars = genes, variable.name = "gene", value.name = "value")
  vd[, `:=`(sub = factor(units$label[unit + 1L], levels = units$label, labels = unname(ULAB[units$label])), gene_f = factor(as.character(gene), levels = genes, labels = gl))]
  su <- fread(file.path(MD, "marker_expression_units.tsv")); FS <- 5.0; fills <- stats::setNames(unname(UC[units$label]), unname(ULAB[units$label]))
  pc <- ggplot(vd, aes(x = sub, y = value, fill = sub)) +
    geom_violin(scale = "width", trim = TRUE, colour = INK, linewidth = 0.18, width = 0.9, show.legend = FALSE) +
    facet_grid(gene_f ~ ., scales = "free_y", switch = "y") + scale_fill_manual(values = fills) + scale_y_continuous(breaks = NULL) +
    labs(x = NULL, y = "Expression, ln(1 + CP10K)", caption = if (any(genes %in% labg)) "† Label gene" else NULL) + th +
    theme(strip.text.y.left = element_text(size = FS, face = "italic", angle = 0, hjust = 1, colour = INK, margin = margin(r = 0.8, unit = "mm")), strip.background = element_blank(), strip.placement = "outside", strip.clip = "off",
          panel.spacing.y = unit(0.25, "mm"), axis.line.y = element_blank(), axis.text.x = element_text(size = FS, colour = INK, angle = 90, hjust = 1, vjust = 0.5), axis.title.y = element_text(size = 5.2),
          plot.caption = element_text(size = 5.0, hjust = 0, colour = "#444444", margin = margin(0.4, 0, 0, 0, "mm")), plot.margin = margin(3.0, 0.8, 0.6, 0.6, "mm"))
  wt(merge(su, unique(keepm[, .(gene, marker_of_unit = unit)]), by = "gene")[order(match(gene, genes), unit), .(gene, label_gene = gene %in% labg, marker_of = unname(ULAB[units$label[marker_of_unit + 1L]]), subgroup = unname(ULAB[units$label[unit + 1L]]), cells_read,
                                                                                                    mean_ln1p_cp10k = mean_log1p_cp10k, share_of_cells_with_a_count, share_in_the_released_table_of_all_cells)], tname("markers", "violins"))
  PROV$markers <- prov("slot markers")
  save_r_panel(pc, stem("markers"), W, H, OUT, provenance = PROV$markers)
  LOG$markers <- list(per_unit = per, genes = genes)
})

if ("ridges" %in% only) panel("ridges", {
  suppressPackageStartupMessages(library(ggridges))
  W <- PWd[["ridges"]]; H <- PHt[["ridges"]]
  dens <- fread(file.path(MD, "ridge_density_all_cells.tsv")); summ <- fread(file.path(MD, "ridge_summary_all_cells.tsv")); axes <- unlist(VP$d$axes)
  stopifnot(length(axes) %in% 1:2, all(axes %in% unlist(meta$licensed_axes)), all(axes %in% dens$state), all(axes %in% summ$state))
  dens <- dens[state %in% axes]; summ <- summ[state %in% axes]; OVER <- 1.8; AL <- unname(ax_short(axes))
  summ[, drawn := cells_with_a_licensed_readout >= 20]; dens <- merge(dens, summ[, .(unit, state, drawn)], by = c("unit", "state"))[drawn == TRUE]
  dens[, `:=`(b = NU - 1 - unit, st = factor(unname(ax_short(state)), AL), col = unname(UC[units$label[unit + 1L]]))]; summ[, `:=`(b = NU - 1 - unit, st = factor(unname(ax_short(state)), AL))]
  sd <- summ[drawn == TRUE]; sd[, hm := mapply(function(u, s_, m) { q <- dens[unit == u & state == s_]; stats::approx(q$x, q$density, xout = m, rule = 2)$y * OVER }, unit, state, median)]
  ends <- dens[, .(x0 = min(x), x1 = max(x)), by = .(unit, st, b)]
  pd <- ggplot() + ggridges::geom_ridgeline(data = dens, aes(x = x, y = b, height = density * OVER, group = unit, fill = I(col)), colour = "#3F3F3F", linewidth = lwp(0.3)) +
    geom_segment(data = ends, aes(x = x0, xend = x1, y = b, yend = b), colour = "#3F3F3F", linewidth = lwp(0.25)) +
    geom_segment(data = sd, aes(x = median, xend = median, y = b, yend = b + hm * 0.55), colour = "#FFFFFF", linewidth = lwp(0.5)) +
    facet_grid(. ~ st, scales = "free_x") + scale_x_continuous(labels = ticks, n.breaks = 4, expand = c(0, 0)) +
    scale_y_continuous(breaks = (NU - 1):0, labels = unname(ULAB[units$label]), limits = c(-0.3, NU - 1 + OVER + 0.15), expand = c(0, 0)) +
    labs(x = "State readout (High − Low sentence)", y = NULL) + th +
    theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(), axis.text.y = element_text(size = 5.0, colour = "#222222", vjust = 0), strip.background = element_blank(),
          strip.text = element_text(size = 5.0, colour = "#111111", margin = margin(0, 0, 0.8, 0, "mm")), strip.clip = "off", panel.spacing.x = unit(2.0, "mm"), plot.margin = margin(3.0, 1.2, 0.6, 0.6, "mm"))
  wt(summ[, .(readout = unname(ax_short(state)), subgroup = unname(ULAB[units$label[unit + 1L]]), cells_of_the_subgroup = cells_of_the_unit, cells_with_the_readout = cells_with_a_licensed_readout, median, q25, q75, drawn)], tname("ridges", "medians"))
  PROV$ridges <- prov("slot ridges")
  save_r_panel(pd, stem("ridges"), W, H, OUT, provenance = PROV$ridges)
  LOG$ridges <- list(axes = axes, not_drawn = summ[drawn == FALSE]$unit_label)
})

if ("heldout" %in% only) panel("heldout", {
  W <- PWd[["heldout"]]; H <- PHt[["heldout"]]
  h <- fread(file.path(D, "s5_heldout.tsv")); h <- h[!is.na(disc) & !is.na(cal)]
  groups <- unlist(VP$e$axes); ng <- vapply(groups, function(a) h[axis == a, .N], 0L)
  stopifnot(length(groups) %in% 1:2, all(ng >= 3), all(ng == unlist(VP$e$n_genes)[groups]))
  h <- h[axis %in% groups]; md <- h[, .(disc = stats::median(disc) * 1e4, cal = stats::median(cal) * 1e4), keyby = axis][match(groups, axis)]
  stopifnot(max(abs(md$disc - unlist(VP$e$median_disc_x1e4)[groups])) < 1e-6, max(abs(md$cal - unlist(VP$e$median_cal_x1e4)[groups])) < 1e-6)
  GL <- c("Discovery", "Calibration"); PL <- stats::setNames(vapply(seq_along(groups), function(k) wrap2(sprintf("%s (%d)", unname(ax_short(groups[k])), ng[[k]]), 5, (W - 14) / length(groups) - 1), ""), groups)
  long <- rbind(h[, .(axis, gene, grp = GL[1], v = disc * 1e4)], h[, .(axis, gene, grp = GL[2], v = cal * 1e4)]); long[, `:=`(grp = factor(grp, GL), prog = factor(unname(PL[axis]), unname(PL[groups])), id = paste(axis, gene))]
  pe <- ggplot(long, aes(grp, v)) + geom_hline(yintercept = 0, colour = "#999999", linewidth = lwp(0.3), linetype = "dashed") +
    geom_boxplot(aes(fill = grp), outlier.shape = NA, linewidth = 0.25, width = 0.5, colour = "#444444") + geom_line(aes(group = id), colour = NS, linewidth = lwp(0.35)) + geom_point(aes(colour = grp), size = pt_mm(0.8), stroke = 0) +
    facet_wrap(~ prog, nrow = 1) + scale_fill_manual(values = stats::setNames(c(blend_hex("#8C8C8C", 0.30), blend_hex(EXPR[4], 0.30)), GL), guide = "none") + scale_colour_manual(values = stats::setNames(c("#6E6E6E", EXPR[4]), GL), guide = "none") +
    scale_x_discrete(labels = c(Discovery = "Disc.", Calibration = "Cal.")) + scale_y_continuous(labels = ticks) + labs(x = NULL, y = "State readout change after zeroing\na held-out member gene (×10⁻⁴)") + th +
    theme(strip.background = element_blank(), strip.text = element_text(size = 5.0, colour = "#111111", lineheight = 0.95, margin = margin(0, 0, 0.8, 0, "mm")), strip.clip = "off", axis.title.y = element_text(size = 5.0, lineheight = 0.95),
          panel.spacing.x = unit(1.6, "mm"), plot.margin = margin(3.2, 0.8, 0.6, 0.6, "mm"))
  rho <- vapply(groups, function(a) if (h[axis == a, .N] >= 4) stats::cor(h[axis == a]$disc, h[axis == a]$cal, method = "spearman") else NA_real_, 0)
  wt(h[, .(programme = unname(ax_short(axis)), axis, gene, discovery_x1e4 = disc * 1e4, calibration_x1e4 = cal * 1e4, n_disc, n_cal)], tname("heldout", "genes"))
  PROV$heldout <- prov("slot heldout")
  save_r_panel(pe, stem("heldout"), W, H, OUT, provenance = PROV$heldout)
  LOG$heldout <- list(groups = groups, n = ng)
})

if ("programmes" %in% only) panel("programmes", {
  suppressPackageStartupMessages(library(ggbeeswarm))
  W <- PWd[["programmes"]]; H <- PHt[["programmes"]]; stopifnot(identical(VP$e$kind, "programme zeroing"))
  DB <- folder("LYNKEUS_PERTURBATION_DB", rel_path("perturbation_library/lynkeus_paneye_perturbation_v3.sqlite"))
  sql <- sprintf("SELECT unit_code, program, within_shift, within_fold_over_null, q_bh, n_donors, mean_hit_genes FROM g_program_effects WHERE unit_code IN (%s);", paste(as.integer(units$unit_code), collapse = ","))
  g <- if (nzchar(Sys.which("sqlite3"))) fread(text = system2("sqlite3", c("-readonly", "-header", "-separator", shQuote("\t"), shQuote(paste0("file:", DB, "?mode=ro&immutable=1")), shQuote(sql)), stdout = TRUE), sep = "\t") else {
    con <- DBI::dbConnect(RSQLite::SQLite(), DB, flags = RSQLite::SQLITE_RO); on.exit(DBI::dbDisconnect(con), add = TRUE); data.table(DBI::dbGetQuery(con, sql)) }
  g <- g[is.finite(within_fold_over_null) & within_fold_over_null > 0]; stopifnot(nrow(g) > 0)
  med <- g[, .(m = stats::median(within_fold_over_null)), by = program][order(-m)]; progs <- med$program[seq_len(min(10, nrow(med)))]
  stopifnot(identical(progs, unlist(VP$e$programmes)), max(abs(med$m[seq_along(progs)] - unlist(VP$e$median_fold)[progs])) < 1e-3)
  g <- g[program %in% progs]; stopifnot(nrow(g) == VP$e$n_points, g[q_bh < 0.05, .N] == VP$e$n_unit_programme_q05)
  pn <- function(p) { w <- strsplit(p, "_", fixed = TRUE)[[1]]; w <- ifelse(w == toupper(w), w, tolower(w)); w[w == "denovo"] <- "de novo"; w[w == "muller"] <- "Müller"; w[w == "defense"] <- "defence"; cap1(paste(w, collapse = " ")) }
  names_ <- vapply(progs, pn, ""); ucode <- stats::setNames(units$label, as.character(units$unit_code))
  g[, `:=`(prog = factor(names_[program], rev(unname(names_))), subgroup = unname(ucode[as.character(unit_code)]), sig = q_bh < 0.05)]; g[, col := unname(UC[subgroup])]; stopifnot(!anyNA(g$col), !anyNA(g$prog))
  lx <- log10(g$within_fold_over_null); lo <- floor(min(lx) * 4) / 4 - 0.05; hi <- ceiling(max(lx) * 4) / 4 + 0.05
  xt <- c(0.01, 0.03, 0.1, 0.3, 1, 3, 10, 30, 100, 300, 1000); xt <- xt[log10(xt) >= lo & log10(xt) <= hi]
  if (length(xt) < 2) { xt <- c(0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 50, 100, 200, 500, 1000); xt <- xt[log10(xt) >= lo & log10(xt) <= hi] }
  pp <- ggplot(g, aes(x = within_fold_over_null, y = prog)) + geom_vline(xintercept = 1, colour = "#999999", linewidth = lwp(0.35), linetype = "dashed") +
    ggbeeswarm::geom_quasirandom(aes(fill = I(col), colour = I(ifelse(sig, INK, col)), stroke = I(ifelse(sig, 0.28, 0.01))), shape = 21, size = 1.05, orientation = "y", width = 0.34) +
    scale_x_log10(breaks = xt, labels = format(xt, drop0trailing = TRUE, trim = TRUE, scientific = FALSE), limits = 10^c(lo, hi), expand = c(0, 0)) +
    labs(x = "Identity readout change after zeroing the programme\n(fold over matched random gene sets)", y = NULL) + th +
    theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(), axis.text.y = element_text(size = 5.0, colour = "#222222"), axis.title.x = element_text(size = 5.0, lineheight = 0.95, hjust = 1), plot.margin = margin(3.2, 2.0, 0.6, 0.6, "mm"))
  wt(g[, .(programme = as.character(prog), program, subgroup = ulab(subgroup), fold_over_matched_random_sets = within_fold_over_null, q_bh, n_donors)], tname("programmes", "points"))
  PROV$programmes <- prov("slot programmes")
  save_r_panel(pp, stem("programmes"), W, H, OUT, provenance = PROV$programmes)
  LOG$programmes <- list(programmes = progs, n_points = nrow(g))
})

if ("regulons" %in% only) panel("regulons", {
  suppressPackageStartupMessages({ library(ComplexHeatmap); library(circlize) })
  W <- PWd[["regulons"]]; H <- PHt[["regulons"]]; tag <- paste0("lin_", LIN)
  stab <- fread(file.path(SCN, tag, "out", sprintf("c4_%s_regulon_stability.tsv", tag))); keep <- paste0(stab[n_runs_regulon >= 4]$TF, "(+)")
  stopifnot(length(keep) == VP$f$n_regulons_consensus)
  rss <- list(); for (rep in 0:4) { t <- if (rep == 0) tag else sprintf("%s_rep%d", tag, rep); f <- file.path(SCN, t, "out", sprintf("c4_%s_rss_wide.tsv", t)); if (file.exists(f)) rss[[length(rss) + 1]] <- fread(f, header = TRUE) }
  stopifnot(length(rss) == 5, all(vapply(rss, function(r) setequal(r[[1]], units$label), TRUE)))
  cc <- sort(intersect(Reduce(intersect, lapply(rss, function(r) names(r)[-1])), keep), method = "radix")
  M <- Reduce(`+`, lapply(rss, function(r) as.matrix(r[match(units$label, r[[1]]), cc, with = FALSE]))) / length(rss); rownames(M) <- units$label      # subgroups x regulons, mean over the five runs
  top <- character(0); kper <- if (NU <= 12) 2 else 1                        # the two regulons with the highest mean score per subgroup (one when there are more than 12 subgroups)
  for (u in units$label) for (rg in names(sort(M[u, ], decreasing = TRUE))[seq_len(kper)]) if (!(rg %in% top)) top <- c(top, rg)
  stopifnot(identical(top, unlist(VP$f$shown)))
  X <- t(M[, top, drop = FALSE]); nr <- nrow(X); ncl <- ncol(X); vmin <- min(X); vmax <- max(X); cl <- unname(ULAB[colnames(X)]); best <- apply(X, 2, which.max)      # the regulon with the highest score of every subgroup, among those shown
  gp5 <- function(...) gpar(fontsize = 5, fontfamily = "Arial", ...); colf <- circlize::colorRamp2(seq(vmin, vmax, length.out = length(EXPR)), EXPR)
  rl <- max(txt_w_mm(top, 5, italic = TRUE)); LGH <- 6.4; LGB <- TRUE
  cwm <- min(7.0, (W - rl - 2.0 - 1.6) / ncl); rhm <- min(5.5, (H - 3.4 - max(text_w(cl, 5)) - 2.8 - LGH) / nr)                                  # cells up to 7 x 5.5 mm, so that a lineage with few subgroups fills its panel as well
  if (rhm < 2.0) { LGB <- FALSE; cwm <- min(4.2, (W - rl - 2.0 - 12.5) / ncl); rhm <- min(3.4, (H - 3.4 - max(text_w(cl, 5)) - 2.8) / nr) }
  stopifnot(cwm >= 1.9, rhm >= 1.85)
  if (abs(cwm - rhm) < 0.3 && max(cwm, rhm) < 3.0) rhm <- rhm - 0.3
  ht <- Heatmap(X, name = "rss", col = colf, cluster_rows = FALSE, cluster_columns = FALSE, use_raster = FALSE, rect_gp = gpar(col = "#FFFFFF", lwd = 0.4), border = FALSE,
                row_names_side = "left", row_names_gp = gp5(fontface = "italic", col = "#222222"), column_labels = cl, column_names_rot = 90, column_names_gp = gp5(col = "#222222"), width = unit(ncl * cwm, "mm"), height = unit(nr * rhm, "mm"),
                cell_fun = function(j, i, x, y, w, h, fill) if (best[j] == i) grid.rect(x, y, w - unit(0.5, "mm"), h - unit(0.5, "mm"), gp = gpar(col = "#111111", fill = NA, lwd = 0.8)),
                heatmap_legend_param = if (LGB) list(title = "Specificity score", at = c(vmin, vmax), labels = sprintf("%.2f", c(vmin, vmax)), direction = "horizontal", title_position = "lefttop", title_gp = gp5(col = "#111111"), labels_gp = gp5(),
                                                     legend_width = unit(16, "mm"), grid_height = unit(1.6, "mm"))
                                       else list(title = "Specificity\nscore", at = c(vmin, vmax), labels = sprintf("%.2f", c(vmin, vmax)), title_gp = gp5(lineheight = 0.9, col = "#111111"), labels_gp = gp5(), legend_height = unit(13, "mm"), grid_width = unit(1.6, "mm")))
  wt(data.table(regulon = rep(top, ncl), subgroup = rep(cl, each = nr), mean_specificity_score_of_five_runs = as.vector(X), framed = as.vector(row(X) == matrix(best, nr, ncl, byrow = TRUE))), tname("regulons", "scores"))
  PROV$regulons <- prov("slot regulons")
  save_r_panel(function() ComplexHeatmap::draw(ht, heatmap_legend_side = if (LGB) "bottom" else "right", padding = unit(c(0.6, 0.6, 3.4, 0.6), "mm")), stem("regulons"), W, H, OUT, provenance = PROV$regulons)
  LOG$regulons <- list(shown = top, range = c(vmin, vmax))
})

if ("unitrepro" %in% only) panel("unitrepro", {
  W <- PWd[["unitrepro"]]; H <- PHt[["unitrepro"]]
  stopifnot(fread(file.path(D, "s7_volcano.tsv"))[screenable == 1 & nominee == 1, .N] == 0)
  rp <- fread(file.path(D, "s7_units_repro.tsv"))
  stopifnot(nrow(rp) == nrow(units), identical(rp$label, units$label), !anyNA(rp$n_nominees), !anyNA(rp$n_robust_replicated))
  rp[, shown := factor(unname(ULAB[label]), levels = unname(ULAB[units$label]))][, col := UC[label]][, col_l := blend_hex(col, .45)]
  n_main <- rp$n_nominees[1]; main_lab <- unname(ULAB[units$label[1]])
  left_low <- all(sqrt(rp$n_nominees[seq_len(ceiling(nrow(rp) / 2))]) <= .4 * sqrt(max(rp$n_nominees, 1)))   # left half short: key inside, top left
  KEY_W <- if (left_low) 0 else 25.5; PW <- W - KEY_W
  yb <- c(0, 10, 50, 100, 200, 400, 600, 800); yb <- yb[yb <= max(rp$n_nominees) * 1.05]
  if (length(yb) < 3) yb <- c(0, 1, 2, 5, 10, 20)[c(0, 1, 2, 5, 10, 20) <= max(rp$n_nominees, 2) * 1.05]
  pgb <- ggplot(rp, aes(x = shown)) +
    geom_col(aes(y = n_nominees, fill = I(col_l)), width = .78) +
    geom_col(aes(y = n_robust_replicated, fill = I(col)), width = .40) +
    geom_text(data = rp[n_nominees == 0], aes(y = 0, label = "0"), vjust = -.5, size = 5.0 / .pt, family = "Arial", colour = INK) +
    scale_y_sqrt(breaks = yb, expand = expansion(mult = c(0, .04))) +
    labs(x = NULL, y = "Genes (square-root axis)") + th +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = .5, size = 5.0), axis.ticks.x = element_blank(), plot.margin = margin(3.2, .6, .6, .6, "mm"))
  if (left_low) { pmb <- panel_mm(pgb, PW, H); KX <- PW - .6 - pmb[["w"]] + 2.4; KT <- H - 3.2 - 1.6 } else { KX <- PW + .4; KT <- H / 2 + 8 }
  draw_key_b <- function(x0, ytop) { y <- ytop; p <- 2.5
    grid.rect(unit(x0 + .9, "mm"), unit(y, "mm"), unit(1.7, "mm"), unit(1.7, "mm"), gp = gpar(fill = blend_hex("#6F6F6F", .45), col = NA)); key_text("Nominated", x0 + 2.4, y, 5.0); y <- y - p
    grid.rect(unit(x0 + .9, "mm"), unit(y, "mm"), unit(.85, "mm"), unit(1.7, "mm"), gp = gpar(fill = "#6F6F6F", col = NA))
    key_text("Reproduced in the", x0 + 2.4, y, 5.0); key_text("calibration group", x0 + 2.4, y - 2.0, 5.0); y <- y - p - 2.0 - .8
    key_text("Largest subgroup", x0 + .1, y, 5.0); key_text(sprintf("(%s): %d nominated", main_lab, n_main), x0 + .1, y - 2.0, 5.0) }
  draw_gb <- function() { grid.newpage()
    pushViewport(viewport(x = 0, y = 0, width = PW / W, height = 1, just = c("left", "bottom"))); print(pgb, newpage = FALSE); popViewport()
    draw_key_b(KX, KT) }
  wt(rp[, .(subgroup = as.character(shown), n_screenable_genes, nominated = n_nominees, reproduced_in_the_calibration_group = n_robust_replicated, rho_discovery_vs_calibration = rho_disc_vs_cal)], tname("unitrepro", "bars"))
  PROV$unitrepro <- prov("slot unitrepro")
  save_r_panel(draw_gb, stem("unitrepro"), W, H, OUT, legend_boxes_mm = list(c(KX - .2, KT - (2 * 2.5 + 2.0 + .8 + 2.0) - 1.2, KX + 26.0, KT + 1.2)), provenance = PROV$unitrepro)
  LOG$unitrepro <- list(main = main_lab, n_main = n_main)
})

if ("volcano" %in% only) panel("volcano", {
  W <- PWd[["volcano"]]; H <- PHt[["volcano"]]
  v0 <- fread(file.path(D, "s7_volcano.tsv")); v0[, lab := lgl(is_label_gene)]
  v <- v0[screenable == 1 & is.finite(q)]; stopifnot(v[nominee == 1, .N] > 0)
  ymax_pos <- v[q > 0, max(-log10(q))]                                     # q = 0 (below numerical precision) is drawn just above the largest finite value
  v[, `:=`(x = effect * 1e5, y = fifelse(q > 0, -log10(pmax(q, 1e-300)), ymax_pos * 1.12))]
  q0_genes <- v[q == 0]$gene
  v[, cls := fifelse(robust == 1, fifelse(x > 0, "rob_pos", "rob_neg"), fifelse(nominee == 1, fifelse(x > 0, "nom_pos", "nom_neg"), "bg"))]
  FILL <- c(rob_pos = UPC, rob_neg = DNC, nom_pos = blend_hex(UPC, .45), nom_neg = blend_hex(DNC, .45), bg = NS)
  pick <- function(d) { pos <- d[x > 0][order(-abs(x))]; neg <- d[x < 0][order(-abs(x))]
    np <- min(4, nrow(pos)); nn <- min(4, nrow(neg)); if (np < 4) nn <- min(8 - np, nrow(neg)); if (nn < 4) np <- min(8 - nn, nrow(pos))
    rbind(pos[seq_len(np)], neg[seq_len(nn)]) }
  labd <- pick(v[robust == 1 & lab == FALSE]); would <- pick(v[robust == 1])
  xm <- max(abs(v$x)); XL <- c(-1, 1) * 10^(ceiling(log10(xm) * 10) / 10) * 1.05; YL <- c(0, max(c(v$y, -log10(.05) * 1.25)) * 1.07)   # q line always inside
  br <- c(-1000, -100, -10, 0, 10, 100, 1000); br <- br[abs(br) <= max(abs(XL))]
  n_nom <- v[nominee == 1, .N]; n_rob <- v[robust == 1, .N]
  n_rp <- v[cls == "rob_pos", .N]; n_rn <- v[cls == "rob_neg", .N]; n_nm <- v[cls %in% c("nom_pos", "nom_neg"), .N]; n_lb <- v[lab == TRUE, .N]
  K1 <- list(); K2 <- list()                                                 # the two columns of the key; it lists only what is in the panel
  if (n_rp > 0) K1[[length(K1) + 1]] <- list(t = sprintf("Robust, + (%d)", n_rp), dx = 2.1, f = function(x, y) key_pt(x + .9, y, UPC, INK, 1.5, .5))
  if (n_rn > 0) K1[[length(K1) + 1]] <- list(t = sprintf("Robust, − (%d)", n_rn), dx = 2.1, f = function(x, y) key_pt(x + .9, y, DNC, INK, 1.5, .5))
  if (n_nm > 0) K1[[length(K1) + 1]] <- list(t = sprintf("Nominee only (%d)", n_nom - n_rob), dx = 2.4, f = function(x, y) { key_pt(x + .5, y, blend_hex(UPC, .45), "white", 1.3, .4); key_pt(x + 1.4, y, blend_hex(DNC, .45), "white", 1.3, .4) })
  K2[[1]] <- list(t = sprintf("Screened (%s)", format(nrow(v), big.mark = ",")), dx = 2.1, f = function(x, y) key_pt(x + .9, y, NS, NS, 1.0, .4))
  K2[[2]] <- list(t = "q = 0.05", dx = 2.1, f = function(x, y) grid.lines(unit(c(x + .1, x + 1.7), "mm"), unit(c(y, y), "mm"), gp = gpar(col = "#999999", lwd = .6, lty = 2)))
  if (n_lb > 0) K2[[3]] <- list(t = "Label gene of a state sentence", dx = 2.1, f = function(x, y) key_pt(x + .9, y, "white", "#666666", 1.5, .7))
  if (!length(K1)) { K1 <- K2[1]; K2 <- K2[-1] }
  kcw <- function(K) max(vapply(K, function(e) e$dx + max(txt_w_mm(strsplit(e$t, "\n", fixed = TRUE)[[1]], 5.0)), 0)); KX <- c(3.0, 3.0 + kcw(K1) + 3.0)
  if (KX[2] + kcw(K2) > W - 0.4 && n_lb > 0) K2[[3]]$t <- "Label gene of a\nstate sentence"            # a narrow panel: the long entry takes two lines
  stopifnot(KX[2] + kcw(K2) <= W - 0.4)
  kch <- function(K) sum(vapply(K, function(e) 2.5 + (lengths(strsplit(e$t, "\n", fixed = TRUE)) - 1) * 2.0, 0)); KEYH <- max(kch(K1), kch(K2)) + 0.9; HP <- H - KEYH; PW <- W
  base_g <- function(lay = list()) ggplot(v, aes(x, y)) + lay[["seg"]] +
    geom_hline(yintercept = -log10(.05), linetype = 2, colour = "#999999", linewidth = .2) + geom_vline(xintercept = 0, colour = "#DDDDDD", linewidth = .2) +
    geom_point(data = v[cls == "bg" & lab == FALSE], colour = NS, size = .5, stroke = 0) +
    geom_point(data = v[cls == "bg" & lab == TRUE], shape = 21, fill = "white", colour = "#9A9A9A", size = .9, stroke = .22) +
    geom_point(data = v[cls %in% c("nom_pos", "nom_neg") & lab == FALSE], aes(fill = cls), shape = 21, colour = "white", size = 1.15, stroke = .2) +
    geom_point(data = v[cls %in% c("rob_pos", "rob_neg") & lab == FALSE], aes(fill = cls), shape = 21, colour = INK, size = 1.35, stroke = .25) +
    geom_point(data = v[cls != "bg" & lab == TRUE], aes(colour = cls), shape = 21, fill = "white", size = 1.35, stroke = .5) +
    lay[["txt"]] +
    scale_fill_manual(values = FILL, guide = "none") + scale_colour_manual(values = FILL, guide = "none") +
    scale_x_continuous(transform = symlog, breaks = br, labels = function(z) sub("-", "−", format(z, trim = TRUE, big.mark = "")), limits = XL, expand = expansion(mult = 0)) +
    scale_y_continuous(limits = YL, expand = expansion(mult = 0)) +
    labs(x = "Identity shift after zeroing (×10⁻⁵, symlog)", y = "−log10 q") + th + theme(plot.margin = margin(3, .4, .6, .6, "mm"))
  pm <- panel_mm(base_g(), PW, HP); xt <- sym_t(XL)
  v[, `:=`(px = (sym_t(x) - xt[1]) / diff(xt) * pm[["w"]], py = (y - YL[1]) / diff(YL) * pm[["h"]])]
  rad <- fifelse(v$cls == "bg", fifelse(v$lab, .42, .26), fifelse(v$cls %like% "rob", .62, .55))
  hq <- line_obs(0, -log10(.05) / diff(YL) * pm[["h"]], pm[["w"]], -log10(.05) / diff(YL) * pm[["h"]])
  vz <- line_obs((0 - xt[1]) / diff(xt) * pm[["w"]], 0, (0 - xt[1]) / diff(xt) * pm[["w"]], pm[["h"]])
  L <- v[gene %in% labd$gene]
  if (nrow(L) > 0) {
    x0mm <- (0 - xt[1]) / diff(xt) * pm[["w"]]
    one_side <- function(Ls, xl) { if (!nrow(Ls)) return(NULL); wd <- txt_w_mm(Ls$gene, 5.0, italic = TRUE) + .3
      ps <- place_safe(Ls$px, Ls$py, wd, rep(1.95, nrow(Ls)), c(v$px, hq$x, vz$x), c(v$py, hq$y, vz$y), c(rad, hq$r, vz$r),
                       xl, c(0, pm[["h"]]), pri = abs(Ls$x), droppable = rep(TRUE, nrow(Ls)), npts = nrow(v),
                       dists = c(0, 1.2, 2.6, 4.4, 6.5, 9, 12, 15, 18), cross_w = .8, ang_step = 22.5)
      if (!length(ps$keep)) return(NULL); o <- Ls[ps$keep]; o[, `:=`(cx = ps$pl$cx, cy = ps$pl$cy, ld = ps$pl$dist, wd = wd[ps$keep])]
      o[cx - wd / 2 >= xl[1] - 0.05 & cx + wd / 2 <= xl[2] + 0.05] }       # a name that found no place on its side is not written
    L <- rbind(one_side(L[x < 0], c(0, x0mm - 0.5)), one_side(L[x > 0], c(x0mm + 0.5, pm[["w"]])))
    if (is.null(L)) L <- v[0]
    labd <- labd[gene %in% L$gene]
  }
  if (nrow(L) > 0) {
    L[, `:=`(lx_d = sym_i(xt[1] + cx / pm[["w"]] * diff(xt)), ly_d = YL[1] + cy / pm[["h"]] * diff(YL))]
    pg <- base_g(list(seg = geom_segment(data = L[ld > .9], aes(x = x, y = y, xend = lx_d, yend = ly_d), linewidth = .14, colour = "#555555"),
                      txt = geom_label(data = L, aes(x = lx_d, y = ly_d, label = gene), family = "Arial", fontface = "italic", size = 5.0 / .pt, colour = INK,
                                       fill = "white", linewidth = 0, label.r = unit(0, "lines"), label.padding = unit(.12, "mm"))))
  } else pg <- base_g()                                                     # no robust gene in the largest subgroup: nothing to label
  if (length(VR$g$n_screened)) stopifnot(nrow(v) == VR$g$n_screened, n_nom == VR$g$n_nominees, n_rob == VR$g$n_robust)
  stopifnot(nrow(v) == meta$s7$n_screened, n_rob == meta$s7$n_robust)
  key_col <- function(K, x) { y <- KEYH - 0.3 - 1.25; for (e in K) { ln <- strsplit(e$t, "\n", fixed = TRUE)[[1]]; e$f(x, y); for (q in seq_along(ln)) key_text(ln[q], x + e$dx, y - (q - 1) * 2.0, 5.0); y <- y - 2.5 - (length(ln) - 1) * 2.0 } }
  draw_g <- function() { grid.newpage()
    pushViewport(viewport(x = 0, y = 1, width = 1, height = HP / H, just = c("left", "top"))); print(pg, newpage = FALSE); popViewport()
    key_col(K1, KX[1]); key_col(K2, KX[2]) }
  wt(v[cls != "bg" | lab == TRUE, .(gene, effect_x1e5 = x, minus_log10_q = y, class = cls, label_gene = lab, named_in_the_panel = gene %in% labd$gene)], tname("volcano", "points"))
  PROV$volcano <- prov("slot volcano")
  save_r_panel(draw_g, stem("volcano"), W, H, OUT, legend_boxes_mm = list(c(KX[1] - .2, H - KEYH, KX[2] + kcw(K2) + .2, H - .2)), provenance = PROV$volcano)
  LOG$volcano <- list(n_screened = nrow(v), n_nominees = n_nom, n_robust = n_rob, labelled = labd$gene, would = would[lab == TRUE]$gene)
})

# ======================================================================================================================= replication
if ("replication" %in% only) panel("replication", {
  W <- PWd[["replication"]]; H <- PHt[["replication"]]
  v <- fread(file.path(D, "s7_volcano.tsv")); q <- v[screenable == 1 & rep_n_donors >= 2 & is.finite(rep_effect)]
  q[, `:=`(x = effect * 1e4, y = rep_effect * 1e4)]; lim <- stats::quantile(abs(c(q$x, q$y)), 0.995, names = FALSE) * 1.05; rho <- stats::cor(q$x, q$y, method = "spearman")
  stopifnot(nrow(q) == VP$h$n_genes, abs(lim - VP$h$clip_x1e4) < 1e-6, abs(rho - VP$h$spearman) < 1e-9)
  q[, `:=`(cx = pmin(pmax(x, -lim), lim), cy = pmin(pmax(y, -lim), lim))]; bwd <- 2 * lim / 28
  hexl <- function() geom_hex(aes(fill = after_stat(count), colour = after_stat(count)), binwidth = c(bwd, bwd), linewidth = lwp(0.25))
  hx <- as.data.table(ggplot_build(ggplot(q, aes(cx, cy)) + hexl())$data[[1]])[, .(x, y, count)]; cmax <- max(hx$count); brk <- c(1, 10, 100, 1000); brk <- brk[brk <= cmax]
  # the two numbers stand in the corner that holds no hexagon (top left, else bottom right)
  note <- sprintf("ρ = %.2f\n%s genes", rho, fmt(nrow(q)))
  tl_n <- hx[x < -lim + 0.45 * 2 * lim & y > lim - 0.16 * 2 * lim, .N]; br_n <- hx[x > lim - 0.45 * 2 * lim & y < -lim + 0.16 * 2 * lim, .N]
  top_left <- tl_n <= br_n; stopifnot(min(tl_n, br_n) == 0)
  ph <- ggplot(q, aes(cx, cy)) + geom_hline(yintercept = 0, colour = "#BDBDBD", linewidth = lwp(0.3)) + geom_vline(xintercept = 0, colour = "#BDBDBD", linewidth = lwp(0.3)) + hexl() +
    annotate("segment", x = -lim, y = -lim, xend = lim, yend = lim, colour = "#8C8C8C", linewidth = lwp(0.35), linetype = "dashed") +
    annotate("text", x = if (top_left) -lim * 0.95 else lim * 0.95, y = if (top_left) lim * 0.96 else -lim * 0.96, label = note, hjust = if (top_left) 0 else 1, vjust = if (top_left) 1 else 0, family = "Arial", size = A5, colour = "#222222", lineheight = 1.1) +
    scale_fill_gradientn(colours = EXPR, transform = "log10", limits = c(1, cmax), breaks = brk, labels = fmt, name = "Genes", aesthetics = c("fill", "colour"),
                         guide = guide_colourbar(barheight = unit(12, "mm"), barwidth = unit(1.3, "mm"))) +
    scale_x_continuous(labels = ticks) + scale_y_continuous(labels = ticks) +
    coord_fixed(ratio = 1, xlim = c(-lim, lim), ylim = c(-lim, lim), expand = FALSE) +
    labs(x = "Zeroing effect, discovery group (×10⁻⁴)", y = "Calibration group (×10⁻⁴)") + th +
    theme(legend.position = "right", legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(0, 0, 0, -1.5, "mm"), plot.margin = margin(3.2, .6, .6, .6, "mm"))
  wt(hx[order(-count), .(hexagon_centre_x_x1e4 = round(x, 4), hexagon_centre_y_x1e4 = round(y, 4), genes = count)], tname("replication", "hexagons"))
  PROV$replication <- prov("slot replication")
  save_r_panel(ph, stem("replication"), W, H, OUT, provenance = PROV$replication)
  LOG$replication <- list(n = nrow(q), rho = rho, lim = lim, cmax = cmax, note_top_left = top_left)
})

if ("dose" %in% only) panel("dose", {
  W <- PWd[["dose"]]; H <- PHt[["dose"]]
  dz <- fread(file.path(D, "s9_dose.tsv")); stopifnot(nrow(dz) >= 2)
  if (length(VR$i$genes)) stopifnot(identical(dz$gene, unlist(VR$i$genes)))
  sat <- fread(file.path(MD, "dose_saturation.tsv")); stopifnot(identical(sat$gene, dz$gene), identical(as.integer(sat$unit_code), as.integer(dz$unit_code)))
  dz[, `:=`(m2_ok = lgl(sat$minus2_usable), p2_ok = lgl(sat$plus2_usable), top_share = sat$share_plus2_not_applied_bin_50 + sat$share_plus2_gives_input_51_bin_49, low_share = sat$share_minus2_not_applied_bins_1_2)]
  stopifnot(!anyNA(dz$m2_ok), !anyNA(dz$p2_ok), all(dz$m2_ok), identical(dz$p2_ok, dz$top_share <= 0.5))
  long <- rbind(dz[, .(gene, level = -2, y = minus2_within_binexcess * 1e4, effect)], dz[, .(gene, level = 0, y = 0, effect)],
                dz[p2_ok == TRUE, .(gene, level = 2, y = plus2_within_binexcess * 1e4, effect)])
  long[, dirn := ifelse(effect > 0, "pos", "neg")]
  ends <- long[level == -2][order(-y)]; ndrop <- sum(!dz$p2_ok)
  pm0 <- function(p) panel_mm(p, W, H); XLD <- c(-4.6, 2.3)                                            # left limit: room for the gene names, set below from their width
  base_i <- function(lab = NULL) ggplot(long, aes(level, y, group = gene, colour = dirn)) +
    annotate("segment", x = -2.15, xend = 2.3, y = 0, yend = 0, colour = "#AAAAAA", linetype = 2, linewidth = .14) +   # starts after the gene names
    geom_vline(xintercept = 0, colour = "#D7D7D7", linewidth = .13) +
    geom_line(linewidth = .35) + geom_point(data = long[level != 0], size = 1.1) +
    geom_point(data = long[level == 0][1], shape = 21, fill = "white", colour = "#666666", size = 1.3, stroke = .35, inherit.aes = FALSE, aes(level, y)) +
    lab +
    scale_colour_manual(values = c(pos = UPC, neg = DNC), guide = "none") +
    scale_x_continuous(breaks = c(-2, 0, 2), labels = c("−2", "0", "+2"), limits = XLD, expand = expansion(mult = 0)) +
    scale_y_continuous(labels = function(z) sub("-", "−", format(z, trim = TRUE))) +
    labs(x = "Input change (bins)", y = "Identity readout change (×10⁻⁴)", caption = if (ndrop > 0) "No point at +2: the gene is in the top two input bins\nin more than half of the cells that carry it" else NULL) + th +
    theme(plot.caption = element_text(size = 5.0, hjust = 0, colour = "#444444", lineheight = 0.95, margin = margin(0.4, 0, 0, 0, "mm")))
  pm <- pm0(base_i()); tW <- max(txt_w_mm(ends$gene, 5.0, italic = TRUE)) + 0.7
  XLD[1] <- -(2.3 * tW + 2.55 * pm[["w"]]) / (pm[["w"]] - tW); stopifnot(is.finite(XLD[1]), XLD[1] < -2.6, XLD[1] > -9); pm <- pm0(base_i())      # the names (right-aligned at -2.55) reach exactly to the axis
  yr <- ggplot_build(base_i())$layout$panel_params[[1]]$y.range
  ymm <- function(v) (v - yr[1]) / diff(yr) * pm[["h"]]
  tgt <- ymm(ends$y); o <- order(-tgt); y_ <- tgt[o]
  for (k in seq_along(y_)[-1]) y_[k] <- min(y_[k], y_[k - 1] - 2.0)
  if (min(y_) < 1) y_ <- y_ + (1 - min(y_))
  ly <- numeric(length(tgt)); ly[o] <- y_
  ends[, ly := yr[1] + ly / pm[["h"]] * diff(yr)]
  pi_ <- base_i(list(geom_segment(data = ends, aes(x = -2.08, xend = -2.45, y = y, yend = ly, colour = dirn), linewidth = .13, inherit.aes = FALSE),
                     geom_text(data = ends, aes(x = -2.55, y = ly, label = gene, colour = dirn), hjust = 1, size = 5.0 / .pt, family = "Arial", fontface = "italic", inherit.aes = FALSE)))
  wt(dz[, .(gene, zeroing_effect = effect, minus_two_bins_x1e4 = minus2_within_binexcess * 1e4, plus_two_bins_x1e4 = plus2_within_binexcess * 1e4, plus_two_drawn = p2_ok,
            share_of_cells_in_the_top_two_bins = top_share, share_of_cells_in_bins_1_and_2 = low_share, cells_counted = sat$cells_that_carry_the_gene)], tname("dose", "genes"))
  PROV$dose <- prov("slot dose")
  save_r_panel(pi_, stem("dose"), W, H, OUT, provenance = PROV$dose)
  LOG$dose <- list(genes = dz$gene, plus_two_not_drawn = dz[p2_ok == FALSE]$gene)
})

if ("age" %in% only) panel("age", {
  W <- PWd[["age"]]; H <- PHt[["age"]]
  de <- fread(file.path(D, "s10_age.tsv")); de[, lab := lgl(is_label_gene)]; de[, row := seq_len(.N)]
  sig <- de[`adj.P.Val` < 0.05]; pool <- if (nrow(sig) >= 8) sig else de
  pick <- pool[order(`adj.P.Val`, row)][seq_len(min(16, .N))][order(logFC, row)]                 # the 16 entries with the smallest q (q < 0.05 when there are at least 8), sorted by coefficient
  stopifnot(nrow(de) == VP$j$n_tested, nrow(sig) == VP$j$n_q05, identical(pick$gene, unlist(VP$j$shown)))
  n <- nrow(pick); pick[, prog := as.character(programme)][is.na(prog), prog := ""][prog == "Cytoplasmic translation", prog := "Translation"][prog == "Oxidative phosphorylation", prog := "OXPHOS"]
  PC <- c(Translation = EXPR[4], OXPHOS = SCORE[3], Other = "#9AA3AB"); pick[, pg := factor(ifelse(prog %in% names(PC), prog, "Other"), names(PC))]
  pick[, gl := factor(ifelse(lab, paste0(gene, "†"), gene), levels = ifelse(lab, paste0(gene, "†"), gene))]; keyed <- any(pick$pg != "Other")
  pick[, gi := seq_len(.N)]; vv <- pick$logFC * 100; NMM <- max(txt_w_mm(as.character(pick$gl), 5.0, italic = TRUE)) + 1.0
  base_j <- function(xl, lay = NULL) ggplot(pick, aes(x = logFC * 100, y = gi)) + geom_col(aes(fill = pg), width = 0.68, orientation = "y") + geom_vline(xintercept = 0, colour = "#555555", linewidth = lwp(0.3)) + lay +
    scale_fill_manual(values = PC, name = NULL, guide = if (keyed) "legend" else "none") + scale_y_continuous(breaks = NULL, expand = expansion(add = 0.35)) + scale_x_continuous(labels = ticks, limits = xl, expand = c(0, 0)) +
    labs(x = "Age coefficient (log2 CPM per 100 years)", y = NULL, caption = if (any(pick$lab)) "† Label gene" else NULL) + th +
    theme(axis.line.y = element_blank(), legend.position = "bottom", legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(0.5, "mm"),
          legend.key.size = unit(2.1, "mm"), plot.caption = element_text(size = 5.0, hjust = 0, colour = "#444444", margin = margin(0.3, 0, 0, 0, "mm")), plot.margin = margin(3.2, 1.6, .6, 1.2, "mm"))
  UJ <- max(vv, 0) * 1.03; DJ <- max(-vv, 0) * 1.03; pwj <- plot_area_mm(base_j(c(-DJ, UJ) + c(-1e-9, 1e-9)), W, H)[["w"]]
  aj <- if (any(vv < 0)) NMM else 0; bj <- if (any(vv > 0)) NMM else 0; stopifnot(aj + bj < pwj - 4)     # aj: room right of the line for the names of the falling genes; bj: left of it for the names of the rising genes (mm)
  kj <- (UJ + DJ) / pwj; for (it in 1:300) kj <- (max(UJ, aj * kj) + max(DJ, bj * kj)) / pwj              # data units per mm when both the bars and the names fit
  XLJ <- c(-max(DJ, bj * kj), max(UJ, aj * kj)); g0 <- 0.7 * kj
  pj <- base_j(XLJ, geom_text(aes(x = ifelse(logFC > 0, -g0, g0), label = gl, hjust = ifelse(logFC > 0, 1, 0)), vjust = 0.5, family = "Arial", fontface = "italic", size = 5.0 / .pt, colour = "#222222"))
  wt(pick[order(-seq_len(.N)), .(gene, class = majorclass, coefficient_log2cpm_per_100_years = logFC * 100, q = `adj.P.Val`, programme = fifelse(prog == "", "other", prog), label_gene = lab)], tname("age", "genes"))
  PROV$age <- prov("slot age")
  save_r_panel(pj, stem("age"), W, H, OUT, provenance = PROV$age)
  LOG$age <- list(shown = pick$gene)
})

if ("region" %in% only) panel("region", {
  W <- PWd[["region"]]; H <- PHt[["region"]]
  r <- fread(file.path(D, "s11_region_units.tsv"))
  r <- r[is.finite(estimate)]
  if (nrow(r) > 20) {                                   # row height for 5-pt labels: class rows of every programme + subgroup rows of the programme with the smallest class q
    pbest <- r[level == "class"][order(q_BH_sheet)]$programme[1]
    r <- r[level == "class" | programme == pbest]
  }
  r[, prog := ax_short(programme)]
  full <- paste0(r$prog, ": ", ifelse(r$level == "class", "all", ulab(r$unit))); FULLN <- max(txt_w_mm(full, 5.0)) <= 0.5 * W
  r[, rowlab := if (FULLN) full else ifelse(level == "class", paste0(prog, ": all"), ulab(unit))]
  progs <- unique(r$prog)
  r[, ordp := match(prog, progs)]; r[, ordu := ifelse(level == "class", 0L, match(unit, units$label))]
  setorder(r, ordp, ordu); r[, row := rev(seq_len(.N))]
  r[, colr := ifelse(level == "class", INK, UC[unit])]; stopifnot(!anyNA(r$colr))
  r[, sig := is.finite(q_BH_sheet) & q_BH_sheet < .05]
  xr <- range(c(r$ci_low, r$ci_high, 0)); xr <- xr + c(-.05, .05) * diff(xr)
  pk <- ggplot(r) +
    geom_vline(xintercept = 0, linetype = "22", colour = "#A5A5A5", linewidth = .14) +
    geom_segment(aes(x = ci_low, xend = ci_high, y = row, yend = row, colour = I(colr)), linewidth = .45) +
    geom_point(aes(x = estimate, y = row, colour = I(colr), shape = sig), size = 1.3) +
    scale_shape_manual(values = c(`TRUE` = 18, `FALSE` = 16), labels = c(`TRUE` = "q < 0.05", `FALSE` = "q ≥ 0.05"), name = NULL) +   # no open symbols (reserved for label genes)
    scale_y_continuous(breaks = r$row, labels = r$rowlab, expand = expansion(add = .7)) +
    scale_x_continuous(limits = xr, labels = function(z) sub("-", "−", format(z, trim = TRUE))) +
    labs(x = "Macula − periphery, programme\nexpression score (log2 CPM)", y = NULL) + th +
    theme(axis.text.y = element_text(size = 5.0), axis.line.y = element_blank(), axis.ticks.y = element_blank(),
          axis.title.x = element_text(size = 5.2, lineheight = 1.0), legend.position = "bottom", legend.margin = margin(0, 0, 0, 0),
          legend.box.margin = margin(-1.2, 0, 0, 0, "mm"), legend.key.size = unit(2.0, "mm"), plot.margin = margin(3.2, 2.6, .6, .6, "mm"))   # right room: last tick label
  wt(r[order(-row), .(row = rowlab, programme = prog, level, n_donor, estimate, ci_low, ci_high, q = q_BH_sheet)], tname("region", "rows"))
  PROV$region <- prov("slot region")
  save_r_panel(pk, stem("region"), W, H, OUT, provenance = PROV$region)
  LOG$region <- list(rows = nrow(r), sig = r[sig == TRUE]$rowlab)
})

if ("typecontrast" %in% only) panel("typecontrast", {
  W <- PWd[["typecontrast"]]; H <- PHt[["typecontrast"]]
  r <- fread(file.path(D, "s11_typecmp.tsv")); r <- r[is.finite(estimate)]
  stopifnot(nrow(r) >= 1)
  r[, prog := ax_short(programme)]; setorder(r, -estimate); r[, row := rev(seq_len(.N))]
  r[, sig := is.finite(q_BH) & q_BH < .05]
  xr <- range(c(r$ci_low, r$ci_high, 0)); xr <- xr + c(-.05, .05) * diff(xr)
  pk <- ggplot(r) +
    geom_vline(xintercept = 0, linetype = "22", colour = "#A5A5A5", linewidth = .14) +
    geom_segment(aes(x = ci_low, xend = ci_high, y = row, yend = row), colour = INK, linewidth = .45) +
    geom_point(aes(x = estimate, y = row, shape = sig), colour = INK, size = 1.3) +
    scale_shape_manual(values = c(`TRUE` = 18, `FALSE` = 16), labels = c(`TRUE` = "q < 0.05", `FALSE` = "q ≥ 0.05"), name = NULL) +
    scale_y_continuous(breaks = r$row, labels = r$prog, expand = expansion(add = .7)) +
    scale_x_continuous(limits = xr, labels = function(z) sub("-", "−", format(z, trim = TRUE))) +
    labs(x = sprintf("%s, programme\nexpression score (log2 CPM)", cap1(r$contrast[1])), y = NULL) + th +
    theme(axis.text.y = element_text(size = 5.0), axis.line.y = element_blank(), axis.ticks.y = element_blank(),
          axis.title.x = element_text(size = 5.2, lineheight = 1.0), legend.position = "bottom", legend.margin = margin(0, 0, 0, 0),
          legend.box.margin = margin(-1.2, 0, 0, 0, "mm"), legend.key.size = unit(2.0, "mm"), plot.margin = margin(3.2, 2.6, .6, .6, "mm"))   # right room: last tick label
  wt(r[order(-row), .(programme = prog, contrast, n_donor, estimate, ci_low, ci_high, q = q_BH)], tname("typecontrast", "rows"))
  PROV$typecontrast <- prov("slot typecontrast")
  save_r_panel(pk, stem("typecontrast"), W, H, OUT, provenance = PROV$typecontrast)
  LOG$typecontrast <- list(rows = nrow(r), contrast = r$contrast[1])
})

if ("network" %in% only) panel("network", {
  W <- PWd[["network"]]; H <- PHt[["network"]]
  v2 <- fromJSON(rel_path(file.path(RELIN, "network_panel_revision/data/prep_l_v2_summary.json")), simplifyVector = FALSE)$summary[[LIN]]; stopifnot(!is.null(v2))
  DL <- if (isTRUE(v2$changes)) file.path(NETWORKS, LIN) else D
  nodes <- fread(file.path(DL, "s12_nodes.tsv")); edges <- fread(file.path(DL, "s12_edges.tsv"))
  nodes[, `:=`(lab = lgl(is_label_gene), hub = lgl(hub))]
  stopifnot(nrow(nodes) == v2$v2_nodes_edges[[1]], nrow(edges) == v2$v2_nodes_edges[[2]], setequal(nodes[hub == TRUE]$gene, unlist(v2$v2_hubs)), setequal(nodes[lab == TRUE]$gene, unlist(v2$v2_label_gene_nodes)))
  g <- graph_from_data_frame(edges[, .(source, target, correlation)], directed = FALSE, vertices = nodes[, .(gene)])
  set.seed(20261205); LY <- layout_with_fr(g, niter = 3000, grid = "nogrid"); LY <- scale(LY, center = TRUE, scale = FALSE)
  LY <- (LY %*% prcomp(LY, center = FALSE)$rotation)
  cmp <- igraph::components(g)$membership; n_cmp <- max(cmp)
  if (n_cmp > 1) { sp <- 0.12 * max(diff(range(LY[, 1])), diff(range(LY[, 2]))); ordc <- order(-tabulate(cmp, n_cmp)); stands <- cmp == ordc[1]
    for (k in ordc[-1]) { q <- LY[cmp == k, , drop = FALSE]; cq <- colMeans(q); rq <- max(sqrt(rowSums(sweep(q, 2, cq)^2))); Pn <- LY[stands, , drop = FALSE]; pad <- rq + sp
      Gs <- as.matrix(expand.grid(seq(min(Pn[, 1]) - pad, max(Pn[, 1]) + pad, length.out = 80), seq(min(Pn[, 2]) - pad, max(Pn[, 2]) + pad, length.out = 80)))
      dmin <- sqrt(apply((outer(Gs[, 1], Pn[, 1], `-`))^2 + (outer(Gs[, 2], Pn[, 2], `-`))^2, 1, min)); okp <- dmin >= pad; cP <- c(mean(range(Pn[, 1])), mean(range(Pn[, 2])))
      bst <- if (any(okp)) which(okp)[which.min((Gs[okp, 1] - cP[1])^2 + (Gs[okp, 2] - cP[2])^2)] else which.max(dmin)
      LY[cmp == k, ] <- sweep(q, 2, Gs[bst, ] - cq, `+`); stands <- stands | cmp == k }
    LY <- scale(LY, center = TRUE, scale = FALSE) }
  KN <- list()
  if (any(nodes$effect > 0)) KN[[length(KN) + 1]] <- list(t = "Effect +", f = function(x, y) key_pt(x + .8, y, UPC, "#555555", 1.5, .4))
  if (any(nodes$effect < 0)) KN[[length(KN) + 1]] <- list(t = "Effect −", f = function(x, y) key_pt(x + .8, y, DNC, "#555555", 1.5, .4))
  if (any(nodes$hub)) KN[[length(KN) + 1]] <- list(t = "Hub", f = function(x, y) key_pt(x + .8, y, "#BBBBBB", "#555555", 2.0, .4))
  if (any(edges$correlation > 0)) KN[[length(KN) + 1]] <- list(t = "r > 0", f = function(x, y) grid.lines(unit(c(x, x + 1.6), "mm"), unit(c(y, y), "mm"), gp = gpar(col = "#B9B9B9", lwd = .8)))
  if (any(edges$correlation < 0)) KN[[length(KN) + 1]] <- list(t = "r < 0", f = function(x, y) grid.lines(unit(c(x, x + 1.6), "mm"), unit(c(y, y), "mm"), gp = gpar(col = "#B9B9B9", lwd = .8, lty = "22")))
  if (any(nodes$lab)) KN[[length(KN) + 1]] <- list(t = "Label gene of a state sentence", f = function(x, y) key_pt(x + .8, y, "white", "#666666", 1.5, .8))
  kcols <- function(nr) { cc <- (seq_along(KN) - 1) %/% nr + 1; w <- vapply(split(vapply(KN, function(e) txt_w_mm(e$t, 5.0), 0), cc), max, 0) + 2.1; list(cc = cc, w = w, x = 2.0 + c(0, cumsum(w + 3.0))[seq_along(w)], end = 2.0 + sum(w) + 3.0 * (length(w) - 1)) }
  KNR <- 2; KC <- kcols(KNR); if (KC$end > W - 0.6) { KNR <- 3; KC <- kcols(KNR) }; stopifnot(KC$end <= W - 0.6)
  KEYH <- KNR * 2.4 + 1.0; HP <- H - KEYH; PW <- W
  nodes[, `:=`(size = ifelse(hub, 2.0, 1.4), dirn = ifelse(effect > 0, "pos", "neg"))]
  nodes[, `:=`(x = 0, y = 0)]; e2 <- data.table(x = 0, y = 0, xend = 0, yend = 0, correlation = c(1, -1)); XLK <- c(0, 1); YLK <- c(0, 1)
  base_l <- function(lay = list()) ggplot() +
    geom_segment(data = e2[correlation > 0], aes(x = x, y = y, xend = xend, yend = yend), colour = "#B9B9B9", linewidth = .2) +
    geom_segment(data = e2[correlation < 0], aes(x = x, y = y, xend = xend, yend = yend), colour = "#B9B9B9", linewidth = .2, linetype = "22") +
    lay[["seg"]] +
    geom_point(data = nodes[lab == FALSE], aes(x, y, fill = dirn, size = size), shape = 21, colour = "#555555", stroke = .3) +
    geom_point(data = nodes[lab == TRUE], aes(x, y, colour = dirn, size = size), shape = 21, fill = "white", stroke = .6) +
    lay[["txt"]] +
    scale_fill_manual(values = c(pos = UPC, neg = DNC), guide = "none") + scale_colour_manual(values = c(pos = UPC, neg = DNC), guide = "none") + scale_size_identity() +
    coord_cartesian(xlim = XLK, ylim = YLK, expand = FALSE, clip = "off") + theme_void(base_family = "Arial") + theme(plot.margin = margin(3, .3, .4, .4, "mm"))
  pm <- panel_mm(base_l(), PW, HP); MG <- 2.0
  vi <- match(nodes$gene, V(g)$name)
  px <- MG + (LY[vi, 1] - min(LY[, 1])) / diff(range(LY[, 1])) * (pm[["w"]] - 2 * MG)
  py <- MG + (LY[vi, 2] - min(LY[, 2])) / diff(range(LY[, 2])) * (pm[["h"]] - 2 * MG)
  rr <- ifelse(nodes$hub, .8, .58)
  for (it in 1:800) { moved <- FALSE
    for (a in 1:(nrow(nodes) - 1)) for (b in (a + 1):nrow(nodes)) { dx <- px[b] - px[a]; dy <- py[b] - py[a]; d <- sqrt(dx^2 + dy^2); need <- rr[a] + rr[b] + 1.2
      if (d < need) { if (d < 1e-9) { dx <- 1; dy <- 0; d <- 1 }; sh <- (need - d) / 2 + 1e-3
        px[a] <- px[a] - dx / d * sh; py[a] <- py[a] - dy / d * sh; px[b] <- px[b] + dx / d * sh; py[b] <- py[b] + dy / d * sh; moved <- TRUE } }
    px <- pmin(pmax(px, MG * .6), pm[["w"]] - MG * .6); py <- pmin(pmax(py, MG * .6), pm[["h"]] - MG * .6); if (!moved) break }
  nodes[, `:=`(x = px, y = py, px = px, py = py)]; XLK <- c(0, pm[["w"]]); YLK <- c(0, pm[["h"]])
  e2 <- merge(edges, nodes[, .(source = gene, x, y)], by = "source"); e2 <- merge(e2, nodes[, .(target = gene, xend = x, yend = y)], by = "target")
  eo <- rbindlist(lapply(seq_len(nrow(e2)), function(j) line_obs(e2$x[j], e2$y[j], e2$xend[j], e2$yend[j], step = .4, r = .22)))
  L <- nodes[lab == FALSE]
  wl <- mapply(function(s, b) txt_w_mm(s, 5.0, italic = TRUE, bold = b), L$gene, L$hub) + .3
  ps <- place_safe(L$px, L$py, wl, rep(1.95, nrow(L)), c(nodes$px, eo$x, 1.7), c(nodes$py, eo$y, pm[["h"]] + 0.9), c(ifelse(nodes$hub, .9, .66), eo$r, 2.1), c(0, pm[["w"]]), c(0, pm[["h"]] + 2.2),
                   pri = abs(L$effect) + 1e3 * L$hub, droppable = !L$hub, npts = nrow(nodes),
                   dists = c(0, .8, 1.8, 3, 4.4, 6, 8, 10.5), cross_w = .6, amb_w = 3)
  L <- L[ps$keep]; pl <- ps$pl
  L[, `:=`(lx = pl$cx, ly = pl$cy, ld = pl$dist, face = ifelse(hub, "bold.italic", "italic"))]
  plt_ <- base_l(list(seg = geom_segment(data = L[ld > .7], aes(x = x, y = y, xend = lx, yend = ly), linewidth = .13, colour = "#777777"),
                      txt = geom_label(data = L, aes(x = lx, y = ly, label = gene, fontface = face), family = "Arial", size = 5.0 / .pt, colour = INK,
                                       fill = "white", linewidth = 0, label.r = unit(0, "lines"), label.padding = unit(.1, "mm"))))
  draw_l <- function() { grid.newpage()
    pushViewport(viewport(x = 0, y = 1, width = 1, height = HP / H, just = c("left", "top"))); print(plt_, newpage = FALSE); popViewport()
    for (k in seq_along(KN)) { x <- KC$x[KC$cc[k]]; y <- KEYH - 0.2 - 1.2 - ((k - 1) %% KNR) * 2.4; KN[[k]]$f(x, y); key_text(KN[[k]]$t, x + 2.1, y, 5.0) } }
  wt(nodes[, .(gene, degree, hub, zeroing_effect = effect, label_gene = lab, named_in_the_panel = gene %in% L$gene)], tname("network", "nodes")); wt(edges, tname("network", "edges"))
  PROV$network <- prov("slot network")
  save_r_panel(draw_l, stem("network"), W, H, OUT, legend_boxes_mm = list(c(1.8, H - KEYH, KC$end + .2, H - .2)), provenance = PROV$network)
  LOG$network <- list(n_nodes = nrow(nodes), n_edges = nrow(edges), second_version = isTRUE(v2$changes), labelled = L$gene)
})

lg <- file.path(SRC, sprintf("%s_log_%s.json", ST, paste(LET[only], collapse = ""))); dir.create(SRC, showWarnings = FALSE, recursive = TRUE); tmp <- paste0(lg, ".tmp", Sys.getpid())
jsonlite::write_json(LOG, tmp, auto_unbox = TRUE, pretty = TRUE, digits = NA, null = "null"); stopifnot(file.rename(tmp, lg))
cat("LINEAGE", LIN, ST, "DONE:", paste(names(PROV), collapse = " "), "\n")
if (any(grepl("^failed_", names(LOG)))) { cat("FAILED PANELS:", paste(sub("^failed_", "", grep("^failed_", names(LOG), value = TRUE)), collapse = " "), "\n"); quit(status = 1) }
