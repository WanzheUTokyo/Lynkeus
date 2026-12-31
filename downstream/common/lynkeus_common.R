# Shared R base of the figure scripts; every renderer sources it first.
#
#   paths                      tables are read from $LYNKEUS_SOURCE_DATA (default: source_data/ next to the figure folders) and from the data release in
#                              $LYNKEUS_DATA (default: data/); panels are written to $LYNKEUS_FIGURES (default: figures/)
#   palette                    one table of colours (common/lynkeus_palette.tsv), read through eye_set(), eye_col(), eye_labels() and eye_ramp()
#   theme_lynkeus()            ggplot2 theme of all panels: Arial, 5-7 pt, opaque colours
#   mm_canvas(), fit_map()     a drawing whose data units are millimetres, so that dots, names and leaders are placed exactly
#   print_grid()               keeps one dot per cell of the print grid
#   place_labels()             names of islands next to their island, never on a dot; leaders that do not cross other islands
#   place_point_labels()       names beside the markers of a scatter
#   save_panel()               svglite master, PNG by ragg and a sidecar with the size and the legend boxes of the panel
#   page_spec(), panel_size()  panel sizes, written only in figN/page.json and supp/pages/SuppFig_NN.json
options(device = function(...) grDevices::pdf(NULL))                                        # a grob measured before its own device is open must not leave Rplots.pdf behind

suppressPackageStartupMessages({
  library(ggplot2); library(grid); library(svglite); library(ragg); library(jsonlite); library(data.table)
})

CODE <- local({
  for (i in rev(seq_len(sys.nframe()))) { f <- sys.frame(i)$ofile; if (!is.null(f)) return(normalizePath(file.path(dirname(f), ".."))) }
  stop("lynkeus_common.R is read with source()")
})
folder <- function(variable, default) { v <- Sys.getenv(variable); if (nzchar(v)) v else default }
SOURCE_DATA <- folder("LYNKEUS_SOURCE_DATA", file.path(CODE, "source_data"))
FIGURES <- folder("LYNKEUS_FIGURES", file.path(CODE, "figures"))
REL <- folder("LYNKEUS_DATA", file.path(CODE, "data"))
src_path <- function(...) file.path(SOURCE_DATA, ...)
read_src <- function(...) {
  p <- src_path(...); if (!file.exists(p)) stop("missing source table ", p)
  if (grepl("\\.gz$", p)) fread(cmd = paste("zcat", shQuote(p))) else if (grepl("\\.json$", p)) jsonlite::fromJSON(p) else fread(p)
}
rel_path <- function(...) { p <- file.path(REL, ...); if (!file.exists(p)) stop("missing in the data release: ", p); p }

# ------------------------------------------------------------------------------------------------ palette (one table, read only here)
.eye_palette_tsv <- function() file.path(CODE, "common", "lynkeus_palette.tsv")
EYE_PALETTE <- utils::read.delim(.eye_palette_tsv(), sep = "\t", quote = "", comment.char = "",
                                 colClasses = "character", na.strings = character(0), check.names = FALSE)
stopifnot(identical(colnames(EYE_PALETTE), c("set", "key", "order", "hex", "label", "group")))
stopifnot(all(grepl("^#[0-9A-F]{6}$", EYE_PALETTE$hex)))
stopifnot(!anyDuplicated(paste(EYE_PALETTE$set, EYE_PALETTE$key, sep = "\r")))

eye_rows <- function(set) {
  d <- EYE_PALETTE[EYE_PALETTE$set == set, , drop = FALSE]
  if (!nrow(d)) stop("no colour set '", set, "' in ", .eye_palette_tsv())
  d <- d[order(as.integer(d$order)), , drop = FALSE]
  stopifnot(identical(as.integer(d$order), seq_len(nrow(d))))
  d
}
eye_set <- function(set) { d <- eye_rows(set); stats::setNames(d$hex, d$key) }            # named c(key = hex)
eye_labels <- function(set) { d <- eye_rows(set); stats::setNames(ifelse(nzchar(d$label), d$label, d$key), d$key) }
eye_groups <- function(set) { d <- eye_rows(set); stats::setNames(d$group, d$key) }
eye_ramp <- function(set) unname(eye_set(set))
EYE_RAMP_BIAS <- c(ramp_terrain = 1.5)
eye_ramp_fun <- function(set, n = 256) {
  b <- if (set %in% names(EYE_RAMP_BIAS)) EYE_RAMP_BIAS[[set]] else 1
  grDevices::colorRampPalette(eye_ramp(set), bias = b)(n)
}

eye_col <- function(set, keys) {
  pal <- eye_set(set)
  bad <- setdiff(unique(as.character(keys)), names(pal))
  if (length(bad)) stop("keys not in colour set '", set, "': ", paste(bad, collapse = ", "))
  unname(pal[as.character(keys)])
}

EYE_BROAD19_EXPECTED <- c("Rod", "Cone", "BC", "AC", "HC", "RGC", "MG", "Astrocyte", "Microglia", "RPE",
                          "CB_NPCE", "CB_PCE", "Ciliary_Muscle", "Endothelium", "Fibroblast", "Immune Cell",
                          "Melanocyte", "Pericyte", "Schwann Cell")
EYE_BROAD19_COL <- eye_set("broad19")
EYE_BROAD19_ORDER <- names(EYE_BROAD19_COL)
stopifnot(identical(EYE_BROAD19_ORDER, EYE_BROAD19_EXPECTED))
EYE_BROAD19_LABEL <- eye_labels("broad19")

EYE_BC_PATH_COL <- eye_set("bc_pathway")
EYE_BC_TYPE_COL <- eye_set("bc_type")
EYE_BC_TYPE_ORDER <- names(EYE_BC_TYPE_COL)
EYE_BC_TYPE_PATH <- eye_groups("bc_type")
stopifnot(all(EYE_BC_TYPE_PATH %in% names(EYE_BC_PATH_COL)))

EYE_REGION_COL <- eye_set("region")
EYE_AGE_COL <- eye_set("age_group")
EYE_AMD_COL <- eye_set("amd_condition")
EYE_ORGANOID_COL <- eye_set("organoid_condition")
EYE_DIRECTION_COL <- eye_set("direction")

EYE_DIV_HEX <- eye_ramp("ramp_diverging")
EYE_EXPR_HEX <- eye_ramp("ramp_expression")
EYE_SCORE_HEX <- eye_ramp("ramp_score")
EYE_TERRAIN_HEX <- eye_ramp("ramp_terrain")

eye_subgroup_colours <- function(sub_to_type, sub_order, type_col = EYE_BC_TYPE_COL, type_order = names(type_col)) {
  stopifnot(all(sub_order %in% names(sub_to_type)))
  bad <- setdiff(unique(sub_to_type[sub_order]), type_order)
  if (length(bad)) stop("subgroup types not in type_order: ", paste(bad, collapse = ", "))
  out <- character(0)
  for (t in type_order) {
    gs <- sub_order[sub_to_type[sub_order] == t]
    base <- grDevices::col2rgb(type_col[[t]])[, 1] / 255
    n <- length(gs)
    for (i in seq_along(gs)) {
      if (n == 1) { cc <- base } else {
        f <- -0.35 + 0.7 * (i - 1) / (n - 1)
        cc <- if (f < 0) base * (1 + f) else base + (1 - base) * f
      }
      out[gs[i]] <- grDevices::rgb(min(max(cc[1], 0), 1), min(max(cc[2], 0), 1), min(max(cc[3], 0), 1))
    }
  }
  out[sub_order]
}
EYE_AGE_BIN_COL <- eye_set("age_bin")

# ------------------------------------------------------------------------------------------------ text, colour, theme
INK <- "#1F1F1F"; INK2 <- "#475569"; MAP_GREY <- "#DDE2E8"
A5 <- 5 / .pt                                                              # 5 pt text in geom_text units
text_pt <- function(pt) pt / .pt
ticks <- function(v) gsub("-", "−", format(round(v, 6), trim = TRUE, drop0trailing = TRUE, scientific = FALSE), fixed = TRUE)

guide_colourbar <- function(...) ggplot2::guide_colourbar(..., display = "gradient")     # vector gradient, never a bitmap
guide_colorbar <- guide_colourbar

blend_hex <- function(hex, a = 1.0, bg = "#FFFFFF") {
  v <- grDevices::col2rgb(hex) / 255.0; b <- grDevices::col2rgb(bg) / 255.0
  a <- pmin(pmax(a, 0.0), 1.0); nr <- max(ncol(v), length(a))
  if (ncol(v) < nr) v <- v[, rep(seq_len(ncol(v)), length.out = nr), drop = FALSE]
  if (length(a) < nr) a <- rep(a, length.out = nr)
  grDevices::rgb(b[1, 1] * (1 - a) + v[1, ] * a, b[2, 1] * (1 - a) + v[2, ] * a, b[3, 1] * (1 - a) + v[3, ] * a)
}
is_dark_color <- function(hex) {
  v <- grDevices::col2rgb(hex); ifelse(0.299 * v[1, ] + 0.587 * v[2, ] + 0.114 * v[3, ] < 140, "#FFFFFF", "#111111")
}

theme_lynkeus <- function(base_size = 5.6, margin_mm = c(3.0, 0.8, 0.8, 0.8)) {           # top margin leaves room for the 8-pt panel letter
  theme_classic(base_size = base_size, base_family = "Arial") +
    theme(
      text = element_text(family = "Arial", colour = INK),
      axis.line = element_line(linewidth = 0.32, colour = "#333333"),
      axis.ticks = element_line(linewidth = 0.28, colour = "#333333"), axis.ticks.length = unit(0.85, "mm"),
      axis.text = element_text(size = 5.2, family = "Arial", colour = "#222222"),
      axis.title = element_text(size = 5.6, family = "Arial", colour = "#111111"),
      legend.title = element_text(size = 5.3, family = "Arial", face = "bold", colour = "#111111"),
      legend.text = element_text(size = 5.1, family = "Arial", colour = "#222222"),
      legend.key.size = unit(2.3, "mm"), legend.background = element_blank(),
      strip.background = element_blank(), panel.border = element_blank(),
      plot.background = element_rect(fill = "#FFFFFF", colour = NA), panel.background = element_rect(fill = "#FFFFFF", colour = NA),
      plot.margin = margin(margin_mm[1], margin_mm[2], margin_mm[3], margin_mm[4], "mm")
    )
}

fmt_sci_q <- function(q) {
  vapply(q, function(v) {
    if (!is.finite(v)) return("NA")
    if (v >= 0.01) return(sprintf("%.2g", v))
    v <- max(v, 1e-99); e <- floor(log10(v)); mm <- round(v / 10^e, 1)
    if (mm >= 10) { mm <- mm / 10; e <- e + 1 }
    sup <- c("0" = "⁰", "1" = "¹", "2" = "²", "3" = "³", "4" = "⁴", "5" = "⁵", "6" = "⁶", "7" = "⁷", "8" = "⁸", "9" = "⁹", "-" = "⁻")
    paste0(sprintf("%.1f×10", mm), paste(sup[strsplit(as.character(e), "")[[1]]], collapse = ""))
  }, "")
}

# ------------------------------------------------------------------------------------------------ millimetre canvas
mm_canvas <- function(W, H) {
  ggplot() + coord_fixed(ratio = 1, xlim = c(0, W), ylim = c(0, H), expand = FALSE, clip = "off") + theme_void(base_size = 5, base_family = "Arial") +
    theme(plot.margin = margin(0, 0, 0, 0), legend.position = "none", plot.background = element_rect(fill = "#FFFFFF", colour = NA))
}
# equal-aspect map of (x, y) into box = c(x0, y0, x1, y1) mm; returns list(fx, fy, scale in mm per unit, box actually filled)
fit_map <- function(x, y, box, q = 0) {
  rx <- if (q > 0) quantile(x, c(q, 1 - q), names = FALSE) else range(x); ry <- if (q > 0) quantile(y, c(q, 1 - q), names = FALSE) else range(y)
  s <- min((box[3] - box[1]) / diff(rx), (box[4] - box[2]) / diff(ry))
  ox <- (box[1] + box[3]) / 2 - s * mean(rx); oy <- (box[2] + box[4]) / 2 - s * mean(ry)
  list(fx = function(v) ox + s * v, fy = function(v) oy + s * v, s = s, box = c(ox + s * rx[1], oy + s * ry[1], ox + s * rx[2], oy + s * ry[2]))
}
pt_mm <- function(d) d / (0.75 * .pt * 25.4 / 72)                          # geom_point size (shape 16, stroke 0) whose drawn diameter is d mm
dots <- function(d, colour, dia) geom_point(data = d, aes(x, y), colour = colour, size = pt_mm(dia), stroke = 0, shape = 16)

# one dot per cell of a print grid; order = which dot wins a shared cell (default: seeded random)
print_grid <- function(d, cell, order_by = NULL, seed = 1218) {
  if (is.null(order_by)) { set.seed(seed); o <- sample.int(nrow(d)) } else o <- order(order_by, decreasing = TRUE)
  e <- d[o]; e[!duplicated(paste(floor(x / cell), floor(y / cell)))]
}

text_w <- function(txt, pt = 5, face = "plain") {                          # printed width in mm
  systemfonts::string_width(txt, family = "Arial", size = pt, res = 2540, weight = if (face == "bold") "bold" else "normal") / 100
}

# ---- labels.  lab: data.table(label, island); own: data.table(x, y, island) = dots in mm (print grid); all dots are obstacles.
# boxes: rectangles that must stay free (legend, axis arrows) as data.table(x0, y0, x1, y1).
# Every label sits on white, as close to its own island as possible and closer to it than to any other island.
place_labels <- function(lab, own, W, H, boxes = NULL, pt = 5, pad = 0.35, dia = 0.2, step = 0.4, leader_from = 0.9, margin = 0.6, max_d = 22, face = "plain",
                         keep_off = NULL, cross_ok = FALSE, placed0 = NULL, segs0 = NULL, clear = FALSE, on_fail = "stop", ord = NULL, max_fh = Inf, leader_clear = 0, satellite = NULL) {
  res <- 0.1; nx <- ceiling(W / res); ny <- ceiling(H / res)
  occ <- matrix(0L, nx, ny); ob <- if (is.null(keep_off)) own[, .(x, y)] else rbind(own[, .(x, y)], keep_off[, .(x, y)])
  ix <- pmin(pmax(ceiling(ob$x / res), 1), nx); iy <- pmin(pmax(ceiling(ob$y / res), 1), ny); occ[cbind(ix, iy)] <- 1L
  S <- matrix(0, nx + 1, ny + 1); S[-1, -1] <- t(apply(apply(occ, 2, cumsum), 1, cumsum))
  if (clear) {                                                               # dots per 0.1-mm cell, all islands together and island by island
    lin_own <- pmin(pmax(ceiling(own$x / res), 1), nx) + (pmin(pmax(ceiling(own$y / res), 1), ny) - 1L) * nx
    cnt <- tabulate(lin_own, nbins = nx * ny); cells <- split(lin_own, as.character(own$island))
    hits <- function(sx, sy, tx, ty, oth) {                                  # tenths of a millimetre of a leader that lie on dots of other islands (its last 0.4 mm, at its own island, is not counted)
      L <- sqrt((tx - sx)^2 + (ty - sy)^2); if (L < 0.5) return(0L); t <- seq(0, (L - 0.4) / L, length.out = max(2, ceiling((L - 0.4) / 0.1)))
      jx <- pmin(pmax(ceiling((sx + t * (tx - sx)) / res), 1), nx); jy <- pmin(pmax(ceiling((sy + t * (ty - sy)) / res), 1), ny); h <- logical(length(t))
      for (dx in -1:1) for (dy in -1:1) h <- h | oth[pmin(pmax(jx + dx, 1), nx) + (pmin(pmax(jy + dy, 1), ny) - 1L) * nx] > 0
      sum(h)
    }
  }
  hit <- function(x0, y0, x1, y1) {                                          # any dot inside the rectangle (grown by the dot radius)
    a <- pmin(pmax(floor((x0 - dia / 2) / res), 0), nx); b <- pmin(pmax(ceiling((x1 + dia / 2) / res), 0), nx)
    c <- pmin(pmax(floor((y0 - dia / 2) / res), 0), ny); d <- pmin(pmax(ceiling((y1 + dia / 2) / res), 0), ny)
    S[cbind(b + 1, d + 1)] - S[cbind(a + 1, d + 1)] - S[cbind(b + 1, c + 1)] + S[cbind(a + 1, c + 1)] > 0
  }
  rect_d <- function(x0, y0, x1, y1, P) {                                    # distance of each rectangle to its nearest point of P, and that point
    best <- rep(Inf, length(x0)); who <- integer(length(x0))
    for (k in seq_len(nrow(P))) {
      dx <- pmax(x0 - P$x[k], 0, P$x[k] - x1); dy <- pmax(y0 - P$y[k], 0, P$y[k] - y1); d <- sqrt(dx^2 + dy^2); u <- d < best; best[u] <- d[u]; who[u] <- k
    }
    list(d = best, k = who)
  }
  # anchors come from the dense part of each island, not from single cells lying between islands
  own <- copy(own); own[, `:=`(gx = floor(x), gy = floor(y))]; own[, n1 := .N, by = .(island, gx, gy)]; own[, cut := 0.3 * quantile(n1, 0.9), by = island]
  set.seed(1); thin <- own[n1 >= cut, .SD[sample(.N, min(.N, 260L))], by = island, .SDcols = c("x", "y")]
  placed <- placed0; segs <- segs0
  out <- lab[, .(label, island)]; out[, `:=`(x = NA_real_, y = NA_real_, lx = NA_real_, ly = NA_real_, tx = NA_real_, ty = NA_real_, leader = FALSE)]
  g <- as.data.table(expand.grid(x = seq(0, W, step), y = seq(0, H, step)))
  free <- vapply(seq_len(nrow(lab)), function(i) { w <- text_w(lab$label[i], pt, face) / 2 + pad; h <- pt * 25.4 / 72 * 0.46 + pad; m <- thin[island == lab$island[i], .(x = median(x), y = median(y))]
    q <- g[abs(x - m$x) < 12 & abs(y - m$y) < 12]; sum(!hit(q$x - w, q$y - h, q$x + w, q$y + h)) }, 0)
  for (i in (if (is.null(ord)) order(free) else ord)) {                      # the most crowded islands choose first, or the order given
    w <- text_w(lab$label[i], pt, face) / 2 + pad; h <- pt * 25.4 / 72 * 0.46 + pad; me <- thin[island == lab$island[i]]; other <- thin[island != lab$island[i]]
    q <- copy(g); q[, `:=`(x0 = x - w, x1 = x + w, y0 = y - h, y1 = y + h)]
    q <- q[x0 > margin & x1 < W - margin & y0 > margin & y1 < H - margin]; q <- q[!hit(x0, y0, x1, y1)]
    B <- rbind(boxes, placed); if (!is.null(B)) for (k in seq_len(nrow(B))) q <- q[x1 < B$x0[k] | x0 > B$x1[k] | y1 < B$y0[k] | y0 > B$y1[k]]
    if (!is.null(segs)) for (s in seq_len(nrow(segs))) {                     # a label must not sit on the leader of a label placed before it
      tt <- seq(0, 1, length.out = max(2, ceiling(sqrt((segs[s, 3] - segs[s, 1])^2 + (segs[s, 4] - segs[s, 2])^2) / 0.3)))
      for (j in seq_along(tt)) { px <- segs[s, 1] + tt[j] * (segs[s, 3] - segs[s, 1]); py <- segs[s, 2] + tt[j] * (segs[s, 4] - segs[s, 2]); q <- q[!(x0 - 0.3 < px & x1 + 0.3 > px & y0 - 0.3 < py & y1 + 0.3 > py)] }
    }
    if (!nrow(q)) { if (on_fail == "skip") next; stop("no free place for ", lab$label[i]) }
    d <- rect_d(q$x0, q$y0, q$x1, q$y1, me); q[, `:=`(d = d$d, k = d$k)]; q <- q[d <= max_d][order(d)][seq_len(min(.N, 2500))]
    o <- rect_d(q$x0, q$y0, q$x1, q$y1, other)$d; q[, od := o]; q[, cost := d + ifelse(o < d + 0.5, 3 + (d - o), 0) + 0.9 * pmax(0, 2.2 - o)]      # keeps clear of neighbouring islands
    cx <- median(me$x); cy <- median(me$y); q[, cost := cost + 0.04 * sqrt((x - cx)^2 + (y - cy)^2)]
    oth <- if (clear) cnt - tabulate(unlist(cells[names(cells) == as.character(lab$island[i]) | (!is.null(satellite) & startsWith(names(cells), paste0(as.character(lab$island[i]), if (is.null(satellite)) "" else satellite)))], use.names = FALSE), nbins = nx * ny) else NULL      # dots of the other islands, per 0.1-mm cell
    try_one <- function(r, strict, loose = FALSE) {                          # NULL: this place is not allowed; else the place, its anchor and its leader.  loose: the leader may cross a leader placed before (counted in xc)
      z <- q[r]; P <- me[z$k]; need <- z$d > leader_from; sx <- NA_real_; sy <- NA_real_; fh <- 0L; xc <- 0L; if (need && z$od < leader_clear) return(NULL)
      if (need) {
        sx <- min(max(P$x, z$x0), z$x1); sy <- min(max(P$y, z$y0), z$y1); t <- seq(0, 1, length.out = 60); lx <- sx + t * (P$x - sx); ly <- sy + t * (P$y - sy)
        near <- vapply(seq_along(t), function(a) min((other$x - lx[a])^2 + (other$y - ly[a])^2), 0); if (strict && min(near) < 0.35^2) return(NULL)
        if (!is.null(segs)) { xc <- sum(apply(segs, 1, function(s) { f <- function(ax, ay, bx, by, px, py) (bx - ax) * (py - ay) - (by - ay) * (px - ax)
          f(s[1], s[2], s[3], s[4], sx, sy) * f(s[1], s[2], s[3], s[4], P$x, P$y) < 0 && f(sx, sy, P$x, P$y, s[1], s[2]) * f(sx, sy, P$x, P$y, s[3], s[4]) < 0 })); if (xc > 0 && !loose) return(NULL) }
        if (!is.null(placed) && any(vapply(seq_len(nrow(placed)), function(b) any(lx > placed$x0[b] & lx < placed$x1[b] & ly > placed$y0[b] & ly < placed$y1[b]), TRUE))) return(NULL)
        if (clear) { fh <- hits(sx, sy, P$x, P$y, oth); if (strict && fh > 0) return(NULL) }
      }
      list(z = z, P = P, need = need, sx = sx, sy = sy, fh = fh, xc = xc)
    }
    pick <- NULL
    for (r in order(q$cost)) { pick <- try_one(r, TRUE); if (!is.null(pick)) break }                        # first place whose leader touches nothing else
    if (is.null(pick) && cross_ok) {
      if (!clear) { for (r in order(q$cost)) { pick <- try_one(r, FALSE); if (!is.null(pick)) break } }     # the leader may pass a neighbouring island: the nearest such place
      else for (loose in c(FALSE, TRUE)) {                                                                  # clear: the place whose leader lies least on the dots of other islands (best of the first 600 allowed places);
        if (!is.null(pick)) break                                                                           # if every leader would cross a leader placed before, the place with the fewest such crossings
        best <- Inf; k <- 0L
        for (r in order(q$cost)) { c1 <- try_one(r, FALSE, loose); if (is.null(c1) || c1$fh > max_fh) next; k <- k + 1L
          sc <- 200 * c1$xc + 5 * c1$fh + c1$z$cost; if (sc < best) { best <- sc; pick <- c1 }; if ((c1$fh == 0 && c1$xc == 0) || k >= 600L) break }
      }
    }
    if (is.null(pick)) { if (on_fail == "skip") next; stop("every place for ", lab$label[i], " needs a leader across another island") }
    if (pick$need) { segs <- rbind(segs, c(pick$sx, pick$sy, pick$P$x, pick$P$y)); out[i, `:=`(lx = pick$sx, ly = pick$sy, tx = pick$P$x, ty = pick$P$y, leader = TRUE)] }
    out[i, `:=`(x = pick$z$x, y = pick$z$y)]; placed <- rbind(placed, data.table(x0 = pick$z$x0, y0 = pick$z$y0, x1 = pick$z$x1, y1 = pick$z$y1))
  }
  data.table::setattr(out, "placed", placed); data.table::setattr(out, "segs", segs)   # for a later call that goes on from here (placed0, segs0)
  out
}
label_layers <- function(pl, colour = INK2, pt = 5, face = "plain", lead = "#94A3B8") {
  l <- pl[leader == TRUE]
  list(if (nrow(l)) geom_segment(data = l, aes(x = lx, y = ly, xend = tx, yend = ty), colour = lead, linewidth = 0.2),
       geom_text(data = pl, aes(x, y, label = label), colour = colour, family = "Arial", fontface = face, size = text_pt(pt), vjust = 0.5, hjust = 0.5))
}
island_labels <- function(x, y, cell = 0.45) {                              # a number per connected patch (cells of 'cell' mm, eight neighbours), one value per point
  ix <- floor(x / cell); iy <- floor(y / cell); ix <- as.integer(ix - min(ix) + 2L); iy <- as.integer(iy - min(iy) + 2L); nx <- max(ix) + 1L; ny <- max(iy) + 1L
  occ <- matrix(FALSE, nx, ny); occ[cbind(ix, iy)] <- TRUE; lab <- matrix(0L, nx, ny); lab[occ] <- seq_len(sum(occ))
  repeat {
    new <- lab
    for (dx in -1:1) for (dy in -1:1) if (dx != 0L || dy != 0L) { sh <- matrix(0L, nx, ny); xs <- max(1L, 1L + dx):min(nx, nx + dx); ys <- max(1L, 1L + dy):min(ny, ny + dy); sh[xs, ys] <- lab[xs - dx, ys - dy]; new <- pmax(new, sh) }
    new[!occ] <- 0L
    if (identical(new, lab)) break
    lab <- new
  }
  lab[cbind(ix, iy)]
}
largest_island <- function(x, y, cell = 0.45) { pl <- island_labels(x, y, cell); tb <- table(pl); pl == as.integer(names(tb)[which.max(tb)]) }
# ---- outlines.  in_rings: which of the points (px, py) lie inside a ring of pl (data.table x, y, group; one closed ring per group)
in_rings <- function(px, py, pl) {
  hit <- logical(length(px)); if (!nrow(pl) || !length(px)) return(hit)
  for (q in split(pl, by = "group")) {
    vx <- q$x; vy <- q$y; n <- length(vx); j <- c(n, seq_len(n - 1)); w <- which(px >= min(vx) & px <= max(vx) & py >= min(vy) & py <= max(vy) & !hit)
    if (!length(w)) next
    x <- px[w]; y <- py[w]; o <- logical(length(w))
    for (i in seq_len(n)) { c1 <- (vy[i] > y) != (vy[j[i]] > y); if (any(c1)) { xs <- (vx[j[i]] - vx[i]) * (y - vy[i]) / (vy[j[i]] - vy[i]) + vx[i]; o <- xor(o, c1 & x < xs) } }
    hit[w] <- o
  }
  hit
}
# island_outlines: outlines of the groups cl by mascarade::generateMask on all cells.  mascarade takes one smoothing width per group; in a group
# made of a large island and a small one far from it, the small island can end below the group's density cut and get no outline (Fig. 2a:
# subgroup 16 of the IMB cells).  A unit `sub` (a subgroup) with fewer than min_in of its cells inside the outline of its group is therefore
# outlined as a cluster of its own in a second call on all cells (same window, same rules); its outline keeps the name of the group (column cl).
# Returns list(mask = data.table(x, y, group, cl), share = data.table(sub, cl, own_cluster, inside)).
island_outlines <- function(x, y, cl, sub = cl, minSize = 50, min_in = 0.5, rounds = 3) {
  cl_c <- as.character(cl); sub_c <- as.character(sub); key_c <- cl_c                       # one value per cell
  share_in <- function(s, k, m) { i <- which(sub_c == s); mean(in_rings(x[i], y[i], m[m$ck == k, c("x", "y", "group"), with = FALSE])) }
  for (r in seq_len(rounds + 1)) {
    msk <- as.data.table(mascarade::generateMask(dims = cbind(x = x, y = y), clusters = key_c, minSize = minSize)); setnames(msk, 1:2, c("x", "y")); msk[, ck := as.character(cluster)]
    u <- unique(data.table(sub = sub_c, cl = cl_c, ck = key_c))
    u$inside <- vapply(seq_len(nrow(u)), function(a) share_in(u$sub[a], u$ck[a], msk), 0)
    bad <- u$sub[u$inside < min_in & u$ck != u$sub]
    if (!length(bad) || r > rounds) break
    key_c[sub_c %in% bad] <- sub_c[sub_c %in% bad]
  }
  of <- unique(u[, c("ck", "cl"), with = FALSE]); msk$cl <- of$cl[match(msk$ck, of$ck)]
  list(mask = data.table(x = msk$x, y = msk$y, group = as.character(msk$group), cl = msk$cl),
       share = data.table(sub = u$sub, cl = u$cl, own_cluster = u$ck == u$sub & u$sub != u$cl, inside = u$inside))
}
umap_arrows <- function(x = 1.6, y = 1.6, len = 5.5, names = c("UMAP1", "UMAP2"), pt = 5) {
  a <- arrow(length = unit(0.9, "mm"), type = "closed", angle = 22)
  list(annotate("segment", x = x, xend = x + len, y = y, yend = y, colour = "#333333", linewidth = 0.28, arrow = a),
       annotate("segment", x = x, xend = x, y = y, yend = y + len, colour = "#333333", linewidth = 0.28, arrow = a),
       annotate("text", x = x + len + 0.6, y = y, label = names[1], family = "Arial", size = text_pt(pt), hjust = 0, vjust = 0.5, colour = "#222222"),
       annotate("text", x = x, y = y + len + 0.6, label = names[2], family = "Arial", size = text_pt(pt), hjust = 0, vjust = 0, colour = "#222222"))
}
# horizontal or vertical colour ramp as opaque vector rectangles at (x, y) mm; steps equal to the drawn classes
ramp <- function(x, y, w, h, colours, labels, at, title = NULL, horizontal = TRUE, pt = 5, title_gap = 0.9) {
  n <- length(colours); k <- seq_len(n) - 1
  d <- if (horizontal) data.table(x0 = x + k * w / n, x1 = x + (k + 1) * w / n, y0 = y, y1 = y + h, f = colours) else data.table(x0 = x, x1 = x + w, y0 = y + k * h / n, y1 = y + (k + 1) * h / n, f = colours)
  l <- if (horizontal) data.table(x = x + at * w, y = y - 0.5, t = labels) else data.table(x = x + w + 0.6, y = y + at * h, t = labels)
  c(list(geom_rect(data = d, aes(xmin = x0, xmax = x1, ymin = y0, ymax = y1), fill = d$f, colour = d$f, linewidth = 0.05),
         annotate("rect", xmin = x, xmax = x + w, ymin = y, ymax = y + h, fill = NA, colour = "#475569", linewidth = 0.15),
         geom_text(data = l, aes(x, y, label = t), family = "Arial", size = text_pt(pt), colour = "#222222", hjust = if (horizontal) 0.5 else 0, vjust = if (horizontal) 1 else 0.5)),
    if (!is.null(title)) list(annotate("text", x = x, y = y + h + title_gap, label = title, family = "Arial", size = text_pt(pt), colour = "#111111", hjust = 0, vjust = 0)))
}

# ------------------------------------------------------------------------------------------------ save
.units_mm <- function(u, total_mm, horizontal) {
  nul <- vapply(seq_along(u), function(i) identical(grid::unitType(u[i]), "null"), TRUE)
  a <- vapply(seq_along(u), function(i) if (nul[i]) 0 else if (horizontal) convertWidth(u[i], "mm", valueOnly = TRUE) else convertHeight(u[i], "mm", valueOnly = TRUE), 0)
  if (any(nul)) { w <- vapply(which(nul), function(i) as.numeric(u[i]), 0); a[nul] <- max(total_mm - sum(a), 0) * w / sum(w) }
  a
}
.legend_boxes <- function(p, w_mm, h_mm) {
  if (!inherits(p, "ggplot")) return(list())
  g <- ggplotGrob(p); idx <- grep("^guide-box", g$layout$name); if (!length(idx)) return(list())
  xs <- c(0, cumsum(.units_mm(g$widths, w_mm, TRUE))); ys <- c(0, cumsum(.units_mm(g$heights, h_mm, FALSE))); out <- list()
  for (i in idx) {
    gb <- g$grobs[[i]]; if (inherits(gb, "zeroGrob")) next
    lw <- convertWidth(sum(gb$widths), "mm", valueOnly = TRUE); lh <- convertHeight(sum(gb$heights), "mm", valueOnly = TRUE)
    if (!is.finite(lw) || !is.finite(lh) || lw <= 0 || lh <= 0) next
    L <- g$layout[i, ]; x0 <- (xs[L$l] + xs[L$r + 1]) / 2 - lw / 2; y0 <- (ys[L$t] + ys[L$b + 1]) / 2 - lh / 2
    out[[length(out) + 1]] <- list(source = paste0("ggplot ", g$layout$name[i]), box = round(c(x0, y0, x0 + lw, y0 + lh), 3))
  }
  out
}
legend_box <- function(x0, y0, x1, y1, H) round(c(x0, H - y1, x1, H - y0), 3)

save_panel <- function(obj, name, w_mm, h_mm, legends = list(), provenance = list(), pointsize = 6, raster_allowed = NULL) {   # raster_allowed: the reason why a panel may hold an image (Fig. 2h: rendered terrains); NULL = none allowed
  fig <- sub("[a-z]+$", "", name); outdir <- file.path(FIGURES, "subpanels", fig)
  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
  draw <- if (is.function(obj)) obj else function() { if (inherits(obj, "ggplot")) print(obj) else grid::grid.draw(obj) }
  base <- file.path(outdir, name); tmp <- function(e) file.path(outdir, sprintf(".%s.%s.tmp%d", name, e, Sys.getpid()))
  f <- list(svg = tmp("svg"), png = tmp("png"), json = tmp("panel.json")); on.exit(for (x in f) if (file.exists(x)) unlink(x), add = TRUE)
  # ggplot2 drops what lies outside a scale's limits (or is NA) with a warning only; a mark or a word that is not drawn is an error here
  draw0 <- draw
  draw <- function() withCallingHandlers(draw0(), warning = function(w) {
    m <- conditionMessage(w)
    if (grepl("Removed [0-9,]+ rows? containing|outside the scale range", m)) { while (!is.null(grDevices::dev.list())) grDevices::dev.off(); stop("not everything was drawn in ", name, ": ", m, call. = FALSE) }
  })
  svglite::svglite(f$svg, width = w_mm / 25.4, height = h_mm / 25.4, pointsize = pointsize, bg = "white", fix_text_size = FALSE,
                   system_fonts = list(sans = "Arial", serif = "Arial", mono = "Arial"))
  draw(); leg <- tryCatch(.legend_boxes(obj, w_mm, h_mm), error = function(e) list()); invisible(dev.off())
  txt <- readLines(f$svg, warn = FALSE)
  txt <- gsub("font-family:\\s*['\"]?[^;'\"]+['\"]?", "font-family: \"Arial\"", txt)
  txt <- gsub("<text ", "<text font-family=\"Arial\" ", txt, fixed = TRUE)
  writeLines(txt, f$svg)
  ragg::agg_png(f$png, width = w_mm, height = h_mm, units = "mm", res = 300, background = "white"); draw(); invisible(dev.off())
  side <- list(schema = "panel.v1", kind = "r", w_mm = w_mm, h_mm = h_mm, legend_boxes_mm = c(leg, lapply(legends, function(b) list(source = "registered", box = b))),
               titles = list(), rasterized_artists = list(), raster_allowed = if (is.null(raster_allowed)) NULL else list(reason = raster_allowed), provenance = provenance,
               r = list(version = R.version.string, ggplot2 = as.character(packageVersion("ggplot2")), svglite = as.character(packageVersion("svglite"))))
  jsonlite::write_json(side, f$json, auto_unbox = TRUE, pretty = TRUE, digits = NA, null = "null")
  for (e in c("svg", "png")) stopifnot(file.rename(f[[e]], paste0(base, ".", e)))
  stopifnot(file.rename(f$json, paste0(base, ".panel.json")))
  cat(sprintf("[R panel] %s (%.1f x %.1f mm)\n", name, w_mm, h_mm)); invisible(base)
}

# ------------------------------------------------------------------------------------------------ density and expression maps
DENSITY_RAMP <- c("#DCE6EF", "#B9CFE2", "#8FB3D1", "#6493BC", "#41739F", "#2A5680", "#1C3C5E", "#10253D")    # light to dark slate (number of cells)
EXPR_RAMP <- c("#F0DDBB", "#E3BC7A", "#DC9B60", "#D67B47", "#C25C3A", "#AE3E2E", "#8C2D29", "#691D24")       # light to dark umber (expression)
RATIO_COL <- c("#244C73", "#4A7BA3", "#8FB9D6", "#CFE0EC", "#F3F2EF", "#F3D5CB", "#E59C87", "#C9594A", "#A62B2B")
SILHOUETTE <- "#EEF1F4"
kde_grid <- function(x, y, lims, h, n) { k <- MASS::kde2d(x, y, n = n, lims = lims, h = h); data.table(expand.grid(x = k$x, y = k$y), z = as.vector(k$z)) }
# mean of the cohort densities: every cohort counts the same whatever its size
cohort_density <- function(d, lims, h, n) { l <- lapply(split(d, d$cohort), function(q) kde_grid(q$x, q$y, lims, h, n)); o <- l[[1]][, .(x, y)]; o[, z := Reduce(`+`, lapply(l, `[[`, "z")) / length(l)]; o[] }
# polygons of the silhouette (one level) and of filled classes, from isoband through ggplot2::geom_contour_filled / geom_contour
silhouette_layers <- function(g, level, fill = SILHOUETTE, line = "#9AA6B4", lw = 0.18) {
  list(geom_contour_filled(data = g, aes(x, y, z = z), breaks = c(level, Inf), fill = fill), geom_contour(data = g, aes(x, y, z = z), breaks = level, colour = line, linewidth = lw))
}

plot_area_mm <- function(p, w_mm, h_mm) {                                   # plotting area of a ggplot drawn at w_mm x h_mm, in mm from the top-left of the panel
  tf <- tempfile(fileext = ".svg"); svglite::svglite(tf, width = w_mm / 25.4, height = h_mm / 25.4, pointsize = 6, system_fonts = list(sans = "Arial", serif = "Arial", mono = "Arial"))
  on.exit({ invisible(grDevices::dev.off()); unlink(tf) })
  g <- ggplot2::ggplotGrob(p); ws <- .units_mm(g$widths, w_mm, TRUE); hs <- .units_mm(g$heights, h_mm, FALSE); L <- g$layout[grepl("^panel", g$layout$name), ][1, ]
  c(x0 = sum(ws[seq_len(L$l - 1)]), x1 = sum(ws[seq_len(L$r)]), y0 = sum(hs[seq_len(L$t - 1)]), y1 = sum(hs[seq_len(L$b)]), w = sum(ws[L$l:L$r]), h = sum(hs[L$t:L$b]))
}
place_point_labels <- function(px, py, w, h, rad, xlim, ylim, circles = NULL, rects = NULL, pad = 0.35, clr = 0.2, dists = c(0, 0.5, 1.0, 1.6, 2.4, 3.4, 4.6, 6.0, 7.8, 10),
                               lead_min = 1.0, lead_gap = 0.3, prefer = c("E", "W", "NE", "SE", "NW", "SW", "N", "S"), amb_w = 2.5, soft_w = 3, lead_w = 0.6, sweeps = 2, cross_w = Inf) {
  n <- length(px); stopifnot(length(py) == n, length(w) == n, length(rad) == n); h <- rep_len(h, n)
  circ <- data.frame(x = px, y = py, r = rad, own = seq_len(n), free = FALSE)
  if (!is.null(circles) && nrow(circles)) circ <- rbind(circ, data.frame(x = circles$x, y = circles$y, r = circles$r, own = if (is.null(circles$own)) 0L else as.integer(circles$own), free = if (is.null(circles$free)) FALSE else as.logical(circles$free)))
  seg_d <- function(ax, ay, bx, by, cx, cy) { vx <- bx - ax; vy <- by - ay; L2 <- vx^2 + vy^2; t <- if (L2 > 0) pmin(1, pmax(0, ((cx - ax) * vx + (cy - ay) * vy) / L2)) else 0; sqrt((cx - (ax + t * vx))^2 + (cy - (ay + t * vy))^2) }   # distance from points to a segment
  if (is.null(rects)) rects <- data.frame(x0 = numeric(0), x1 = numeric(0), y0 = numeric(0), y1 = numeric(0))
  if (is.null(rects$soft)) rects$soft <- rep(FALSE, nrow(rects))
  PLACES <- c("E", "E+", "E-", "W", "W+", "W-", "N", "N+", "N-", "N++", "N--", "S", "S+", "S-", "S++", "S--", "NE", "NW", "SE", "SW")
  rk <- match(sub("[+-]+$", "", PLACES), prefer) - 1 + 0.4 * grepl("[+-]", PLACES); stopifnot(!anyNA(rk))
  ANG <- (c(22.5, 67.5, 112.5, 157.5, 202.5, 247.5, 292.5, 337.5)) * pi / 180; NP <- length(PLACES)             # further places of the second procedure; NP = places in use
  cand <- function(i, d) {                                                   # centre of the name's box in each of the 20 places at distance d
    R <- rad[i] + pad + d; k <- R * sqrt(0.5); sy <- c(0, 0.4, -0.4) * h[i]; sx <- c(0, 0.25, -0.25, 0.5, -0.5) * w[i]
    list(cx = px[i] + c(rep(R + w[i] / 2, 3), rep(-R - w[i] / 2, 3), sx, sx, k + w[i] / 2, -k - w[i] / 2, k + w[i] / 2, -k - w[i] / 2, cos(ANG) * (R + w[i] / 2)),
         cy = py[i] + c(sy, sy, rep(R + h[i] / 2, 5), rep(-R - h[i] / 2, 5), k + h[i] / 2, k + h[i] / 2, -k - h[i] / 2, -k - h[i] / 2, sin(ANG) * (R + h[i] / 2)))
  }
  box_circ <- function(x0, x1, y0, y1, cx, cy) sqrt(pmax(x0 - cx, 0, cx - x1)^2 + pmax(y0 - cy, 0, cy - y1)^2)       # distance from a box to points
  box_box <- function(x0, x1, y0, y1, bx0, bx1, by0, by1) pmin(x1, bx1) > pmax(x0, bx0) & pmin(y1, by1) > pmax(y0, by0)
  seg_pts <- function(ax, ay, bx, by) { L <- sqrt((bx - ax)^2 + (by - ay)^2); t <- seq(0, 1, length.out = max(2, ceiling(L / 0.2) + 1)); list(x = ax + t * (bx - ax), y = ay + t * (by - ay)) }
  seg_x <- function(ax, ay, bx, by, cx, cy, dx, dy) { o <- function(px, py, qx, qy, rx, ry) sign((qx - px) * (ry - py) - (qy - py) * (rx - px))
    sum(o(ax, ay, bx, by, cx, cy) * o(ax, ay, bx, by, dx, dy) < 0 & o(cx, cy, dx, dy, ax, ay) * o(cx, cy, dx, dy, bx, by) < 0) }
  P <- data.frame(cx = rep(NA_real_, n), cy = NA_real_, x0 = NA_real_, x1 = NA_real_, y0 = NA_real_, y1 = NA_real_, gap = NA_real_, lead = FALSE, lx0 = NA_real_, ly0 = NA_real_, lx1 = NA_real_,
                  ly1 = NA_real_, pos = NA_character_, hard = NA_integer_, ambiguous = NA, cost = NA_real_, stringsAsFactors = FALSE)
  evaluate <- function(i) {
    oth <- setdiff(which(!is.na(P$cx)), i); ol <- oth[P$lead[oth]]; best <- NULL; notme <- circ$own != i & !circ$free; oc <- circ[notme, ]
    for (d in dists) { C <- cand(i, d); for (j in seq_len(NP)) {
      x0 <- C$cx[j] - w[i] / 2; x1 <- C$cx[j] + w[i] / 2; y0 <- C$cy[j] - h[i] / 2; y1 <- C$cy[j] + h[i] / 2; X0 <- x0 - clr; X1 <- x1 + clr; Y0 <- y0 - clr; Y1 <- y1 + clr
      bd <- box_circ(x0, x1, y0, y1, circ$x, circ$y) - circ$r                                  # from the name to the edge of every marker and obstacle
      hard <- sum(bd < clr) + sum(box_box(X0, X1, Y0, Y1, rects$x0, rects$x1, rects$y0, rects$y1)) + (if (length(oth)) sum(box_box(X0, X1, Y0, Y1, P$x0[oth], P$x1[oth], P$y0[oth], P$y1[oth])) else 0) +
        (x0 < xlim[1]) + (x1 > xlim[2]) + (y0 < ylim[1]) + (y1 > ylim[2])
      gap <- pad + d; lead <- gap > lead_min; soft <- 0; xm <- 0; l <- rep(NA_real_, 4)
      if (lead) {
        qx <- min(max(px[i], x0), x1); qy <- min(max(py[i], y0), y1); L <- sqrt((qx - px[i])^2 + (qy - py[i])^2); ux <- (qx - px[i]) / L; uy <- (qy - py[i]) / L
        l <- c(px[i] + ux * rad[i], py[i] + uy * rad[i], qx - ux * lead_gap, qy - uy * lead_gap); s <- seg_pts(l[1], l[2], l[3], l[4])
        inb <- function(bx0, bx1, by0, by1) any(s$x > bx0 & s$x < bx1 & s$y > by0 & s$y < by1)
        if (nrow(oc)) { nx <- sum(seg_d(l[1], l[2], l[3], l[4], oc$x, oc$y) < oc$r + 0.15); if (is.finite(cross_w)) xm <- nx else hard <- hard + nx }
        if (length(oth)) hard <- hard + sum(vapply(oth, function(k) inb(P$x0[k] - 0.15, P$x1[k] + 0.15, P$y0[k] - 0.15, P$y1[k] + 0.15), TRUE))
        if (nrow(rects)) { hit <- vapply(seq_len(nrow(rects)), function(k) inb(rects$x0[k], rects$x1[k], rects$y0[k], rects$y1[k]), TRUE); hard <- hard + sum(hit & !rects$soft); soft <- soft + sum(hit & rects$soft) }
        if (length(ol)) soft <- soft + seg_x(l[1], l[2], l[3], l[4], P$lx0[ol], P$ly0[ol], P$lx1[ol], P$ly1[ol])
      }
      if (length(ol)) hard <- hard + sum(vapply(ol, function(k) { s2 <- seg_pts(P$lx0[k], P$ly0[k], P$lx1[k], P$ly1[k]); any(s2$x > X0 & s2$x < X1 & s2$y > Y0 & s2$y < Y1) }, TRUE))   # a leader already placed under this name
      amb <- any(bd[notme] < gap + 0.25)                                                       # another marker is as near to the name as its own
      cost <- 1e4 * hard + gap + 0.12 * (if (j <= length(rk)) rk[j] else 8.5) + amb_w * amb + soft_w * soft + lead_w * lead + (if (is.finite(cross_w)) cross_w * xm else 0)
      if (is.null(best) || cost < best$cost - 1e-9) best <- list(cx = C$cx[j], cy = C$cy[j], x0 = x0, x1 = x1, y0 = y0, y1 = y1, gap = gap, lead = lead, lx0 = l[1], ly0 = l[2], lx1 = l[3], ly1 = l[4],
                                                               pos = if (j <= length(PLACES)) PLACES[j] else sprintf("A%.1f", ANG[j - length(PLACES)] * 180 / pi), hard = as.integer(hard), ambiguous = amb, cost = cost)
    } }
    best
  }
  crowd <- vapply(seq_len(n), function(i) sum((circ$x - px[i])^2 + (circ$y - py[i])^2 < 8^2), 0); ord <- order(-crowd, -w); P0 <- P
  for (s in 0:sweeps) for (i in ord) { b <- evaluate(i); for (nm in names(b)) P[[nm]][i] <- b[[nm]] }
  tries <- 0L
  while (any(P$hard > 0) && tries < 6L) {                                    # second procedure: the names without a place first, the others again around them
    tries <- tries + 1L; bad <- which(P$hard > 0); ord <- c(bad[order(-w[bad])], setdiff(ord, bad)); P <- P0; NP <- length(PLACES) + length(ANG)
    for (s in 0:sweeps) for (i in ord) { b <- evaluate(i); for (nm in names(b)) P[[nm]][i] <- b[[nm]] }
  }
  if (tries > 0L) message("place_point_labels: second procedure used (", tries, " round(s))")
  if (any(P$hard > 0)) message("place_point_labels: no free place for name(s) ", paste(which(P$hard > 0), collapse = ", "))
  P
}

# ------------------------------------------------------------------------------------------------ page layout
# code/figN/page.json (supplementary pages: code/supp/pages/SuppFig_NN.json) is the only place where panel sizes are written; renderers and the page assembler both read it
page_spec <- function(n) jsonlite::fromJSON(if (grepl("^SuppFig_", n)) file.path(CODE, "supp", "pages", paste0(n, ".json")) else file.path(CODE, sprintf("fig%s", n), "page.json"), simplifyVector = FALSE)
panel_size <- function(name) {
  n <- sub("[a-z]+$", "", sub("^Fig", "", name)); for (r in page_spec(n)$rows) for (p in r) if (identical(p$stem, name)) return(c(W = p$w, H = p$h))
  stop(name, " is not in page.json")
}
want <- function(letter) { s <- Sys.getenv("PANELS"); !nzchar(s) || letter %in% strsplit(s, ",")[[1]] }

# width and height (mm) of one facet of a ggplot drawn at W x H
facet_mm <- function(p, W, H) { g <- ggplotGrob(p); l <- g$layout[grepl("^panel", g$layout$name), ][1, ]; c(.units_mm(g$widths, W, TRUE)[l$l], .units_mm(g$heights, H, FALSE)[l$t]) }

# horizontal extent (mm) of the plotting area of a ggplot / patchwork drawn at width W: lets a neighbouring panel share its x axis
panel_range <- function(p, W) {
  t <- tempfile(fileext = ".png"); ragg::agg_png(t, width = W, height = 40, units = "mm", res = 300); on.exit({ invisible(dev.off()); unlink(t) })
  g <- if (inherits(p, "patchwork")) patchwork::patchworkGrob(p) else ggplotGrob(p); x <- c(0, cumsum(.units_mm(g$widths, W, TRUE))); l <- g$layout[grepl("^panel", g$layout$name), ]; c(x[min(l$l)], x[max(l$r) + 1])
}

theme_eye <- function(base_size = 5.6) theme_lynkeus(base_size, margin_mm = c(3.0, 0.6, 0.6, 0.6))
# save_r_panel(obj, "Fig5c", W, H, ...): legend_boxes_mm = hand-drawn legends as c(x0, y0, x1, y1) in mm from the top left of the panel
save_r_panel <- function(obj_or_fn, stem, w_mm, h_mm, outdir = NULL, pointsize = 6, legend_boxes_mm = list(), provenance = list(), clamp_font = FALSE, raster_allowed = NULL) {
  stopifnot(!isTRUE(clamp_font))
  save_panel(obj_or_fn, stem, w_mm, h_mm, legends = legend_boxes_mm, provenance = provenance, pointsize = pointsize, raster_allowed = raster_allowed)
}
mns <- function(s) gsub("-", "−", s, fixed = TRUE)                           # typographic minus in a label
.eye_units_mm <- .units_mm; .eye_ggplot_legend_boxes <- .legend_boxes

EYE_PROGRAMME_LABEL <- c(
  PHOTOTRANSDUCTION_OUTER_SEGMENT = "Phototransduction", CONNECTING_CILIUM_DISC_MORPHOGENESIS = "Cilium and disc", AXONAL_NEUROFILAMENT_CYTOSKELETON = "Axonal neurofilament",
  MACROGLIAL_HOMEOSTATIC_BUFFERING = "Homeostatic buffering", MACROGLIAL_REACTIVE_GLIOSIS = "Reactive gliosis",
  TM_DEX_GLUCOCORTICOID_OUTFLOW_RESPONSE = "Glucocorticoid response", TM_EXTRACELLULAR_MATRIX_REMODELING = "Matrix remodelling", ACTOMYOSIN_CONTRACTILE_TONE = "Contractile tone",
  CB_AQUEOUS_HUMOR_ION_TRANSPORT = "Aqueous ion transport", STEROL_CHOLESTEROL_SYNTHESIS = "Sterol synthesis", HYPOXIA_GLYCOLYTIC_ADAPTATION = "Hypoxia and glycolysis",
  OXIDATIVE_REDOX_GLUTATHIONE = "Oxidative redox", UNFOLDED_PROTEIN_ER_STRESS = "ER stress", COMPLEMENT_INNATE_CASCADE = "Complement",
  MHC_I_ANTIGEN_PROCESSING = "MHC-I processing", MHC_II_ANTIGEN_PRESENTATION = "MHC-II presentation", IFN_TYPE_I_ANTIVIRAL = "Type I interferon",
  CELL_CYCLE_MITOTIC = "Cell cycle", NUCLEAR_OXPHOS_RESPIRATION = "Oxidative phosphorylation")
# tables of the data release write the two programmes that are read by the regression head alone with a prefix: the name without it
programme_id <- function(x) sub("^.*_(?=(CELL_CYCLE_MITOTIC|NUCLEAR_OXPHOS_RESPIRATION)$)", "", x, perl = TRUE)
