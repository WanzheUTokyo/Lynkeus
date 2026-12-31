#!/usr/bin/env Rscript
# Figure 3, panels d and i.
#   d  change of the identity readout after zeroing against its significance for the screened genes of the largest RB subgroup
#   i  zeroing responses projected onto the identity-sentence direction, ranked, in six subgroups

HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(HERE, "..", "common", "lynkeus_common.R"))
suppressPackageStartupMessages({ library(igraph); library(ggtext) })
F3 <- rel_path("analyses/perturbation_figure_inputs")
DOUT <- src_path("Fig3"); dir.create(DOUT, showWarnings = FALSE, recursive = TRUE); OUT <- NULL
SCRIPT <- "fig3/render_fig3_di.R"
prov <- function(fn) list(script = SCRIPT, panel = fn)
wt <- function(d, n) { n <- sub("^3", "Fig3", n); tmp <- file.path(DOUT, paste0(".", n, ".tmp")); fwrite(d, tmp, sep = "\t", na = "NA"); stopifnot(file.rename(tmp, file.path(DOUT, n))) }
lgl <- function(x) as.logical(as.character(x))
only <- c("d", "i")[vapply(c("d", "i"), want, TRUE)]
SZ <- list(d = unname(panel_size("Fig3d")), i = unname(panel_size("Fig3i")))            # W, H in mm from page.json
th <- theme_eye() + theme(axis.line = element_line(linewidth = .3), axis.ticks = element_line(linewidth = .25),
                          axis.text = element_text(size = 5.3, colour = "#292929"), axis.title = element_text(size = 5.6),
                          legend.text = element_text(size = 5.1), legend.title = element_text(size = 5.3), plot.margin = margin(3, .8, .6, .6, "mm"))
DIV <- eye_ramp("ramp_diverging"); EXPR <- eye_ramp("ramp_expression"); SCORE <- eye_ramp("ramp_score"); TERR <- eye_ramp("ramp_terrain")
UPC <- DIV[5]; DNC <- DIV[1]                     # ramp_diverging ends
NS <- "#C8C8C8"; INK <- "#111111"; GREY <- "#4D4D4D"
SG2 <- fread(rel_path("analyses/figure_inputs/Figure2/base/data/fig2_subgroups.tsv"), colClasses = list(character = "number"))
log <- list()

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
txt_w_mm <- function(s, pt, italic = FALSE, bold = FALSE) systemfonts::string_width(s, family = "Arial", italic = italic, weight = if (bold) "bold" else "normal", size = pt, res = 72) / 72 * 25.4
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

if ("d" %in% only) {
  W <- SZ$d[1]; H <- SZ$d[2]
  v0 <- fread(file.path(F3, "f3d.tsv"))
  stopifnot(nrow(v0) == 8985, !anyDuplicated(v0$gene))
  v0[, lab := lgl(is_label_gene)]
  stopifnot(!anyNA(v0$lab))
  v <- v0[identity_screenable == 1 & is.finite(minus_log10_q_identity)]
  stopifnot(nrow(v) == 4226, all(v0[identity_robust == 1]$identity_nominee == 1), all(v0[identity_nominee == 1]$identity_screenable == 1))
  v[, `:=`(x = identity_effect * 1e5, y = minus_log10_q_identity)]
  v[, cls := fifelse(identity_robust == 1, fifelse(x > 0, "rob_pos", "rob_neg"), fifelse(identity_nominee == 1, fifelse(x > 0, "nom_pos", "nom_neg"), "bg"))]
  v[, tx := sym_t(x)]; v[, prod := y * abs(tx)]
  C0 <- min(v[identity_nominee == 1]$prod); CK <- C0                          # constant of the curves: the smallest product among the nominees (the curve passes through that gene)
  n_nom <- v[identity_nominee == 1, .N]; n_rob <- v[identity_robust == 1, .N]
  stopifnot(n_nom == 142, n_rob == 58, all(v[identity_nominee == 1]$prod >= CK), all(v[identity_nominee == 1]$y > -log10(.05)), CK > 0)
  v[, out := prod >= CK]; v[cls == "bg", cls := fifelse(out, fifelse(x > 0, "out_pos", "out_neg"), "in")]
  n_out <- v[cls %in% c("out_pos", "out_neg"), .N]; n_in <- v[cls == "in", .N]
  stopifnot(n_out + n_in + n_nom == nrow(v), all(v[identity_nominee == 1]$out), !any(v[cls == "in"]$out))
  INNER <- "#626262"
  FILL <- c(rob_pos = UPC, rob_neg = DNC, nom_pos = blend_hex(UPC, .55), nom_neg = blend_hex(DNC, .55), out_pos = blend_hex(UPC, .30), out_neg = blend_hex(DNC, .30), `in` = INNER)
  TINT <- c(pos = blend_hex(UPC, .085), neg = blend_hex(DNC, .085))
  # names: the eight robust genes with the largest |effect| that are not label genes, four per sign when both signs occur
  pick <- function(d) { pos <- d[x > 0][order(-abs(x))]; neg <- d[x < 0][order(-abs(x))]
    np <- min(4, nrow(pos)); nn <- min(4, nrow(neg)); if (np < 4) nn <- min(8 - np, nrow(neg)); if (nn < 4) np <- min(8 - nn, nrow(pos))
    rbind(pos[seq_len(np)], neg[seq_len(nn)]) }
  labd <- pick(v[identity_robust == 1 & lab == FALSE])
  would <- pick(v[identity_robust == 1])
  named_in_prov <- would[lab == TRUE]$gene
  stopifnot(nrow(labd) == 8, !any(lgl(labd$named_in_plan)))
  xm <- max(abs(v$x)); XL <- c(-1, 1) * 10^(ceiling(log10(xm) * 10) / 10) * 1.05
  YL <- c(0, max(v$y) * 1.07)
  br <- c(-1000, -100, -10, 0, 10, 100, 1000); br <- br[abs(br) <= max(abs(XL))]
  xt <- sym_t(XL)
  # the two curves and the areas outside them, on the axis of the panel (t = symlog of the shift; the plot limits clip nothing)
  tc <- seq(CK / YL[2], xt[2], length.out = 400); inx <- function(t) pmin(pmax(sym_i(t), XL[1]), XL[2])
  cur <- rbind(data.table(side = "pos", t = tc, y = CK / tc), data.table(side = "neg", t = -tc, y = CK / tc)); cur[, x := inx(t)]
  area <- rbind(data.table(side = "pos", t = c(tc, xt[2], tc[1]), y = c(CK / tc, YL[2], YL[2])), data.table(side = "neg", t = -c(tc, xt[2], tc[1]), y = c(CK / tc, YL[2], YL[2]))); area[, x := inx(t)]
  KEYH <- 11.0                                                                # the key stands under the plot
  base_d <- function(lay = list()) ggplot(v, aes(x, y)) +
    geom_polygon(data = area[side == "pos"], aes(x, y), fill = TINT[["pos"]], colour = NA) + geom_polygon(data = area[side == "neg"], aes(x, y), fill = TINT[["neg"]], colour = NA) +
    geom_hline(yintercept = -log10(.05), linetype = "11", colour = "#8E8E8E", linewidth = .18) +
    geom_point(data = v[cls == "in" & lab == FALSE], colour = INNER, size = .42, stroke = 0) +
    geom_point(data = v[cls %in% c("out_pos", "out_neg") & lab == FALSE], aes(colour = cls), size = .62, stroke = 0) +
    geom_point(data = v[cls %in% c("in", "out_pos", "out_neg") & lab == TRUE], shape = 21, fill = "white", colour = "#8A8A8A", size = .9, stroke = .22) +
    geom_line(data = cur, aes(x, y, group = side), linetype = "22", colour = "#1F1F1F", linewidth = .3) +
    lay[["seg"]] +
    geom_point(data = v[cls %in% c("nom_pos", "nom_neg") & lab == FALSE], aes(fill = cls), shape = 21, colour = "white", size = 1.15, stroke = .2) +
    geom_point(data = v[cls %in% c("rob_pos", "rob_neg") & lab == FALSE], aes(fill = cls), shape = 21, colour = INK, size = 1.35, stroke = .25) +
    geom_point(data = v[cls %in% c("rob_pos", "rob_neg", "nom_pos", "nom_neg") & lab == TRUE], aes(colour = cls), shape = 21, fill = "white", size = 1.35, stroke = .5) +
    lay[["txt"]] +
    scale_fill_manual(values = FILL, guide = "none") + scale_colour_manual(values = FILL, guide = "none") +
    scale_x_continuous(transform = symlog, breaks = br, labels = function(z) sub("-", "−", format(z, trim = TRUE, big.mark = "")), limits = XL, expand = expansion(mult = 0)) +
    scale_y_continuous(limits = YL, expand = expansion(mult = 0)) +
    labs(x = "Identity shift after zeroing (×10⁻⁵, symlog)", y = "−log10 q") + th + theme(plot.margin = margin(3, 1.0, .6 + KEYH, .6, "mm"))
  pm <- panel_mm(base_d(), W, H)
  v[, `:=`(px = (tx - xt[1]) / diff(xt) * pm[["w"]], py = (y - YL[1]) / diff(YL) * pm[["h"]])]
  rad <- fifelse(v$cls == "in", fifelse(v$lab, .42, .22), fifelse(v$cls %in% c("out_pos", "out_neg"), fifelse(v$lab, .42, .30), fifelse(v$cls %like% "rob", .62, .55)))
  hq <- line_obs(0, -log10(.05) / diff(YL) * pm[["h"]], pm[["w"]], -log10(.05) / diff(YL) * pm[["h"]])
  cq <- cur[, .(x = (t - xt[1]) / diff(xt) * pm[["w"]], y = (y - YL[1]) / diff(YL) * pm[["h"]], r = .28)][seq(1, .N, by = 2)]      # the curves are obstacles of the names
  obx <- c(v$px, hq$x, cq$x); oby <- c(v$py, hq$y, cq$y); obr <- c(rad, hq$r, cq$r)
  L <- v[gene %in% labd$gene]; iL <- match(L$gene, v$gene); oth <- setdiff(seq_len(nrow(v)), iL)
  small <- v$cls[oth] %in% c("in", "out_pos", "out_neg")
  circ <- rbind(data.frame(x = v$px[oth], y = v$py[oth], r = rad[oth], own = 0L, free = small),
                data.frame(x = hq$x, y = hq$y, r = hq$r, own = 0L, free = TRUE), data.frame(x = cq$x, y = cq$y, r = cq$r, own = 0L, free = TRUE))
  pl <- place_point_labels(L$px, L$py, txt_w_mm(L$gene, 5.2, italic = TRUE) + .3, 2.0, rad[iL], c(0.3, pm[["w"]] - 0.3), c(0.3, pm[["h"]] - 0.3), circles = circ,
                           dists = c(0.3, 0.8, 1.4, 2.2, 3.2, 4.4, 6.0, 7.8, 10, 12.5, 15), cross_w = 3)
  if (any(pl$hard > 0)) stop("3d: no free place for the name(s) ", paste(L$gene[pl$hard > 0], collapse = ", "))
  dx_ <- function(mm) sym_i(xt[1] + mm / pm[["w"]] * diff(xt)); dy_ <- function(mm) YL[1] + mm / pm[["h"]] * diff(YL)
  L[, `:=`(lx_d = dx_(pl$cx), ly_d = dy_(pl$cy), ld = pl$gap, lead = pl$lead, sx0 = dx_(pl$lx0), sy0 = dy_(pl$ly0), sx1 = dx_(pl$lx1), sy1 = dy_(pl$ly1))]
  pdv <- base_d(list(seg = geom_segment(data = L[lead == TRUE], aes(x = sx0, y = sy0, xend = sx1, yend = sy1), linewidth = .14, colour = "#555555"),
                     txt = geom_text(data = L, aes(x = lx_d, y = ly_d, label = gene), family = "Arial", fontface = "italic", size = 5.2 / .pt, colour = INK)))
  KT <- c(sprintf("Robust, + (%d)", v[cls == "rob_pos", .N]), sprintf("Robust, − (%d)", v[cls == "rob_neg", .N]), sprintf("Nominee only (%d)", n_nom - n_rob), "Label gene, state sentence",
          sprintf("Outside, not a nominee (%d)", n_out), sprintf("Inside the curves (%s)", format(n_in, big.mark = ",")), "Curve of the weakest nominee", "q = 0.05")
  XA <- 1.2; XB <- XA + 2.5 + max(txt_w_mm(KT[1:4], 5.0)) + 1.8; KP <- 2.35; KY <- KEYH - 2.0
  stopifnot(XB + 2.7 + max(txt_w_mm(KT[5:8], 5.0)) <= W - .4)                # the two columns of the key fit the panel
  draw_key_d <- function() {
    y <- KY - KP * 0:3
    key_pt(XA + .9, y[1], UPC, INK, 1.6, .5); key_pt(XA + .9, y[2], DNC, INK, 1.6, .5)
    key_pt(XA + .45, y[3], FILL[["nom_pos"]], "white", 1.4, .4); key_pt(XA + 1.45, y[3], FILL[["nom_neg"]], "white", 1.4, .4); key_pt(XA + .9, y[4], "white", "#666666", 1.6, .7)
    for (k in 1:4) key_text(KT[k], XA + 2.5, y[k], 5.0)
    key_pt(XB + .45, y[1], FILL[["out_pos"]], FILL[["out_pos"]], 1.0, .3); key_pt(XB + 1.45, y[1], FILL[["out_neg"]], FILL[["out_neg"]], 1.0, .3); key_pt(XB + .9, y[2], INNER, INNER, .8, .3)
    grid.lines(unit(c(XB, XB + 1.9), "mm"), unit(c(y[3], y[3]), "mm"), gp = gpar(col = "#1F1F1F", lwd = .85, lty = "22", lineend = "butt"))
    grid.lines(unit(c(XB, XB + 1.9), "mm"), unit(c(y[4], y[4]), "mm"), gp = gpar(col = "#8E8E8E", lwd = .51, lty = "11", lineend = "butt"))
    for (k in 5:8) key_text(KT[k], XB + 2.7, y[k - 4], 5.0)
  }
  kb <- c(XA - .3, H - (KY + 1.3), XB + 2.7 + max(txt_w_mm(KT[5:8], 5.0)) + .3, H - (KY - 3 * KP - 1.3))       # the key, in mm from the top left of the panel
  draw_d <- function() { grid.newpage(); print(pdv, newpage = FALSE); draw_key_d() }
  wt(v[, .(gene, x_1e5 = x, minus_log10_q = y, axis_position = tx, product = prod, cls, lab)], "3d_points_drawn.tsv")
  wt(data.table(constant = CK, smallest_product_of_a_nominee = C0, gene_with_the_smallest_product = v[identity_nominee == 1][which.min(prod)]$gene, nominees = n_nom, robust = n_rob,
                outside_not_nominee = n_out, inside = n_in, screened = nrow(v), x_limit_1e5 = XL[2], y_limit = YL[2]), "3d_curve.tsv")
  save_r_panel(draw_d, "Fig3d", W, H, OUT, legend_boxes_mm = list(kb),
               provenance = prov("panel d"))
  log$d <- list(n_screened = nrow(v), n_nominees = n_nom, n_robust = n_rob, n_label_genes_screened = v[lab == TRUE, .N],
                n_label_among_nominees = v[identity_nominee == 1 & lab == TRUE, .N], n_label_among_robust = v[identity_robust == 1 & lab == TRUE, .N],
                labelled = labd$gene, labelled_effect_x1e5 = round(labd$x, 1), label_genes_rule_would_have_labelled = named_in_prov,
                named_in_plan_present = v0[lgl(named_in_plan) == TRUE]$gene, named_in_plan_nominee = v0[lgl(named_in_plan) == TRUE & identity_nominee == 1]$gene,
                n_rob_pos = v[cls == "rob_pos", .N], n_rob_neg = v[cls == "rob_neg", .N], x_limit_1e5 = XL[2], q_resolution_note = "library q stored at 6 decimals; 2 genes at q = 1e-6",
                curve_constant = CK, smallest_product = C0, n_outside_not_nominee = n_out, n_inside = n_in, label_cost_max = NA)
}

if ("i" %in% only) {
  W <- SZ$i[1]; H <- SZ$i[2]
  ri <- fread(file.path(F3, "f3i_sentence.tsv"))
  SIX <- c("lynBC_04", "lynBC_06", "lynBC_14", "lynBC_05", "lynBC_25", "lynBC_12")
  stopifnot(setequal(unique(ri$subgroup), SIX), all(SIX %in% SG2$lynBC_id))
  ri[, lab := lgl(is_label_gene)]; stopifnot(!anyNA(ri$lab))
  ri[, y := abs(zero_shift_on_identity_sentence) * 1e3]
  ri[, dirn := ifelse(zero_shift_on_identity_sentence > 0, "toward", "away")]
  for (s in SIX) { q <- ri[subgroup == s][order(rank)]; stopifnot(identical(q$rank, seq_len(nrow(q))), !is.unsorted(rev(q$y))) }
  ri[, top := lab == FALSE & rank_without_label_genes <= 5]
  stopifnot(ri[, sum(top), by = subgroup]$V1 == 5)
  labmap <- stats::setNames(SG2$label, SG2$lynBC_id)
  ri[, facet := factor(labmap[subgroup], levels = labmap[SIX])]
  DCOL <- c(toward = UPC, away = DNC)
  XLI <- c(.8, max(ri$rank) * 1.3)
  ylims <- ri[, .(ymax = max(y) * 1.22), by = facet]
  ylist <- lapply(seq_len(nrow(ylims)), function(j) { f <- as.character(ylims$facet[j]); ym <- ylims$ymax[j]
    rlang::new_formula(rlang::expr(facet == !!f), rlang::expr(scale_y_continuous(limits = c(0, !!ym), expand = expansion(mult = 0), n.breaks = 4))) })
  base_i <- function(lay = list()) ggplot(ri, aes(rank, y)) +
    geom_point(data = ri[lab == FALSE & top == FALSE], aes(colour = dirn), size = .32, stroke = 0) +
    geom_point(data = ri[lab == TRUE], aes(colour = dirn), shape = 21, fill = "white", size = .95, stroke = .3) +
    lay[["seg"]] +
    geom_point(data = ri[top == TRUE], aes(fill = dirn), shape = 21, colour = INK, size = 1.25, stroke = .3) +
    lay[["txt"]] +
    scale_colour_manual(values = DCOL, guide = "none") +
    scale_fill_manual(values = DCOL, labels = c(toward = "toward own-type sentence", away = "away from it"), name = NULL) +
    facet_wrap(~ facet, ncol = 3, scales = "free_y") +
    ggh4x::facetted_pos_scales(y = ylist) +
    scale_x_log10(breaks = c(1, 10, 100, 1000), labels = c("1", "10", "100", "1,000"), limits = XLI, expand = expansion(mult = 0)) +
    labs(x = "Gene rank", y = "|Shift on identity-sentence direction| (×10⁻³)") + th +
    theme(axis.text = element_text(size = 5.0), strip.text = element_text(size = 5.3, hjust = 0, colour = "#292929", margin = margin(.3, 0, .5, 0, "mm")),
          panel.spacing.x = unit(2.2, "mm"), panel.spacing.y = unit(1.6, "mm"), legend.position = "bottom", legend.margin = margin(0, 0, 0, 0),
          legend.box.margin = margin(-1.6, 0, 0, 0, "mm"), legend.key.size = unit(2.2, "mm"), legend.text = element_text(size = 5.1),
          plot.margin = margin(3, .8, .3, .6, "mm")) +
    guides(fill = guide_legend(override.aes = list(size = 1.5, colour = INK, stroke = .3)))
  pm <- panel_mm(base_i(), W, H)
  label_column <- function(px, py, w, h, ox, oy, orad, pw, ph, gap = 1.95, x_pad = 1.8, pad = .3) {
    o <- order(-py, px); n <- length(px)
    if (max(px) + x_pad > pw - max(w) - .2) return(NULL)          # no room for a column right of the points: fall back to the placer
    for (xc in seq(max(px) + x_pad, pw - max(w) - .2, by = .4)) {
      fl <- vapply(seq_len(n), function(k) { sel <- ox + orad >= xc - pad & ox - orad <= xc + w[k] + pad
        (if (any(sel)) max(oy[sel] + orad[sel]) else 0) + h[k] / 2 + pad }, 0)
      for (use_py in c(TRUE, FALSE)) {          # first keep each label at or above its point; if the stack does not fit, pack it from the floors
        y <- numeric(n)
        for (j in rev(seq_len(n))) { k <- o[j]; lo <- if (use_py) max(fl[k], py[k]) else fl[k]; if (j < n) lo <- max(lo, y[o[j + 1]] + gap); y[k] <- lo }
        if (max(y + h / 2) <= ph - .2) return(data.frame(cx = xc + w / 2, cy = y, x0 = xc))
      }
    }
    NULL
  }
  out_lab <- list(); how <- c()
  for (s in SIX) {
    f <- labmap[[s]]; q <- ri[subgroup == s]; ym <- ylims[facet == f]$ymax
    px <- (log10(q$rank) - log10(XLI[1])) / diff(log10(XLI)) * pm[["w"]]; py <- q$y / ym * pm[["h"]]
    rad <- ifelse(q$top, .55, ifelse(q$lab, .45, .22))
    tt <- which(q$top); wl <- txt_w_mm(q$gene[tt], 5.0, italic = TRUE) + .3
    pl <- label_column(px[tt], py[tt], wl, rep(1.95, length(tt)), px, py, rad, pm[["w"]], pm[["h"]])
    how[[s]] <- if (is.null(pl)) "placer" else "column"
    if (is.null(pl)) { pl <- place_labels(px[tt], py[tt], wl, rep(1.95, length(tt)), px, py, rad, c(0, pm[["w"]]), c(0, pm[["h"]]),
                                          dists = c(0, 1.0, 2.2, 3.6, 5.2, 7, 9, 11.5), cross_w = .6); pl$x0 <- pl$cx - wl / 2 }
    tolog <- function(mm) 10^(log10(XLI[1]) + mm / pm[["w"]] * diff(log10(XLI)))
    out_lab[[s]] <- data.table(facet = factor(f, levels = levels(ri$facet)), gene = q$gene[tt], rank = q$rank[tt], y = q$y[tt],
                               lx = tolog(pl$cx), ly = pl$cy / pm[["h"]] * ym, sx = tolog(pl$x0 + .05),
                               ld = sqrt((pl$x0 - px[tt])^2 + (pl$cy - py[tt])^2))
  }
  LB <- rbindlist(out_lab)
  pi_ <- base_i(list(seg = geom_segment(data = LB[ld > .8], aes(x = rank, y = y, xend = sx, yend = ly), linewidth = .13, colour = "#666666"),
                     txt = geom_label(data = LB, aes(x = lx, y = ly, label = gene), family = "Arial", fontface = "italic", size = 5.0 / .pt, colour = INK,
                                      fill = "white", linewidth = 0, label.r = unit(0, "lines"), label.padding = unit(.1, "mm"))))
  wt(LB, "3i_labels.tsv")
  save_r_panel(pi_, "Fig3i", W, H, OUT, provenance = prov("panel i"))
  log$i <- list(labelled = split(LB$gene, as.character(LB$facet)),
                label_genes_in_top5 = lapply(stats::setNames(SIX, labmap[SIX]), function(s) ri[subgroup == s & rank <= 5 & lab == TRUE]$gene),
                n_label_genes_top50 = lapply(stats::setNames(SIX, labmap[SIX]), function(s) ri[subgroup == s & rank <= 50 & lab == TRUE, .N]),
                n_genes = lapply(stats::setNames(SIX, labmap[SIX]), function(s) ri[subgroup == s, .N]),
                n_toward = lapply(stats::setNames(SIX, labmap[SIX]), function(s) ri[subgroup == s & dirn == "toward", .N]), label_method = how)
}

tmp <- file.path(DOUT, sprintf(".Fig3_log_%s.json.tmp", paste(only, collapse = ""))); write_json(log, tmp, auto_unbox = TRUE, pretty = TRUE, digits = NA, null = "null")
stopifnot(file.rename(tmp, file.path(DOUT, sprintf("Fig3_log_%s.json", paste(only, collapse = "")))))
cat("FIG3 d i DONE\n")
