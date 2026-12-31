#!/usr/bin/env Rscript
# Figure 3, panels f and j.
#   f  agreement of gene effects in the 28 subgroups on three axes
#   j  change of the RB identity readout after lowering or raising the input of 20 rod bipolar genes by 2, 4 or 6 bins

HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(HERE, "..", "common", "lynkeus_common.R"))
suppressPackageStartupMessages({ library(ggtext) })
F3 <- rel_path("analyses/perturbation_figure_inputs"); DIN <- rel_path("analyses/figure_inputs/Figure3/data_v2"); OLDD <- rel_path("analyses/figure_inputs/Figure3/base/data")
DOUT <- src_path("Fig3"); dir.create(DOUT, showWarnings = FALSE, recursive = TRUE); OUT <- NULL
only <- c("f", "j")[vapply(c("f", "j"), want, TRUE)]
SCRIPT <- "fig3/render_fig3_fj.R"
SZ <- list(f = unname(panel_size("Fig3f")), j = unname(panel_size("Fig3j")))            # W, H in mm from page.json
prov <- function(fn) list(script = SCRIPT, panel = fn)
wt <- function(d, n) { n <- sub("^F3", "Fig3", n); tmp <- file.path(DOUT, paste0(".", n, ".tmp")); fwrite(d, tmp, sep = "\t", na = "NA"); stopifnot(file.rename(tmp, file.path(DOUT, n))) }
lgl <- function(x) as.logical(as.character(x))
mns <- function(s) gsub("-", "−", s, fixed = TRUE)
txt_w_mm <- function(s, pt, italic = FALSE, bold = FALSE) systemfonts::string_width(s, family = "Arial", italic = italic, weight = if (bold) "bold" else "normal", size = pt, res = 72) / 72 * 25.4
th <- theme_eye() + theme(axis.line = element_line(linewidth = .3), axis.ticks = element_line(linewidth = .25),
                          axis.text = element_text(size = 5.3, colour = "#292929"), axis.title = element_text(size = 5.6),
                          legend.text = element_text(size = 5.1), legend.title = element_text(size = 5.3), plot.margin = margin(3, .8, .6, .6, "mm"))
EXPR <- eye_ramp("ramp_expression")
SG2 <- fread(rel_path("analyses/figure_inputs/Figure2/base/data/fig2_subgroups.tsv"), colClasses = list(character = "number"))
LOG <- list()

if ("f" %in% only) {
  suppressPackageStartupMessages(library(scatterplot3d))
  W <- SZ$f[1]; H <- SZ$f[2]
  fa <- fread(file.path(DIN, "f3f_forest_ci.tsv")); ff <- fa[readout == "zero_within_excess"][order(order)]; fo <- fa[readout == "zero_disp_excess"][order(order)]
  old <- fread(file.path(OLDD, "3f_forest_drawn.tsv"))[order(order)]
  stopifnot(nrow(ff) == 28, nrow(fo) == 28, identical(ff$lynBC_id, SG2[order(order)]$lynBC_id), identical(ff$lynBC_id, old$lynBC_id), identical(ff$lynBC_id, fo$lynBC_id),
            all(ff$rho_disc_vs_cal_f3f == old$rho_disc_vs_cal_f3f), all(ff$band_low == old$band_low), all(ff$band_high == old$band_high),
            all(ff$jk_low <= ff$rho_disc_vs_cal_f3f), all(ff$rho_disc_vs_cal_f3f <= ff$jk_high), all(ff$jk_se > 0), all(ff$jk_se >= ff$boot_sd), !anyNA(ff$rho_half_split), !anyNA(fo$rho_disc_vs_cal_f3f),
            identical(ff$n_genes, fo$n_genes))
  d <- ff[, .(order, lynBC_id, label, type, colour, n_genes, n_disc_donors, n_cal_donors, rho = rho_disc_vs_cal_f3f, lo = jk_low, hi = jk_high, half = rho_half_split)]
  d[, disp := fo$rho_disc_vs_cal_f3f]; d[, `:=`(disp_lo = fo$jk_low, disp_hi = fo$jk_high)]
  MED <- median(d$rho); n <- nrow(d)
  XL <- c(0.45, 0.9); YL <- c(0.2, 0.6); ZL <- c(0, 0.8)
  stopifnot(min(d$disp) > XL[1], max(d$disp) < XL[2], min(d$half) > YL[1], max(d$half) < YL[2], min(d$lo) > ZL[1], max(d$hi) < ZL[2], all(d$rho > 0))
  setorder(d, -half, disp)                                                  # the subgroups at the back first: a mark in front is drawn over one behind it
  NAMED <- unique(c("lynBC_04", d[which.max(rho)]$lynBC_id, d[which.min(rho)]$lynBC_id, d[which.max(disp)]$lynBC_id, d[which.min(disp)]$lynBC_id))      # the subgroup of panels d and e, and the ends of the two between-group axes
  CXT <- 5 / 6; AXC <- "#475569"; FLOOR <- "#F5F7FA"; POS <- NULL; zz <- function(v) (v - ZL[1]) / diff(ZL)
  darker <- function(hex, f = 0.72) { v <- grDevices::col2rgb(hex) * f / 255; grDevices::rgb(v[1, ], v[2, ], v[3, ]) }
  KL <- c("95% interval", sprintf("Median, %.2f", MED))
  draw_f <- function() {
    par(family = "Arial", ps = 6, xpd = NA); LMM <- par("csi") * 25.4
    # axis = FALSE: scatterplot3d draws its own axes from the rounded end of the range (0.4 here), 2 mm left of the floor that starts at 0.45, and that
    # line ran through the numbers of the vertical axis; the three axes are drawn below, on the edges of the floor.
    s3 <- scatterplot3d::scatterplot3d(x = XL, y = YL, z = c(0, 1), type = "n", angle = 38, scale.y = 0.55, box = FALSE, grid = FALSE, axis = FALSE, col.axis = AXC,
                                        xlim = XL, ylim = YL, zlim = c(0, 1), xlab = "", ylab = "", zlab = "", tick.marks = FALSE, label.tick.marks = FALSE, lab = c(5, 4), lab.z = 4,
                                        mar = c(8.8, 5.8, 3.4, 9.0) / LMM)
    cv <- function(x, y, z) { k <- max(length(x), length(y), length(z)); s3$xyz.convert(rep_len(x, k), rep_len(y, k), rep_len(z, k)) }
    dx <- function(mm) mm / 25.4 * diff(par("usr")[1:2]) / par("pin")[1]; dy <- function(mm) mm / 25.4 * diff(par("usr")[3:4]) / par("pin")[2]
    mmx <- function(u) grconvertX(u, "user", "inches") * 25.4; mmy <- function(u) grconvertY(u, "user", "inches") * 25.4
    ux <- function(mm) grconvertX(mm / 25.4, "inches", "user"); uy <- function(mm) grconvertY(mm / 25.4, "inches", "user")
    f1 <- cv(XL[1], YL[1], 0); f2 <- cv(XL[2], YL[1], 0); f3 <- cv(XL[1], YL[2], 0); f4 <- cv(XL[2], YL[2], 0)      # front left, front right, back left, back right
    polygon(c(f1$x, f2$x, f4$x, f3$x), c(f1$y, f2$y, f4$y, f3$y), col = FLOOR, border = NA)
    gx <- seq(0.5, XL[2], 0.1); q0 <- cv(gx, rep(YL[1], length(gx)), 0); q1 <- cv(gx, rep(YL[2], length(gx)), 0); segments(q0$x, q0$y, q1$x, q1$y, col = "#DCE3EE", lwd = 0.4)
    gy <- seq(YL[1], YL[2], 0.1); q0 <- cv(rep(XL[1], length(gy)), gy, 0); q1 <- cv(rep(XL[2], length(gy)), gy, 0); segments(q0$x, q0$y, q1$x, q1$y, col = "#DCE3EE", lwd = 0.4)
    segments(c(f1$x, f3$x), c(f1$y, f3$y), c(f3$x, f4$x), c(f3$y, f4$y), col = "#C3CEE2", lwd = 0.5)
    segments(c(f1$x, f2$x), c(f1$y, f2$y), c(f2$x, f4$x), c(f2$y, f4$y), col = AXC, lwd = 0.75)
    BX <- list()
    tt <- function(xu, yu, lab, adj = c(0.5, 0.5), srt = 0, cex = CXT, col = "#222222") {
      text(xu, yu, lab, adj = adj, srt = srt, cex = cex, col = col); xu <- rep_len(xu, length(lab)); yu <- rep_len(yu, length(lab))
      for (i in seq_along(lab)) { ln <- strsplit(lab[i], "\n", fixed = TRUE)[[1]]; w <- max(txt_w_mm(ln, 6 * cex)); h <- 2.0 * length(ln) * cex / CXT; a <- srt * pi / 180
        cx <- mmx(xu[i]) + (if (srt == 0) (0.5 - adj[1]) * w else 0); cy <- mmy(yu[i]); bw <- abs(w * cos(a)) + abs(h * sin(a)); bh <- abs(w * sin(a)) + abs(h * cos(a))
        BX[[length(BX) + 1L]] <<- c(cx - bw / 2 - 0.2, cx + bw / 2 + 0.2, cy - bh / 2 - 0.2, cy + bh / 2 + 0.2) } }
    tx <- seq(0.5, XL[2], 0.1); q <- cv(tx, rep(YL[1], length(tx)), 0); segments(q$x, q$y, q$x, q$y - dy(0.7), col = AXC, lwd = 0.5); tt(q$x, q$y - dy(2.1), format(tx, nsmall = 1))
    ty <- seq(YL[1], YL[2], 0.2); q <- cv(rep(XL[2], length(ty)), ty, 0); segments(q$x, q$y, q$x + dx(0.7), q$y, col = AXC, lwd = 0.5); tt(q$x + dx(1.3), q$y - dy(0.2), format(ty, nsmall = 1), adj = c(0, 0.5))
    tz <- seq(0, 0.8, 0.2); q <- cv(rep(XL[1], length(tz)), rep(YL[1], length(tz)), zz(tz)); segments(q$x, q$y, q$x - dx(0.7), q$y, col = AXC, lwd = 0.5); tt(q$x - dx(1.3), q$y, format(tz, nsmall = 1, drop0trailing = TRUE), adj = c(1, 0.5))
    za <- cv(XL[1], YL[1], 0); zb <- cv(XL[1], YL[1], 1); segments(za$x, za$y, zb$x, zb$y, col = AXC, lwd = 0.75)
    q <- cv(mean(XL), YL[1], 0); tt(q$x, q$y - dy(5.4), "Overall displacement,\nρ between groups", cex = 5.2 / 6, col = "#111111")
    ang <- atan2(mmy(f4$y) - mmy(f2$y), mmx(f4$x) - mmx(f2$x)) * 180 / pi
    tt((f2$x + f4$x) / 2 + dx(5.2), (f2$y + f4$y) / 2 - dy(3.9), "Identity readout,\nρ within discovery", srt = ang, cex = 5.2 / 6, col = "#111111")
    tt(ux(5.4), uy(H - 1.9), "Identity readout, ρ between groups", adj = c(0, 0.5), cex = 5.2 / 6, col = "#111111")                  # the name of the vertical axis stands above it, beside the panel letter
    # the height of the median: a dotted frame around the box
    m1 <- cv(XL[c(1, 2, 2, 1, 1)], YL[c(1, 1, 2, 2, 1)], zz(MED)); lines(m1$x, m1$y, col = "#6E6E6E", lwd = 0.5, lty = "13")
    # key along the top
    kx0 <- 5.0; ky <- H - 4.7; k2 <- kx0 + 3.4 + txt_w_mm(KL[1], 5.0) + 2.6
    segments(ux(kx0 + 1.2), uy(ky - 1.0), ux(kx0 + 1.2), uy(ky + 1.0), col = "#333333", lwd = 1.0); points(ux(kx0 + 1.2), uy(ky), pch = 21, cex = 0.72, bg = "#8A93A0", col = "#202020", lwd = 0.5)
    segments(ux(k2), uy(ky), ux(k2 + 2.6), uy(ky), col = "#6E6E6E", lwd = 0.5, lty = "13")
    text(ux(c(kx0 + 2.8, k2 + 3.3)), uy(ky), KL, adj = c(0, 0.5), cex = CXT, col = "#222222")
    KR <- k2 + 3.3 + txt_w_mm(KL[2], 5.0)
    p0 <- cv(d$disp, d$half, rep(0, n)); p1 <- cv(d$disp, d$half, zz(d$rho)); pl_ <- cv(d$disp, d$half, zz(d$lo)); ph_ <- cv(d$disp, d$half, zz(d$hi))
    PX <- mmx(p1$x); PY <- mmy(p1$y); FX <- mmx(p0$x); FY <- mmy(p0$y)
    stopifnot(max(mmy(ph_$y)) < ky - 1.4 - 0.6)                               # the highest interval ends below the key
    line_pts <- function(ax, ay, bx, by, own, r = 0.25) { L <- sqrt((bx - ax)^2 + (by - ay)^2); t <- seq(0, 1, length.out = max(2, ceiling(L / 0.3) + 1)); data.table(x = ax + t * (bx - ax), y = ay + t * (by - ay), r = r, own = own) }
    st <- rbindlist(lapply(seq_len(n), function(i) line_pts(FX[i], FY[i], mmx(ph_$x[i]), mmy(ph_$y[i]), i)))
    ed <- rbind(line_pts(mmx(za$x), mmy(za$y), mmx(zb$x), mmy(zb$y), 0L), line_pts(mmx(f1$x), mmy(f1$y), mmx(f2$x), mmy(f2$y), 0L), line_pts(mmx(f2$x), mmy(f2$y), mmx(f4$x), mmy(f4$y), 0L))
    ed[, free := TRUE]; st[, free := FALSE]
    bx <- do.call(rbind, BX); rects <- data.frame(x0 = c(0, kx0 - 0.4, bx[, 1]), x1 = c(4.5, KR + 0.4, bx[, 2]), y0 = c(H - 4.5, ky - 1.4, bx[, 3]), y1 = c(H, ky + 1.4, bx[, 4]))
    w_ <- which(d$lynBC_id %in% NAMED); oth <- setdiff(seq_len(n), w_)
    st[, own := fifelse(own %in% w_, match(own, w_), 0L)]                     # a stem belongs to its own name only (place_point_labels: own = index among the named marks)
    circ <- rbind(st, ed, data.table(x = PX[oth], y = PY[oth], r = 0.75, own = 0L, free = FALSE))
    pl <- place_point_labels(PX[w_], PY[w_], txt_w_mm(d$label[w_], 5.0), 1.9, rep(0.75, length(w_)), c(0.5, W - 0.5), c(0.5, H - 0.5), circles = as.data.frame(circ), rects = rects,
                             dists = c(0.3, 0.8, 1.4, 2.2, 3.2, 4.4, 6.0, 7.8, 10, 12.5), cross_w = 3)
    ld <- which(pl$lead); if (length(ld)) segments(ux(pl$lx0[ld]), uy(pl$ly0[ld]), ux(pl$lx1[ld]), uy(pl$ly1[ld]), col = "#8A8A8A", lwd = 0.5)
    segments(p0$x, p0$y, pl_$x, pl_$y, col = blend_hex(d$colour, 0.42), lwd = 0.4)                                     # stem from the floor to the lower end of the interval
    points(p0$x, p0$y, pch = 16, cex = 0.24, col = blend_hex(d$colour, 0.6))
    segments(pl_$x, pl_$y, ph_$x, ph_$y, col = d$colour, lwd = 0.9)                                                   # 95 % interval
    points(p1$x, p1$y, pch = 21, cex = 0.72, bg = d$colour, col = "#202020", lwd = 0.5)
    text(ux(pl$cx), uy(pl$cy), d$label[w_], cex = CXT, col = "#222222")
    POS <<- list(top_x_mm = PX, top_y_mm = PY, foot_x_mm = FX, foot_y_mm = FY, lo_y_mm = mmy(pl_$y), hi_y_mm = mmy(ph_$y), hard = pl$hard, lead = pl$lead, named = d$label[w_],
                 axis_mm = c(x = mmx(f2$x) - mmx(f1$x), depth_dx = mmx(f3$x) - mmx(f1$x), depth_dy = mmy(f3$y) - mmy(f1$y), z = mmy(zb$y) - mmy(za$y), left = mmx(f1$x), bottom = mmy(f1$y)), key_right = KR)
  }
  numbers <- c(sprintf("identity readout between the two groups: median %.3f, range %.3f-%.3f, %d of 28 positive; lower ends of the intervals %.3f-%.3f, %d of 28 above 0", MED, min(d$rho), max(d$rho), sum(d$rho > 0), min(d$lo), max(d$lo), sum(d$lo > 0)),
               sprintf("overall displacement between the two groups: median %.3f, range %.3f-%.3f", median(d$disp), min(d$disp), max(d$disp)),
               sprintf("identity readout between two halves of the discovery group: median %.3f, range %.3f-%.3f; Spearman correlation with the agreement between the two groups over the 28 subgroups %.2f", median(d$half), min(d$half), max(d$half),
                       stats::cor(d$half, d$rho, method = "spearman")),
               sprintf("donors per subgroup: discovery %d-%d, calibration %d-%d; genes %s-%s", min(d$n_disc_donors), max(d$n_disc_donors), min(d$n_cal_donors), max(d$n_cal_donors), format(min(d$n_genes), big.mark = ","), format(max(d$n_genes), big.mark = ",")),
               sprintf("named: %s", paste(d[lynBC_id %in% NAMED]$label, collapse = ", ")))
  save_r_panel(draw_f, "Fig3f", W, H, OUT, pointsize = 6, legend_boxes_mm = list(c(4.6, 3.3, 40.0, 6.1)),
               provenance = prov("panel f"))
  stopifnot(!is.null(POS)); if (any(POS$hard > 0)) cat("3f NAMES WITHOUT A FREE PLACE:", paste(POS$named[POS$hard > 0], collapse = ", "), "\n")
  cat("3f axes on the page (mm):", paste(names(POS$axis_mm), round(POS$axis_mm, 1), collapse = "  "), "| named:", paste(POS$named, collapse = ", "), "| key ends at", round(POS$key_right, 1), "mm\n")
  d[, `:=`(top_x_mm = POS$top_x_mm, top_y_mm = POS$top_y_mm, foot_x_mm = POS$foot_x_mm, foot_y_mm = POS$foot_y_mm, lo_y_mm = POS$lo_y_mm, hi_y_mm = POS$hi_y_mm)]
  drawn <- d[order(order), .(order, lynBC_id, label, type, colour, n_genes, n_disc_donors, n_cal_donors, rho, drawn_low = lo, drawn_high = hi, drawn_interval = "jk", rho_displacement = disp, displacement_low = disp_lo, displacement_high = disp_hi,
                             rho_half_split = half, named = lynBC_id %in% NAMED, point_x_mm = round(top_x_mm, 3), point_y_mm = round(top_y_mm, 3), foot_x_mm = round(foot_x_mm, 3), foot_y_mm = round(foot_y_mm, 3),
                             interval_low_y_mm = round(lo_y_mm, 3), interval_high_y_mm = round(hi_y_mm, 3))]
  wt(drawn, "Fig3f_drawn.tsv")
  wt(data.table(quantity = names(POS$axis_mm), mm = unname(POS$axis_mm)), "Fig3f_axes.tsv")
  LOG$f <- list(numbers = numbers, median = MED, limits = list(x = XL, depth = YL, z = ZL), named = POS$named, axis_mm = as.list(POS$axis_mm))
}

if ("j" %in% only) {
  suppressPackageStartupMessages(library(ggrepel))
  W <- SZ$j[1]; H <- SZ$j[2]; K <- 1e4; COL <- unname(eye_col("bc_type", "RB"))
  ab <- fread(file.path(F3, "f3j.tsv"))
  stopifnot(nrow(ab) == 7L, all(ab$gene == "ABCC8"), all(ab$context == "BC::RB"), setequal(ab$level, c(-6, -4, -2, 0, 2, 4, 6)))
  ab[, zero_reference := lgl(zero_reference)]; ab[, dose_usable := lgl(dose_usable)]; stopifnot(all(ab$dose_usable))
  ab[level == 0, `:=`(within_ci_low = 0, within_ci_high = 0)]
  old <- fread(file.path(OLDD, "3j_abcc8_drawn.tsv"))
  stopifnot(nrow(old) == nrow(ab), all(abs(old$within - ab$within) < 1e-15), all(abs(old$within_ci_high - ab$within_ci_high) < 1e-15))
  a <- fread(file.path(F3, "f3j_all20_genes.tsv"), select = c("context", "gene", "level", "n_donors", "within", "n_hit_cells", "achieved_delta_mean", "saturation_fraction", "dose_usable"))
  stopifnot(nrow(a) == 140, uniqueN(a$gene) == 20, all(a$context == "BC::RB"))
  a[, use := lgl(dose_usable)]; stopifnot(!anyNA(a$use), all(a[level == 0]$use), all(a[level != 0, use == (saturation_fraction <= 0.5)]))
  stopifnot(max(abs(a[gene == "ABCC8"][order(level)]$within - ab[order(level)]$within)) < 1e-15)                # the ABCC8 row of the 20-gene table is the locked curve
  dropped <- a[use == FALSE, .(levels = paste(sprintf("%+d", level), collapse = " "), saturated = paste(sprintf("%.2f", saturation_fraction), collapse = " ")), by = gene]
  a <- a[use == TRUE]; a[, y := within * K]
  stopifnot(a[gene == "ABCC8", .N] == 7, all(a[level < 0, .N, by = gene]$N == 3), all(a[level > 0, all(sort(level) == seq(2, 2 * .N, 2)), by = gene]$V1))
  cur <- ab[order(level), .(level, y = within * K, lo = within_ci_low * K, hi = within_ci_high * K)]
  oth <- a[gene != "ABCC8"]; last <- oth[, .SD[which.max(level)], by = gene]; stop_pts <- last[level > 0 & level < 6]
  endR <- a[level == 6][order(-y)]; labR <- unique(rbind(head(endR, 4), tail(endR, 4), endR[gene == "ABCC8"]))
  endL <- a[level == -6][order(-y)]; labL <- unique(rbind(head(endL, 2), tail(endL, 4)))
  sty <- function(d) d[, `:=`(ff = ifelse(gene == "ABCC8", "bold.italic", "italic"), cc = ifelse(gene == "ABCC8", COL, "#475569"))]; sty(labR); sty(labL)
  rep_lab <- function(d, side) ggrepel::geom_text_repel(data = d, aes(x = 6 * side, y = y, label = gene, fontface = ff, colour = I(cc)), direction = "y", hjust = if (side > 0) 0 else 1, nudge_x = 0.8 * side,
                                                        xlim = if (side > 0) c(6.6, NA) else c(NA, -6.6), size = 5 / .pt, family = "Arial", segment.size = 0.15, segment.colour = "#94A3B8",
                                                        min.segment.length = 0, box.padding = 0.1, seed = 1, max.overlaps = Inf)
  YT <- max(a$y, cur$hi)
  pj <- ggplot() +
    annotate("segment", x = -6, xend = 6, y = 0, yend = 0, colour = "#999999", linewidth = 0.25, linetype = "22") +
    annotate("segment", x = 0, xend = 0, y = min(a$y), yend = YT, colour = "#D0D5DD", linewidth = 0.25) +
    geom_line(data = oth, aes(level, y, group = gene), colour = "#B4BDC9", linewidth = 0.25) +
    geom_point(data = stop_pts, aes(level, y), shape = 21, fill = "#FFFFFF", colour = "#94A3B8", size = 0.7, stroke = 0.3) +
    geom_ribbon(data = cur, aes(level, ymin = lo, ymax = hi), fill = blend_hex(COL, 0.35)) +
    geom_line(data = cur, aes(level, y), colour = COL, linewidth = 0.65) +
    geom_point(data = cur[level != 0], aes(level, y), colour = COL, size = 0.95, stroke = 0) +
    geom_point(data = cur[level == 0], aes(level, y), shape = 21, fill = "#FFFFFF", colour = COL, size = 0.95, stroke = 0.4) +
    rep_lab(labR, 1) + rep_lab(labL, -1) +
    annotate("text", x = c(-3, 3), y = YT * 1.06, label = c("Lowered", "Raised"), vjust = 0, family = "Arial", size = 5.2 / .pt, colour = "#7A7A7A") +
    scale_x_continuous(breaks = c(-6, -4, -2, 0, 2, 4, 6), labels = function(z) ifelse(z > 0, paste0("+", z), mns(as.character(z))), limits = c(-10.4, 10.6), expand = c(0, 0)) +
    scale_y_continuous(labels = function(z) mns(format(z, trim = TRUE))) +
    labs(x = "Input change in RB (bins)", y = "RB identity readout change (×10⁻⁴)") + th + theme(plot.margin = margin(3, .8, .6, .6, "mm"))
  stem <- "Fig3j"
  wt(ab, paste0(stem, "_drawn.tsv"))
  wt(a[order(gene, level), .(gene, level, donors = n_donors, cells = n_hit_cells, achieved_change_mean = achieved_delta_mean, share_of_cells_at_the_limit = saturation_fraction,
                             identity_readout_change_x1e4 = y, named_at_the_left = gene %in% labL$gene, named_at_the_right = gene %in% labR$gene)], paste0(stem, "_curves_20_genes.tsv"))
  numbers <- c(sprintf("ABCC8, level %+d: %.3f (%.3f to %.3f) x 1e-4", as.integer(ab$level), ab$within * 1e4, ab$within_ci_low * 1e4, ab$within_ci_high * 1e4),
               sprintf("ABCC8: donors %s; cells %s; levels whose interval excludes 0: %s", paste(unique(ab$n_donors[!is.na(ab$n_donors)]), collapse = "/"),
                       paste(unique(ab$n_hit_cells[!is.na(ab$n_hit_cells)]), collapse = "/"),
                       paste(sprintf("%+d", as.integer(ab[level != 0 & (within_ci_low > 0 | within_ci_high < 0)]$level)), collapse = " ")),
               sprintf("20 genes; all three lowered levels drawn for every gene; raised levels drawn up to +6 for %d genes, up to +2 for %s, none for %s",
                       a[level == 6, .N], paste(last[level == 2]$gene, collapse = ", "), paste(last[level == 0]$gene, collapse = ", ")),
               sprintf("levels not drawn (share of cells at the bin limit above 0.5): %s", paste(sprintf("%s %s (%s)", dropped$gene, dropped$levels, dropped$saturated), collapse = "; ")),
               sprintf("named at the right end: %s; at the left end: %s", paste(labR$gene, collapse = ", "), paste(labL$gene, collapse = ", ")))
  save_r_panel(pj, stem, W, H, OUT, provenance = prov("panel j"))
  LOG$j <- list(numbers = numbers, levels_not_drawn = dropped)
}

jsonlite::write_json(LOG, file.path(DOUT, sprintf("Fig3_log_%s.json", paste(only, collapse = ""))), auto_unbox = TRUE, pretty = TRUE, digits = NA)
cat("FIG3 f j DONE\n")
