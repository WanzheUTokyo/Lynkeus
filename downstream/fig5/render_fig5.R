#!/usr/bin/env Rscript
# Figure 5, panels b to g.
#   b  enrichment scores of oxidative phosphorylation and cytoplasmic translation across major classes, with the number of age-associated genes
#   c  age coefficient against significance for the genes tested in retinal ganglion cells
#   d  enrichment curves of the strongest falling and rising pathway in retinal ganglion cells
#   e  mean expression of the translation genes in retinal ganglion cells against donor age
#   f  similarity of the major classes in the age coefficients of the members of the two programmes
#   g  percentiles of the representation shift after zeroing the age-declining members, among genes of matched input frequency

HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(HERE, "..", "common", "lynkeus_common.R"))
suppressPackageStartupMessages({ library(patchwork) })
C7 <- rel_path("analyses/ageing"); C6 <- rel_path("analyses/perturbation_derived_statistics")
DIN <- rel_path("analyses/figure_inputs/Figure5/data"); OLD <- rel_path("analyses/figure_inputs/Figure5/base")
DAT <- src_path("Fig5"); dir.create(DAT, showWarnings = FALSE, recursive = TRUE); OUT <- NULL
NEW <- c(b = "c", c = "d", d = "e", e = "f", f = "g", g = "h2")
only <- unname(NEW[vapply(names(NEW), want, TRUE)])
SCRIPT <- "fig5/render_fig5.R"
MID <- "#9A9A9A"; FS <- 5.2
PW <- list(); PH <- list()
for (k in names(NEW)) { s <- panel_size(paste0("Fig5", k)); PW[[NEW[[k]]]] <- s[["W"]]; PH[[NEW[[k]]]] <- s[["H"]] }
PROV <- list(); LOG <- list()
panel <- function(id, expr) tryCatch(expr, error = function(e) { cat(sprintf("PANEL %s FAILED: %s\n", id, conditionMessage(e))); LOG[[paste0("failed_", id)]] <<- conditionMessage(e) })
prov <- function(fn) list(script = SCRIPT, panel = fn)
wt <- function(d, n) { tmp <- file.path(DAT, paste0(".", n, ".tmp")); fwrite(d, tmp, sep = "\t", na = "NA"); stopifnot(file.rename(tmp, file.path(DAT, n))) }
mns <- function(s) gsub("-", "−", s, fixed = TRUE)                 # typographic minus
COL19 <- eye_set("broad19"); LAB19 <- eye_labels("broad19")
UP <- eye_col("direction", "up"); DN <- eye_col("direction", "down"); NSG <- eye_col("direction", "ns")
RGCC <- unname(COL19[["RGC"]])
cov <- fread(file.path(C7, "c7_class_coverage.tsv"))
stopifnot(nrow(cov) == 19, sum(cov$status == "COMPUTED") == 18, all(cov$majorclass %in% names(COL19)))
CLS_POST <- intersect(names(COL19), cov[status == "COMPUTED" & segment == "posterior"]$majorclass)
CLS_ANT <- intersect(names(COL19), cov[status == "COMPUTED" & segment == "anterior"]$majorclass)
CLS18 <- c(CLS_POST, CLS_ANT)
stopifnot(length(CLS_POST) == 9, length(CLS_ANT) == 9)
NOT_DRAWN <- cov[status != "COMPUTED"]$majorclass
stopifnot(identical(NOT_DRAWN, "RPE"))

seg_cross <- function(ax, ay, bx, by, cx, cy, dx, dy) {          # proper intersections of segment AB with segments CD (vectorised)
  o <- function(px, py, qx, qy, rx, ry) sign((qx - px) * (ry - py) - (qy - py) * (rx - px))
  sum(o(ax, ay, bx, by, cx, cy) * o(ax, ay, bx, by, dx, dy) < 0 & o(cx, cy, dx, dy, ax, ay) * o(cx, cy, dx, dy, bx, by) < 0)
}
place_labels <- function(px, py, w, h, ox, oy, orad, xlim, ylim, pad = .45, dists = c(0, 1.2, 2.6, 4.4, 6.5), cross_w = 0, up_w = 0, amb_w = 0, lead_cross_w = 0) {
  amb <- rep(FALSE, length(px))
  n <- length(px); cx <- rep(NA_real_, n); cy <- rep(NA_real_, n); used <- rep(NA_real_, n)
  crowd <- vapply(seq_len(n), function(i) sum((ox - px[i])^2 + (oy - py[i])^2 < 6^2), 0)
  placed <- list(); legs <- list(x0 = numeric(0), y0 = numeric(0), x1 = numeric(0), y1 = numeric(0))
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
      c_lead <- 0
      if (lead_cross_w > 0) {
        tt <- seq(0.05, 0.95, length.out = 25)
        if (d > 1.0) {                       # this candidate's leader vs placed leaders and placed labels
          if (length(legs$x0)) c_lead <- c_lead + seg_cross(px[i], py[i], x, y, legs$x0, legs$y0, legs$x1, legs$y1)
          if (length(placed)) { sxp <- px[i] + tt * (x - px[i]); syp <- py[i] + tt * (y - py[i])
            c_lead <- c_lead + sum(vapply(placed, function(b) any(sxp > b[1] & sxp < b[2] & syp > b[3] & syp < b[4]), logical(1))) }
        }
        if (length(legs$x0)) for (s in seq_along(legs$x0)) {   # placed leaders passing under this candidate's label
          sx2 <- legs$x0[s] + tt * (legs$x1[s] - legs$x0[s]); sy2 <- legs$y0[s] + tt * (legs$y1[s] - legs$y0[s])
          c_lead <- c_lead + any(sx2 > x0 & sx2 < x1 & sy2 > y0 & sy2 < y1)
        }
      }
      cost <- 1000 * (c_pts + c_lab) + 1e5 * c_out + d + .05 * (gy < 0) + cross_w * c_cross + up_w * (1 - gy) / 2 + amb_w * is_amb + lead_cross_w * c_lead
      if (cost < best[1]) best_amb <- is_amb
      if (cost < best[1]) best <- c(cost, x, y, d)
    }
    cx[i] <- best[2]; cy[i] <- best[3]; used[i] <- best[4]
    amb[i] <- best_amb
    if (lead_cross_w > 0 && best[4] > 1.0) { legs$x0 <- c(legs$x0, px[i]); legs$y0 <- c(legs$y0, py[i]); legs$x1 <- c(legs$x1, cx[i]); legs$y1 <- c(legs$y1, cy[i]) }
    placed[[length(placed) + 1]] <- c(cx[i] - w[i] / 2 - pad / 2, cx[i] + w[i] / 2 + pad / 2, cy[i] - h[i] / 2 - pad / 2, cy[i] + h[i] / 2 + pad / 2)
    if (best[1] >= 1000) message(sprintf("place_labels: label %d keeps an overlap (cost %.1f)", i, best[1]))
  }
  data.frame(cx = cx, cy = cy, dist = used, ambiguous = amb, cost = NA_real_)
}
txt_w_mm <- function(s, pt, italic = FALSE, bold = FALSE) systemfonts::string_width(s, family = "Arial", italic = italic, weight = if (bold) "bold" else "normal", size = pt, res = 72) / 72 * 25.4
gt_panel_mm <- function(p, w_mm, h_mm) {
  tf <- tempfile(fileext = ".svg")
  svglite::svglite(tf, width = w_mm / 25.4, height = h_mm / 25.4, pointsize = 6, system_fonts = list(sans = "Arial", serif = "Arial", mono = "Arial"))
  on.exit({ invisible(grDevices::dev.off()); unlink(tf) })
  g <- ggplot2::ggplotGrob(p)
  ws <- .eye_units_mm(g$widths, w_mm, TRUE); hs <- .eye_units_mm(g$heights, h_mm, FALSE)
  L <- g$layout[grepl("^panel", g$layout$name), ][1, ]
  c(x0 = sum(ws[seq_len(L$l - 1)]), x1 = sum(ws[seq_len(L$r)]), y0 = sum(hs[seq_len(L$t - 1)]), y1 = sum(hs[seq_len(L$b)]),
    w = sum(ws[L$l:L$r]), h = sum(hs[L$t:L$b]))
}
grid_obst <- function(x0, x1, y0, y1, step = .5) { g <- CJ(gx = seq(x0, x1, by = step), gy = seq(y0, y1, by = step)); list(x = g$gx, y = g$gy) }

# ======================================================================================================================= c
if ("c" %in% only) panel("c", {
  suppressPackageStartupMessages(library(scatterplot3d))
  W <- PW[["c"]]; H <- PH[["c"]]
  b <- fread(file.path(C7, "c7_5b_translation_oxphos_NES.tsv"))
  ps <- fread(file.path(C7, "c7_probe_sensitivity.tsv"))[programme == "oxphos"]
  stopifnot(nrow(b) == 18, setequal(b$majorclass, CLS18), nrow(ps) == 18, setequal(ps$majorclass, CLS18))
  b <- merge(b, ps[, .(majorclass, q_main, q_with_MT = q_probes5_with_MT, q_no_MT = q_probes4_no_MT, sig_main, sig_with_MT, sig_no_MT)], by = "majorclass")
  stopifnot(max(abs(b$q_main - b$q_OX) / b$q_OX) < 1e-9, all(b$sig_main == (b$q_OX < .05)), all(b$ox_sig == b$sig_main))
  b[, robust := sig_main & sig_with_MT & sig_no_MT]
  stopifnot(setequal(b[robust == TRUE]$majorclass, c("AC", "BC", "Cone", "HC", "Rod", "CB_PCE")))
  b <- merge(b, cov[, .(majorclass, n_age = n_age_genes_q05)], by = "majorclass"); stopifnot(nrow(b) == 18, !anyNA(b$n_age), all(b$n_age > 0))
  b[, lab := unname(LAB19[majorclass])]; b[, col := unname(COL19[majorclass])]; b[, shp := ifelse(segment == "posterior", 21, 24)]
  setorder(b, -NES_TR, NES_OX)                                              # the classes at the back first: a symbol in front is drawn over one behind it
  XL <- c(-3.5, 0); YL <- c(-4, -1.5); ZMAX <- 700; zz <- function(n) sqrt(n / ZMAX)   # x = OXPHOS NES (the wider spread, along the page), depth = translation NES, height = number of genes on a square-root axis (0 to 700)
  stopifnot(min(b$NES_OX) > XL[1], max(b$NES_OX) < XL[2], min(b$NES_TR) > YL[1], max(b$NES_TR) < YL[2], max(b$n_age) < ZMAX)
  CXT <- 5 / 6; MC <- 0.85; RAD <- 0.9; AXC <- "#475569"; FLOOR <- "#F5F7FA"; POS <- NULL
  KL <- c("Retina", "Anterior segment", "Filled: OXPHOS q < 0.05 in both models"); KX2 <- 2.9 + txt_w_mm(KL[1], 5.0) + 3.4        # key in two rows along the top; KX2: where the second entry of the first row begins
  KWID <- max(KX2 + 1.7 + txt_w_mm(KL[2], 5.0), 2.9 + txt_w_mm(KL[3], 5.0)) + 0.6; KHGT <- 2 * 2.15 + 0.8
  draw_c <- function() {
    par(family = "Arial", ps = 6, xpd = NA); LMM <- par("csi") * 25.4                  # height of one margin line in mm: the margins below are given in mm
    s3 <- scatterplot3d::scatterplot3d(x = XL, y = YL, z = c(0, 1), type = "n", angle = 40, scale.y = 0.5, box = FALSE, grid = FALSE, col.axis = AXC,
                                        xlim = XL, ylim = YL, zlim = c(0, 1), xlab = "", ylab = "", zlab = "", tick.marks = FALSE, label.tick.marks = FALSE, lab = c(7, 5), lab.z = 5,
                                        mar = c(6.4, 8.2, 2.6, 10.6) / LMM)
    cv <- s3$xyz.convert; n <- nrow(b)
    dx <- function(mm) mm / 25.4 * diff(par("usr")[1:2]) / par("pin")[1]; dy <- function(mm) mm / 25.4 * diff(par("usr")[3:4]) / par("pin")[2]
    mmx <- function(u) grconvertX(u, "user", "inches") * 25.4; mmy <- function(u) grconvertY(u, "user", "inches") * 25.4
    ux <- function(mm) grconvertX(mm / 25.4, "inches", "user"); uy <- function(mm) grconvertY(mm / 25.4, "inches", "user")
    f1 <- cv(XL[1], YL[1], 0); f2 <- cv(XL[2], YL[1], 0); f3 <- cv(XL[1], YL[2], 0); f4 <- cv(XL[2], YL[2], 0)      # front left, front right, back left, back right
    polygon(c(f1$x, f2$x, f4$x, f3$x), c(f1$y, f2$y, f4$y, f3$y), col = FLOOR, border = NA)
    segments(c(f1$x, f3$x), c(f1$y, f3$y), c(f3$x, f4$x), c(f3$y, f4$y), col = "#C3CEE2", lwd = 0.5)
    segments(c(f1$x, f2$x), c(f1$y, f2$y), c(f2$x, f4$x), c(f2$y, f4$y), col = AXC, lwd = 0.75)                     # the two near edges again, over the ground
    BX <- list()                                                             # the box of every text written here, in mm: the class names keep off them
    tt <- function(xu, yu, lab, adj = c(0.5, 0.5), srt = 0, cex = CXT, col = "#222222") {
      text(xu, yu, lab, adj = adj, srt = srt, cex = cex, col = col); xu <- rep_len(xu, length(lab)); yu <- rep_len(yu, length(lab))
      for (i in seq_along(lab)) { ln <- strsplit(lab[i], "\n", fixed = TRUE)[[1]]; w <- max(txt_w_mm(ln, 6 * cex)); h <- 2.0 * length(ln) * cex / CXT; a <- srt * pi / 180
        cx <- mmx(xu[i]) + (if (srt == 0) (0.5 - adj[1]) * w else 0); cy <- mmy(yu[i]); bw <- abs(w * cos(a)) + abs(h * sin(a)); bh <- abs(w * sin(a)) + abs(h * cos(a))
        BX[[length(BX) + 1L]] <<- c(cx - bw / 2 - 0.2, cx + bw / 2 + 0.2, cy - bh / 2 - 0.2, cy + bh / 2 + 0.2) } }
    # tick marks, tick numbers and axis names
    tx <- seq(XL[1], XL[2], 0.5); q <- cv(tx, rep(YL[1], length(tx)), rep(0, length(tx))); segments(q$x, q$y, q$x, q$y - dy(0.7), col = AXC, lwd = 0.5); tt(q$x, q$y - dy(2.1), mns(format(tx, nsmall = 1)))
    ty <- c(-4, -3, -2); q <- cv(rep(XL[2], 3), ty, rep(0, 3)); segments(q$x, q$y, q$x + dx(0.7), q$y, col = AXC, lwd = 0.5); tt(q$x + dx(1.3), q$y - dy(0.2), mns(as.character(ty)), adj = c(0, 0.5))
    tz <- c(0, 50, 200, 400, 600); q <- cv(rep(XL[1], length(tz)), rep(YL[1], length(tz)), zz(tz)); segments(q$x, q$y, q$x - dx(0.7), q$y, col = AXC, lwd = 0.5); tt(q$x - dx(1.3), q$y, as.character(tz), adj = c(1, 0.5))
    q <- cv(mean(XL), YL[1], 0); tt(q$x, q$y - dy(4.9), "Oxidative phosphorylation NES (age)", cex = 5.4 / 6, col = "#111111")
    ang <- atan2(mmy(f4$y) - mmy(f2$y), mmx(f4$x) - mmx(f2$x)) * 180 / pi
    tt((f2$x + f4$x) / 2 + dx(6.2), (f2$y + f4$y) / 2 - dy(4.0), "Cytoplasmic translation\nNES (age)", srt = ang, cex = 5.4 / 6, col = "#111111")
    q <- cv(XL[1], YL[1], 0.5); tt(q$x - dx(6.6), q$y, "Age-associated genes (√ scale)", srt = 90, cex = 5.4 / 6, col = "#111111")
    # key in two rows in the upper right corner, above the classes with few genes
    kx0 <- W - 1.0 - KWID; ky1 <- H - 0.6; kyy <- ky1 - 0.4 - (1:2 - 0.5) * 2.15                 # the key ends at the right edge of the panel
    points(ux(kx0 + 1.2), uy(kyy[1]), pch = 21, cex = 0.8, bg = "#FFFFFF", col = "#5B636E", lwd = 0.8); points(ux(kx0 + KX2), uy(kyy[1]), pch = 24, cex = 0.8, bg = "#FFFFFF", col = "#5B636E", lwd = 0.8)
    points(ux(kx0 + 1.2), uy(kyy[2]), pch = 21, cex = 0.8, bg = "#7A828C", col = "#202020", lwd = 0.5)
    text(ux(kx0 + c(2.9, KX2 + 1.7, 2.9)), uy(kyy[c(1, 1, 2)]), KL, adj = c(0, 0.5), cex = CXT, col = "#222222")
    # names: the nearest free place beside the top of the stem.  Obstacles: the stems, the vertical axis, the four edges of the floor, the key, every text above and the other names.  A leader may pass
    # behind the stem of another class (at a cost): the leaders are drawn first, the stems and the symbols over them.
    p0 <- cv(b$NES_OX, b$NES_TR, rep(0, n)); p1 <- cv(b$NES_OX, b$NES_TR, zz(b$n_age))
    PX <- mmx(p1$x); PY <- mmy(p1$y); FX <- mmx(p0$x); FY <- mmy(p0$y)
    line_pts <- function(ax, ay, bx, by, own, r = 0.25) { L <- sqrt((bx - ax)^2 + (by - ay)^2); t <- seq(0, 1, length.out = max(2, ceiling(L / 0.3) + 1)); data.table(x = ax + t * (bx - ax), y = ay + t * (by - ay), r = r, own = own) }
    st <- rbindlist(lapply(seq_len(n), function(i) line_pts(FX[i], FY[i], PX[i], PY[i], i)))
    za <- cv(XL[1], YL[1], 0); zb <- cv(XL[1], YL[1], 1)
    ed <- rbind(line_pts(mmx(za$x), mmy(za$y), mmx(zb$x), mmy(zb$y), 0L), line_pts(mmx(f1$x), mmy(f1$y), mmx(f2$x), mmy(f2$y), 0L), line_pts(mmx(f2$x), mmy(f2$y), mmx(f4$x), mmy(f4$y), 0L),
                line_pts(mmx(f1$x), mmy(f1$y), mmx(f3$x), mmy(f3$y), 0L), line_pts(mmx(f3$x), mmy(f3$y), mmx(f4$x), mmy(f4$y), 0L))
    ed[, free := TRUE]; st[, free := FALSE]                                  # the edges of the floor: no name on them, a leader may cross them
    bx <- do.call(rbind, BX); rects <- data.frame(x0 = c(0, kx0 - 0.4, bx[, 1]), x1 = c(4.5, kx0 + KWID + 0.4, bx[, 2]), y0 = c(H - 4.5, ky1 - KHGT, bx[, 3]), y1 = c(H, H, bx[, 4]))
    pl <- place_point_labels(PX, PY, txt_w_mm(b$lab, 5.0), 1.9, rep(RAD, n), c(0.5, W - 0.5), c(0.5, H - 0.5), circles = as.data.frame(rbind(st, ed)), rects = rects,
                             dists = c(0, 0.5, 1.0, 1.6, 2.4, 3.4, 4.6, 6.0, 7.8, 10, 12.5, 15, 18, 21), cross_w = 3)
    ld <- which(pl$lead); if (length(ld)) segments(ux(pl$lx0[ld]), uy(pl$ly0[ld]), ux(pl$lx1[ld]), uy(pl$ly1[ld]), col = "#8A8A8A", lwd = 0.5)
    segments(p0$x, p0$y, p1$x, p1$y, col = b$col, lwd = 1.0)
    points(p0$x, p0$y, pch = 16, cex = 0.28, col = b$col)                    # the foot of the stem on the floor
    points(p1$x, p1$y, pch = b$shp, cex = MC, bg = ifelse(b$robust, b$col, "#FFFFFF"), col = ifelse(b$robust, "#202020", b$col), lwd = ifelse(b$robust, 0.5, 0.85))
    text(ux(pl$cx), uy(pl$cy), b$lab, cex = CXT, col = "#222222")
    POS <<- list(top_x_mm = PX, top_y_mm = PY, foot_x_mm = FX, foot_y_mm = FY, hard = pl$hard, gap = pl$gap, lead = pl$lead, key_box = c(kx0 - 0.4, H - ky1, kx0 + KWID + 0.4, H - (ky1 - KHGT)),
                 axis_mm = c(x = mmx(f2$x) - mmx(f1$x), depth_dx = mmx(f3$x) - mmx(f1$x), depth_dy = mmy(f3$y) - mmy(f1$y), z = mmy(zb$y) - mmy(za$y), left = mmx(f1$x), bottom = mmy(f1$y)))
  }
  numbers <- sprintf("%s: translation NES %.2f (q %.2g), OXPHOS NES %.2f (q %.2g; with technical covariates q %.2g / %.2g) -> %s; %d age-associated genes", b$majorclass, b$NES_TR, b$q_TR,
                     b$NES_OX, b$q_OX, b$q_with_MT, b$q_no_MT, ifelse(b$robust, "filled", "open"), b$n_age)
  PROV$c <- prov("panel b")
  save_r_panel(draw_c, "Fig5b", W, H, OUT, pointsize = 6, legend_boxes_mm = list(c(W - 1.4 - KWID, 0.6, W - 0.6, 0.6 + KHGT)), provenance = PROV$c)
  stopifnot(!is.null(POS)); if (any(POS$hard > 0)) cat("NAMES WITHOUT A FREE PLACE:", paste(b$lab[POS$hard > 0], collapse = ", "), "\n")
  cat("5b axes on the page (mm):", paste(names(POS$axis_mm), round(POS$axis_mm, 1), collapse = "  "), "| names with a leader:", paste(b$lab[POS$lead], collapse = ", "), "\n")
  b[, `:=`(top_x_mm = POS$top_x_mm, top_y_mm = POS$top_y_mm, foot_x_mm = POS$foot_x_mm, foot_y_mm = POS$foot_y_mm)]
  wt(b[, .(majorclass, segment, NES_TR, NES_OX, q_TR, q_OX, q_with_MT, q_no_MT, sig_main, sig_with_MT, sig_no_MT, robust, age_associated_genes = n_age, stem_height_share_of_the_axis = round(zz(n_age), 6), lab,
           stem_top_x_mm = round(top_x_mm, 3), stem_top_y_mm = round(top_y_mm, 3), stem_foot_x_mm = round(foot_x_mm, 3), stem_foot_y_mm = round(foot_y_mm, 3))], "Fig5b_nes_scatter.tsv")
  LOG$c <- list(robust = b[robust == TRUE]$majorclass, leaders = b$majorclass[POS$lead], max_label_dist = max(POS$gap), key_box_mm = POS$key_box, axis_mm = as.list(POS$axis_mm))
})

if ("d" %in% only) panel("d", {
  W <- PW[["d"]]; H <- PH[["d"]]
  r <- fread(file.path(C7, "c7_5c_RGC_age_genes.tsv"))
  setnames(r, c("programme", "age_coef_log2CPM_per_year"), c("prog", "logFC"))
  PROG_COL <- c("Cytoplasmic translation" = eye_ramp("ramp_expression")[4], "Oxidative phosphorylation" = eye_ramp("ramp_score")[3])
  stopifnot(nrow(r) == 7088, all(is.finite(r$q)), setequal(unique(r$prog), c("Other genes", names(PROG_COL))))
  r[, nlq := -log10(q)]
  rk <- r[prog %in% names(PROG_COL)][order(prog, q, -abs(logFC))]; rk[, rank := seq_len(.N), by = prog]
  lab_prog <- rk[rank <= 2]$gene
  stopifnot(setequal(lab_prog, c("RPS27", "RPL32", "SNCA", "TMEM135")))
  oth <- r[prog == "Other genes"]
  lab_dn <- oth[logFC < 0][order(q, -abs(logFC))]$gene[1:3]; lab_up <- oth[logFC > 0][order(q, -abs(logFC))]$gene[1:3]
  lab_oth <- c(lab_dn, lab_up)
  stopifnot(length(unique(lab_oth)) == 6, all(oth[gene %in% lab_oth]$q < .05))
  nneg <- r[q < .05 & logFC < 0, .N]; npos <- r[q < .05 & logFC > 0, .N]
  stopifnot(nneg == 374, npos == 274)
  xr <- max(abs(quantile(r$logFC, c(.0005, .9995)))) * 1.05; r[, x_plot := pmax(pmin(logFC, xr), -xr)]; ymax <- max(r$nlq) * 1.17
  bg <- r[prog == "Other genes" & !(gene %in% lab_oth)]; fg <- r[prog != "Other genes"][order(prog)]
  r[, labtype := fifelse(gene %in% lab_prog, "prog", fifelse(gene %in% lab_oth, "other", "none"))]
  base_d <- function(lab_layers = list()) ggplot() +
    geom_hline(yintercept = -log10(.05), linewidth = .3, colour = "#8A8A8A", linetype = "22") + geom_vline(xintercept = 0, linewidth = .25, colour = "#B5B5B5") +
    geom_point(data = bg, aes(x_plot, nlq), colour = blend_hex("#C9CDD1", .8), size = .32, stroke = 0) +
    geom_point(data = fg, aes(x_plot, nlq, fill = prog), shape = 21, colour = "white", stroke = .22, size = 1.15) +
    lab_layers[["seg"]] +
    geom_point(data = r[labtype == "other"], aes(x_plot, nlq), shape = 21, fill = "#C9CDD1", colour = "#4A4A4A", stroke = .4, size = 1.3) +
    geom_point(data = r[labtype == "prog"], aes(x_plot, nlq, fill = prog), shape = 21, colour = "#111111", stroke = .45, size = 1.55) +
    lab_layers[["txt"]] + lab_layers[["key"]] +
    annotate("text", x = -xr * .985, y = ymax, label = sprintf("%s lower with age", format(nneg, big.mark = ",")), hjust = 0, vjust = 1, size = 5.2 / .pt, family = "Arial", colour = "#444444") +
    annotate("text", x = xr * .985, y = ymax, label = sprintf("%s higher with age", format(npos, big.mark = ",")), hjust = 1, vjust = 1, size = 5.2 / .pt, family = "Arial", colour = "#444444") +
    annotate("text", x = xr * .985, y = -log10(.05) + .07 * ymax / 4.5, label = "q = 0.05", hjust = 1, vjust = 0, size = 5.0 / .pt, family = "Arial", colour = "#6A6A6A") +
    scale_fill_manual(values = PROG_COL, guide = "none") +
    scale_x_continuous(breaks = c(-0.02, -0.01, 0, 0.01, 0.02), labels = c("−0.02", "−0.01", "0", "0.01", "0.02"), expand = c(0, 0)) +
    scale_y_continuous(expand = c(0, 0)) +
    coord_cartesian(xlim = c(-xr, xr), ylim = c(0, ymax), clip = "off") +
    labs(x = "Age coefficient in RGC (log2 CPM per year)", y = "−log10 q") +
    theme_eye() + theme(axis.text = element_text(size = 5.2), axis.title = element_text(size = 5.6), plot.margin = margin(3.0, 1.0, 0.6, 0.6, "mm"))
  pm <- gt_panel_mm(base_d(), W, H)
  sxm <- function(v) (v + xr) / (2 * xr) * pm[["w"]]; sym <- function(v) v / ymax * pm[["h"]]
  ux <- function(mm) -xr + mm / pm[["w"]] * 2 * xr; uy <- function(mm) mm / pm[["h"]] * ymax
  # hand-drawn programme key under the left count text (mm from the top-left of the plot area)
  KL <- c("Programme member", "Cytoplasmic translation", "Oxidative phosphorylation")
  klh <- 2.1; ktop <- 2.6
  kyy <- pm[["h"]] - ktop - (seq_along(KL) - 0.5) * klh
  key_w <- 0.6 + 2.0 + max(txt_w_mm(KL[-1], 5.0), txt_w_mm(KL[1], 5.2, bold = TRUE) - 2.0) + 0.5; key_h <- ktop + length(KL) * klh + 0.3
  KP <- data.table(x = ux(0.6 + 0.8), y = uy(kyy[2:3]), fill = unname(PROG_COL))
  key_layers <- list(
    geom_point(data = KP, aes(x = x, y = y, fill = I(fill)), shape = 21, colour = "white", stroke = .22, size = 1.6, inherit.aes = FALSE),
    annotate("text", x = ux(0.6), y = uy(kyy[1]), label = KL[1], hjust = 0, vjust = 0.5, size = 5.2 / .pt, family = "Arial", fontface = "bold", colour = INK),
    annotate("text", x = ux(0.6 + 2.0), y = uy(kyy[2:3]), label = KL[2:3], hjust = 0, vjust = 0.5, size = 5.0 / .pt, family = "Arial", colour = INK))
  r[, `:=`(px = sxm(x_plot), py = sym(nlq))]
  rl <- r[labtype != "none"]
  orad <- ifelse(r$labtype == "prog", 1.15, ifelse(r$labtype == "other", 1.30, ifelse(r$prog == "Other genes", .22, .62)))
  hx <- seq(0, pm[["w"]], by = .5); vy <- seq(0, pm[["h"]], by = .5)
  wl <- txt_w_mm(sprintf("%s lower with age", format(nneg, big.mark = ",")), 5.2); wr <- txt_w_mm(sprintf("%s higher with age", format(npos, big.mark = ",")), 5.2); wq <- txt_w_mm("q = 0.05", 5.0)
  o_cl <- grid_obst(0, wl + 0.4, pm[["h"]] - 2.3, pm[["h"]]); o_cr <- grid_obst(pm[["w"]] - wr - 0.4, pm[["w"]], pm[["h"]] - 2.3, pm[["h"]])
  o_k <- grid_obst(0, key_w, pm[["h"]] - key_h, pm[["h"]]); yq <- sym(-log10(.05)); o_q <- grid_obst(pm[["w"]] - wq - 0.4, pm[["w"]], yq, yq + 2.2)
  obx <- c(r$px, hx, rep(sxm(0), length(vy)), o_cl$x, o_cr$x, o_k$x, o_q$x)
  oby <- c(r$py, rep(yq, length(hx)), vy, o_cl$y, o_cr$y, o_k$y, o_q$y)
  obr <- c(orad, rep(.3, length(hx) + length(vy)), rep(.3, length(o_cl$x) + length(o_cr$x) + length(o_k$x) + length(o_q$x)))
  pl <- place_labels(rl$px, rl$py, txt_w_mm(rl$gene, 5.2, italic = TRUE), rep(2.0, nrow(rl)), obx, oby, obr, c(0, pm[["w"]]), c(0, pm[["h"]]),
                     dists = c(0, 1.2, 2.6, 4.4, 6.5, 9, 12), cross_w = .8, up_w = 1, lead_cross_w = 30)
  rl[, `:=`(lx_d = ux(pl$cx), ly_d = uy(pl$cy), ld = pl$dist)]
  rl[, tcol := ifelse(labtype == "prog", "#111111", "#4A4A4A")]
  pd <- base_d(list(seg = geom_segment(data = rl[ld > 1.0], aes(x = x_plot, y = nlq, xend = lx_d, yend = ly_d), linewidth = .25, colour = "#444444"),
                    txt = geom_label(data = rl, aes(x = lx_d, y = ly_d, label = gene, colour = I(tcol)), family = "Arial", fontface = "italic", size = 5.2 / .pt,
                                     fill = "white", linewidth = 0, label.r = unit(0, "lines"), label.padding = unit(.15, "mm")),
                    key = key_layers))
  key_box <- list(c(pm[["x0"]] + 0.2, pm[["y0"]] + ktop - 0.2, pm[["x0"]] + key_w, pm[["y0"]] + key_h))
  wt(rl[, .(gene, prog, labtype, logFC, q, nlq, x_plot, lx_d, ly_d, ld)], "Fig5c_labels.tsv")
  numbers <- c(sprintf("RGC: %d genes tested, %d with q < 0.05 (%d lower, %d higher with age)", nrow(r), nneg + npos, nneg, npos),
               sprintf("%s (%s): coef %+.4f log2 CPM / year, q %.2g", rl$gene, ifelse(rl$labtype == "prog", rl$prog, "outside the programmes"), rl$logFC, rl$q))
  PROV$d <- prov("panel c")
  save_r_panel(pd, "Fig5c", W, H, OUT, legend_boxes_mm = key_box, provenance = PROV$d)
  LOG$d <- list(lab_prog = lab_prog, lab_dn = lab_dn, lab_up = lab_up, xr = xr, panel_mm = pm)
})

if ("e" %in% only) panel("e", {
  suppressPackageStartupMessages(library(fgsea))
  W <- PW[["e"]]; H <- PH[["e"]]
  SE <- fread(file.path(DIN, "5e_selection.tsv"))
  stopifnot(nrow(SE) >= 1, SE$role[1] == "falling", !("GO:0006119" %in% SE$pathway))
  de <- fread(file.path(C7, "classes/RGC/DE_age.tsv"))
  ranked <- de$t; names(ranked) <- de$gene; ranked <- ranked[is.finite(ranked)]; ranked <- ranked[order(-ranked, names(ranked))]
  stopifnot(length(ranked) == 7088, !anyDuplicated(names(ranked)))
  map <- fread(file.path(C7, "classes/RGC/GO_BP_tested_gene_mapping.tsv"))
  NR <- length(ranked)
  curves <- list()
  make_enr_panel <- function(row, line_col, show_xlab) {
    set <- unique(map[GOALL == row$pathway]$SYMBOL)
    stopifnot(length(intersect(set, names(ranked))) == row$size)
    ep <- fgsea::plotEnrichment(set, ranked)
    gb <- ggplot_build(ep)$data
    curve_df <- as.data.table(gb[[1]])[, .(x, y)]; ticks_df <- as.data.table(gb[[2]])[, .(x)]
    es_curve <- curve_df$y[which.max(abs(curve_df$y))]
    stopifnot(abs(es_curve - row$ES) < 1e-6, nrow(ticks_df) == row$size)
    curves[[row$role]] <<- list(curve = curve_df[, .(role = row$role, pathway = row$pathway, x, y)], ticks = ticks_df[, .(role = row$role, pathway = row$pathway, x)], es_curve = es_curve)
    nes_v <- row$NES_main
    ln <- strwrap(paste0(toupper(substr(row$term, 1, 1)), substring(row$term, 2)), width = 34)      # GO BP name, first letter capitalised as in panels a-c
    yr <- range(curve_df$y); span_y <- max(diff(yr), 0.20)
    tk_h <- 0.13 * span_y; y_tk0 <- yr[1] - 1.35 * tk_h
    LH <- 0.17 * span_y
    head_room <- (length(ln) + 1) * LH + 0.10 * span_y
    if (nes_v >= 0) { y_top <- yr[2] + head_room; ann_x <- NR * 0.985; ann_hj <- 1 } else { y_top <- max(yr[2], 0) + head_room; ann_x <- NR * 0.02; ann_hj <- 0 }
    y_bot <- y_tk0 - 0.15 * tk_h
    nes_txt <- sprintf("NES = %s | q = %s", mns(sprintf("%+.2f", nes_v)), fmt_sci_q(row$q_main))
    TXT <- data.table(y = y_top - 0.04 * span_y - (seq_len(length(ln) + 1) - 1) * LH, lab = c(ln, nes_txt), ff = c(rep("bold", length(ln)), "plain"))
    ggplot() +
      geom_ribbon(data = curve_df, aes(x = x, ymin = 0, ymax = y), fill = blend_hex(line_col, 0.20), colour = NA) +
      geom_hline(yintercept = 0, linetype = "22", colour = "#64748B", linewidth = 0.25) +
      geom_line(data = curve_df, aes(x = x, y = y), colour = line_col, linewidth = 0.68) +
      geom_segment(data = ticks_df, aes(x = x, xend = x, y = y_tk0, yend = y_tk0 + tk_h), colour = "#222222", linewidth = 0.16) +
      geom_text(data = TXT, aes(x = ann_x, y = y, label = lab, fontface = ff), hjust = ann_hj, vjust = 1, family = "Arial", size = 5.0 / .pt, colour = INK) +
      scale_x_continuous(breaks = c(1, 2000, 4000, 6000), labels = c("1", "2k", "4k", "6k"), expand = c(0.01, 0.02)) +
      scale_y_continuous(limits = c(y_bot, y_top), breaks = function(l) { bb <- pretty(c(min(yr[1], 0), max(yr[2], 0)), n = 3); bb[bb >= y_bot & bb <= y_top] },
                         labels = function(v) mns(format(v, trim = TRUE))) +
      labs(x = if (show_xlab) "RGC genes ranked by age t\n(higher with age → lower with age)" else NULL, y = "Enrichment score") +
      theme_eye() +
      theme(axis.text.x = if (show_xlab) element_text(size = 5.2) else element_blank(), axis.text.y = element_text(size = 5.2),
            axis.title = element_text(size = 5.6, lineheight = 0.95),
            plot.margin = margin(if (show_xlab) 0.8 else 3.0, 1.0, if (show_xlab) 0.6 else 0.4, 0.6, "mm"))
  }
  rows <- split(SE, SE$role)
  p_fall <- make_enr_panel(rows[["falling"]], DN, show_xlab = !("rising" %in% names(rows)))
  pe <- if ("rising" %in% names(rows)) p_fall / make_enr_panel(rows[["rising"]], UP, show_xlab = TRUE) else p_fall
  wt(rbindlist(lapply(curves, `[[`, "curve")), "Fig5d_curves.tsv"); wt(rbindlist(lapply(curves, `[[`, "ticks")), "Fig5d_ticks.tsv")
  numbers <- sprintf("%s: %s %s, NES %.2f, q_family %.2g (with technical covariates q %.2g / %.2g), %d genes in the set; %d of %d RGC GO BP terms pass all three gates (%d falling, %d rising)",
                     SE$role, SE$pathway, SE$term, SE$NES_main, SE$q_main, SE$q_with_MT, SE$q_no_MT, SE$size, SE$n_candidates, SE$n_rgc_terms, SE$n_candidates_neg, SE$n_candidates_pos)
  PROV$e <- prov("panel d")
  save_r_panel(pe, "Fig5d", W, H, OUT, legend_boxes_mm = list(), provenance = PROV$e)
  LOG$e <- list(selected = SE[, .(role, pathway, term, NES_main, q_main, q_with_MT, q_no_MT, ES, size)], es_curve = lapply(curves, `[[`, "es_curve"))
})

if ("f" %in% only) panel("f", {
  W <- PW[["f"]]; H <- PH[["f"]]
  Dd <- fread(file.path(DIN, "5f_donor_values.tsv")); chk <- fromJSON(file.path(DIN, "prep_checks_qf.json"))
  stopifnot(nrow(Dd) == 75, sum(Dd$n_samples >= 2) == 30, sum(Dd$n_samples) == 111, chk$f$refit_max_abs_coef_diff < 1e-6, chk$f$member_genes == 131)
  VAL <- Sys.getenv("FIG5F_VALUE", "value"); stopifnot(VAL %in% c("value", "value_oldd5"))
  Dd[, yv := get(VAL)]
  ngenes <- if (VAL == "value") chk$f$member_genes else length(chk$f$oldd5_genes)
  xr_f <- range(Dd$age) + c(-3, 3); yr_f <- range(Dd$yv) + c(-0.06, 0.32) * diff(range(Dd$yv))
  dens_1d <- function(vv, rng_v) {
    dd <- stats::density(vv, from = rng_v[1], to = rng_v[2], n = 120)
    data.frame(pos = c(rng_v[1], dd$x, rng_v[2]), dens = c(0, dd$y / max(dd$y), 0))
  }
  dt_top <- dens_1d(Dd$age, xr_f); dt_rt <- dens_1d(Dd$yv, yr_f)
  p_top <- ggplot(dt_top, aes(x = pos, y = dens)) +
    geom_ribbon(aes(ymin = 0, ymax = dens), fill = blend_hex("#8C8C8C", 0.30), colour = NA) + geom_line(colour = "#8C8C8C", linewidth = 0.42) +
    scale_x_continuous(limits = xr_f, expand = c(0.02, 0.02)) + scale_y_continuous(limits = c(0, 1.08), expand = c(0, 0)) +
    theme_void(base_family = "Arial") + theme(plot.margin = margin(3.0, 0.2, 0, 0.6, "mm"))
  p_rt <- ggplot(dt_rt, aes(x = pos, y = dens)) +
    geom_ribbon(aes(ymin = 0, ymax = dens), fill = blend_hex(RGCC, 0.30), colour = NA) + geom_line(colour = RGCC, linewidth = 0.42) +
    scale_x_continuous(limits = yr_f, expand = c(0.02, 0.02)) + scale_y_continuous(limits = c(0, 1.08), expand = c(0, 0)) +
    coord_flip() + theme_void(base_family = "Arial") + theme(plot.margin = margin(0.2, 0.8, 2.0, 0, "mm"))
  fit <- lm(yv ~ age, data = Dd)
  xg <- data.frame(age = seq(min(Dd$age), max(Dd$age), length.out = 80))
  pr <- predict(fit, newdata = xg, se.fit = TRUE)
  tq <- stats::qt(0.975, fit$df.residual)
  band <- data.frame(x = xg$age, y = pr$fit, lo = pr$fit - tq * pr$se.fit, hi = pr$fit + tq * pr$se.fit)
  ANN <- c(sprintf("%d donors (%d samples)", nrow(Dd), sum(Dd$n_samples)), sprintf("%d translation genes,", ngenes),
           sprintf("%d lower with age (q < 0.05)", chk$f$member_genes_q05_negative))
  if (VAL != "value") ANN[3] <- "top 5 by q in RGC"
  base_f <- function(ann_layer = NULL) ggplot(Dd, aes(x = age, y = yv)) +
    geom_ribbon(data = band, aes(x = x, ymin = lo, ymax = hi), inherit.aes = FALSE, fill = blend_hex(RGCC, 0.22), colour = NA) +
    geom_line(data = band, aes(x = x, y = y), inherit.aes = FALSE, colour = RGCC, linewidth = 0.65) +
    geom_point(shape = 21, fill = RGCC, colour = "#FFFFFF", size = 1.45, stroke = 0.22) +
    ann_layer +
    scale_x_continuous(limits = xr_f, expand = c(0.02, 0.02)) + scale_y_continuous(limits = yr_f, expand = c(0.02, 0.02), labels = function(v) mns(format(v, trim = TRUE))) +
    labs(x = "Donor age (years)", y = "Translation genes in RGC (log2 CPM,\nadjusted for sex, region and study)") +
    theme_eye() + theme(axis.text = element_text(size = 5.2), axis.title = element_text(size = 5.6, lineheight = 0.95), plot.margin = margin(0.2, 0.2, 0.6, 0.6, "mm"))
  # text corner: first corner whose box holds no point and no band (main panel measured inside the 2 x 2 layout, approx.)
  pmf <- gt_panel_mm(base_f(), W * 5.6 / 6.22, H * 5.6 / 6.22)
  xs <- diff(xr_f) * 1.04 / pmf[["w"]]; ysu <- diff(yr_f) * 1.04 / pmf[["h"]]          # data units per mm (expand 0.02 each side)
  tw <- (max(txt_w_mm(ANN, 5.0)) + 0.8) * 1.25; th <- (length(ANN) * 2.0 + 0.6) * 1.3   # inflated: the main plot is smaller than the estimate
  X0 <- xr_f[1]; X1 <- xr_f[2]; Y0 <- yr_f[1]; Y1 <- yr_f[2]
  corners <- list(tr = c(X1 - tw * xs, X1, Y1 - th * ysu, Y1, 1, 1), bl = c(X0, X0 + tw * xs, Y0, Y0 + th * ysu, 0, 0),
                  tl = c(X0, X0 + tw * xs, Y1 - th * ysu, Y1, 0, 1), br = c(X1 - tw * xs, X1, Y0, Y0 + th * ysu, 1, 0))
  free <- vapply(corners, function(cc) {
    pin <- Dd$age >= cc[1] - 1.2 * xs & Dd$age <= cc[2] + 1.2 * xs & Dd$yv >= cc[3] - 1.2 * ysu & Dd$yv <= cc[4] + 1.2 * ysu
    bin <- band$x >= cc[1] & band$x <= cc[2] & band$hi >= cc[3] & band$lo <= cc[4]
    !any(pin) && !any(bin) }, logical(1))
  stopifnot(any(free))
  cc <- corners[[which(free)[1]]]
  ax <- if (cc[5] == 1) cc[2] - 0.4 * xs else cc[1] + 0.4 * xs
  ay <- if (cc[6] == 1) cc[4] - 0.3 * ysu else cc[3] + 0.3 * ysu
  # one text block, line spacing by ggplot (second render: separate rows spaced in estimated data units overlapped)
  AT <- data.table(x = ax, y = ay, lab = paste(ANN, collapse = "\n"))
  p_main <- base_f(geom_text(data = AT, aes(x = x, y = y, label = lab), inherit.aes = FALSE, hjust = cc[5], vjust = cc[6], family = "Arial", size = 5.0 / .pt, colour = INK, lineheight = 0.95))
  pf <- patchwork::wrap_plots(p_top, patchwork::plot_spacer(), p_main, p_rt, ncol = 2, widths = c(5.6, 0.62), heights = c(0.62, 5.6)) &
    theme(plot.background = element_rect(fill = "#FFFFFF", colour = NA))
  numbers <- c(sprintf("%d donors (%d samples; %d donors with two or three samples), age %g-%g years", nrow(Dd), sum(Dd$n_samples), sum(Dd$n_samples >= 2), min(Dd$age), max(Dd$age)),
               sprintf("value = mean over %d translation genes (%s); display least-squares slope %.3f log2 CPM per decade, r = %.2f (not a test)", ngenes, VAL,
                       if (VAL == "value") chk$f$display_ls_slope_per_decade_131 else chk$f$display_ls_slope_per_decade_oldd5, cor(Dd$age, Dd$yv)),
               sprintf("gene-level dream (the statistic): %d of 131 translation genes lower with age at q < 0.05, %d higher", chk$f$member_genes_q05_negative, chk$f$member_genes_q05_positive),
               sprintf("refit check: max |coefficient difference| refit vs saved fit = %.2e over %d genes x %d coefficients", chk$f$refit_max_abs_coef_diff, 131, length(chk$f$removed_fixed_effects) + 2))
  PROV$f <- prov("panel e")
  save_r_panel(pf, "Fig5e", W, H, OUT, legend_boxes_mm = list(), provenance = PROV$f)
  LOG$f <- list(value = VAL, corner = names(corners)[which(free)[1]], slope_per_decade = 10 * unname(coef(fit)["age"]), r = cor(Dd$age, Dd$yv))
})

if ("g" %in% only) panel("g", {
  suppressPackageStartupMessages({ library(ggdendro); library(ggnewscale) })
  W <- PW[["g"]]; H <- PH[["g"]]
  mem <- fread(file.path(C7, "c7_5d_programme_members_by_class.tsv"))
  stopifnot(setequal(unique(mem$programme), c("Translation", "OXPHOS")), all(CLS18 %in% mem$majorclass), !anyDuplicated(mem[, .(programme, gene, majorclass)]))
  mt <- mem[majorclass %in% CLS18 & tested == TRUE]
  amat <- function(p) { z <- dcast(mt[programme == p], gene ~ majorclass, value.var = "age_coef_log2CPM_per_year"); m <- as.matrix(z[, CLS18, with = FALSE]); rownames(m) <- z$gene; m }
  A <- list(Translation = amat("Translation"), OXPHOS = amat("OXPHOS"))
  C <- lapply(A, function(m) stats::cor(m, use = "pairwise.complete.obs", method = "pearson")); NP <- lapply(A, function(m) crossprod(!is.na(m)))
  stopifnot(all(vapply(C, function(m) !anyNA(m), TRUE)), all(vapply(NP, min, 0) >= 30))
  HC <- lapply(C, function(m) stats::hclust(stats::as.dist(1 - stats::cor(m)), method = "average"))      # seaborn.clustermap(corr, metric = 'correlation'): average linkage on the correlation distance between the rows of the matrix
  o1 <- HC$Translation$order; o2 <- HC$OXPHOS$order; n <- 18L
  # the statement of the text: mean age coefficient of the translation members per class
  mean_tr <- colMeans(A$Translation, na.rm = TRUE) * 1e3; n_tr <- colSums(!is.na(A$Translation)); neg_tr <- colSums(A$Translation < 0, na.rm = TRUE)
  stopifnot(all(mean_tr < 0), identical(names(sort(mean_tr))[1:2], c("Astrocyte", "RGC")))                   # every class negative; the two largest declines are astrocytes and RGCs
  rgc <- fread(file.path(C7, "c7_5c_RGC_age_genes.tsv")); stopifnot(n_tr[["RGC"]] == rgc[programme == "Cytoplasmic translation", .N], n_tr[["RGC"]] == 131)
  low <- function(m) floor(min(m[upper.tri(m)]) * 10) / 10; L1 <- low(C$Translation); L2 <- low(C$OXPHOS); stopifnot(L1 < 1, L2 < 1)
  rampf <- function(cols, L) { f <- grDevices::colorRamp(cols, space = "Lab"); function(v) { z <- f((pmin(pmax(v, L), 1) - L) / (1 - L)); grDevices::rgb(z[, 1], z[, 2], z[, 3], maxColorValue = 255) } }
  col1 <- rampf(rev(RColorBrewer::brewer.pal(11, "PuOr")), L1); col2 <- rampf(rev(RColorBrewer::brewer.pal(11, "Spectral")), L2)
  LABS <- unname(LAB19[CLS18]); names(LABS) <- CLS18; LW <- max(txt_w_mm(LABS, FS, bold = TRUE)); BW <- 6.2; TREE <- 4.6; KEYH <- 9.4
  CS <- min((W - 0.8 - BW - 1.0 - LW - 0.7 - 0.7 - LW - 0.6) / n, (H - 3.2 - TREE - 0.5 - 0.5 - TREE - KEYH) / n)       # edge of a cell
  X0 <- 0.8 + BW + 1.0 + LW + 0.7; YB <- KEYH + TREE + 0.5; YT <- YB + n * CS                                       # left edge, lower and upper edge of the matrix
  cx <- function(j) X0 + (j - 0.5) * CS; cy <- function(i) YT - (i - 0.5) * CS                                     # column j from the left, row i from the top
  G <- as.data.table(expand.grid(i = seq_len(n), j = seq_len(n)))[i != j]
  G[, `:=`(tri = fifelse(i > j, "lower", "upper"))]
  G[tri == "lower", `:=`(a = CLS18[o1[i]], b = CLS18[o1[j]])]; G[tri == "upper", `:=`(a = CLS18[o2[i]], b = CLS18[o2[j]])]
  G[, r := fifelse(tri == "lower", C$Translation[cbind(a, b)], C$OXPHOS[cbind(a, b)])]; G[, np := fifelse(tri == "lower", NP$Translation[cbind(a, b)], NP$OXPHOS[cbind(a, b)])]
  G[, fill := fifelse(tri == "lower", col1(r), col2(r))]; G[, `:=`(x = cx(j), y = cy(i))]
  tree <- function(h, base, up) { s <- ggdendro::dendro_data(stats::as.dendrogram(h), type = "rectangle")$segments; hm <- max(s$y, s$yend)
    data.table(x = X0 + (s$x - 0.5) * CS, xend = X0 + (s$xend - 0.5) * CS, y = base + up * s$y / hm * TREE, yend = base + up * s$yend / hm * TREE) }
  T2 <- tree(HC$OXPHOS, YT + 0.5, 1); T1 <- tree(HC$Translation, YB - 0.5, -1)                                   # the tree of the upper triangle above, of the lower triangle below
  LL <- data.table(cls = CLS18[o1], y = cy(seq_len(n))); RR <- data.table(cls = CLS18[o2], y = cy(seq_len(n)))
  BMAX <- 12; bx0 <- 0.8 + BW; BB <- data.table(cls = CLS18[o1], y = cy(seq_len(n)), v = mean_tr[CLS18[o1]]); BB[, x1 := bx0 - abs(v) / BMAX * BW]; stopifnot(max(abs(BB$v)) < BMAX)
  kbar <- function(x, y, w, colf, L) { nb <- 50; xx <- seq(x, x + w, length.out = nb + 1); data.table(x0 = xx[-(nb + 1)], x1 = xx[-1], y0 = y, y1 = y + 1.2, fill = colf(seq(L, 1, length.out = nb))) }
  KW <- 14; KX1 <- X0; KX2 <- X0 + n * CS - KW; KY <- 2.9
  kb <- rbind(kbar(KX1, KY, KW, col1, L1), kbar(KX2, KY, KW, col2, L2))
  kt <- rbind(data.table(x = KX1 + KW * c(0, 0.5, 1), t = mns(sprintf("%g", c(L1, (L1 + 1) / 2, 1)))), data.table(x = KX2 + KW * c(0, 0.5, 1), t = mns(sprintf("%g", c(L2, (L2 + 1) / 2, 1)))))
  pg <- mm_canvas(W, H) +
    geom_tile(data = G, aes(x, y), width = CS, height = CS, fill = G$fill, colour = "#FFFFFF", linewidth = 0.13) +
    annotate("segment", x = X0, y = YT, xend = X0 + n * CS, yend = YB, colour = "#FFFFFF", linewidth = 0.5) +
    geom_segment(data = T2, aes(x = x, y = y, xend = xend, yend = yend), colour = "#4B4B4B", linewidth = 0.26, lineend = "square") +
    geom_segment(data = T1, aes(x = x, y = y, xend = xend, yend = yend), colour = "#4B4B4B", linewidth = 0.26, lineend = "square") +
    geom_text(data = LL, aes(x = X0 - 0.7, y = y, label = LABS[cls]), hjust = 1, vjust = 0.5, family = "Arial", size = FS / .pt, colour = INK, fontface = ifelse(LL$cls == "RGC", "bold", "plain")) +
    geom_text(data = RR, aes(x = X0 + n * CS + 0.7, y = y, label = LABS[cls]), hjust = 0, vjust = 0.5, family = "Arial", size = FS / .pt, colour = INK, fontface = ifelse(RR$cls == "RGC", "bold", "plain")) +
    geom_rect(data = BB, aes(xmin = x1, xmax = bx0, ymin = y - CS * 0.36, ymax = y + CS * 0.36), fill = unname(COL19[BB$cls]), colour = NA) +
    annotate("segment", x = bx0, xend = bx0, y = YB, yend = YT, colour = "#333333", linewidth = 0.3) +
    annotate("segment", x = bx0 - c(0, 5, 10) / BMAX * BW, xend = bx0 - c(0, 5, 10) / BMAX * BW, y = YB, yend = YB - 0.7, colour = "#333333", linewidth = 0.26) +
    annotate("segment", x = bx0 - 10 / BMAX * BW, xend = bx0, y = YB, yend = YB, colour = "#333333", linewidth = 0.3) +
    annotate("text", x = bx0 - c(0, 10) / BMAX * BW, y = YB - 1.1, label = c("0", "−10"), hjust = 0.5, vjust = 1, family = "Arial", size = 5 / .pt, colour = "#222222") +
    annotate("text", x = 0.8, y = YB - 3.9, label = "Translation genes,\nmean age coef.\n(×10⁻³ log2 CPM\nper year)", hjust = 0, vjust = 1, lineheight = 0.92, family = "Arial", size = 5 / .pt, colour = "#222222") +
    geom_rect(data = kb, aes(xmin = x0, xmax = x1, ymin = y0, ymax = y1), fill = kb$fill, colour = kb$fill, linewidth = 0.05) +
    annotate("rect", xmin = c(KX1, KX2), xmax = c(KX1, KX2) + KW, ymin = KY, ymax = KY + 1.2, fill = NA, colour = "#475569", linewidth = 0.15) +
    geom_text(data = kt, aes(x, KY - 0.5, label = t), hjust = 0.5, vjust = 1, family = "Arial", size = 5 / .pt, colour = "#222222") +
    annotate("text", x = c(KX1, KX2 + KW), y = KY + 2.3, label = c("Translation, r", "OXPHOS, r"), hjust = c(0, 1), vjust = 0.5, family = "Arial", size = 5 / .pt, colour = "#111111") +
    annotate("text", x = c(X0 - 0.7, X0 + n * CS + 0.7), y = c(YB - 1.5, YT + 1.5), label = c("Translation", "OXPHOS"), hjust = c(1, 0), vjust = 0.5, family = "Arial", fontface = "bold", size = 5 / .pt, colour = "#111111")
  stopifnot(CS >= 1.8, KX1 + text_w("Translation, r", 5) + 1.0 < KX2 + KW - text_w("OXPHOS, r", 5))
  wt(G[, .(triangle = tri, programme = fifelse(tri == "lower", "Translation", "OXPHOS"), row_from_top = i, column_from_left = j, class_row = a, class_column = b, r, genes_tested_in_both = np)], "Fig5f_class_correlations.tsv")
  wt(data.table(class = CLS18, name = unname(LABS[CLS18]), row_in_the_lower_triangle = match(seq_len(n), o1), row_in_the_upper_triangle = match(seq_len(n), o2), translation_genes_tested = n_tr[CLS18],
                translation_genes_with_a_negative_coefficient = neg_tr[CLS18], mean_translation_age_coef_x1e3 = mean_tr[CLS18], oxphos_genes_tested = colSums(!is.na(A$OXPHOS))[CLS18],
                mean_oxphos_age_coef_x1e3 = colMeans(A$OXPHOS, na.rm = TRUE)[CLS18] * 1e3), "Fig5f_classes.tsv")
  r1 <- C$Translation[upper.tri(C$Translation)]; r2 <- C$OXPHOS[upper.tri(C$OXPHOS)]
  numbers <- c(sprintf("cytoplasmic translation: %d member genes, %d to %d tested per class, %d to %d tested in both classes of a pair; r from %.2f to %.2f, median %.2f; colours from %g to 1", nrow(A$Translation), min(n_tr), max(n_tr),
                       min(NP$Translation[upper.tri(NP$Translation)]), max(NP$Translation[upper.tri(NP$Translation)]), min(r1), max(r1), stats::median(r1), L1),
               sprintf("oxidative phosphorylation: %d member genes, %d to %d tested per class, %d to %d tested in both classes of a pair; r from %.2f to %.2f, median %.2f; colours from %g to 1", nrow(A$OXPHOS), min(colSums(!is.na(A$OXPHOS))), max(colSums(!is.na(A$OXPHOS))),
                       min(NP$OXPHOS[upper.tri(NP$OXPHOS)]), max(NP$OXPHOS[upper.tri(NP$OXPHOS)]), min(r2), max(r2), stats::median(r2), L2),
               sprintf("mean age coefficient of the translation members (x 10^-3 log2 CPM per year): %s", paste(sprintf("%s %.1f", names(sort(mean_tr)), sort(mean_tr)), collapse = ", ")),
               sprintf("order of the lower triangle (top to bottom): %s", paste(CLS18[o1], collapse = ", ")), sprintf("order of the upper triangle (top to bottom): %s", paste(CLS18[o2], collapse = ", ")))
  PROV$g <- prov("panel f")
  save_r_panel(pg, "Fig5f", W, H, OUT, legend_boxes_mm = list(c(KX1 - 0.4, H - (KY + 3.4), KX2 + KW + 0.4, H - 0.4)), provenance = PROV$g)
  LOG$g <- list(cell_mm = CS, limits = c(translation = L1, oxphos = L2), order_lower = CLS18[o1], order_upper = CLS18[o2], mean_translation_x1e3 = as.list(mean_tr), largest_declines = names(sort(mean_tr))[1:2])
})

h_data <- function() {
  mp <- fread(file.path(C6, "c6_5e_member_matched_percentile.tsv")); au <- fread(file.path(C6, "c6_5e_per_unit_auc.tsv"))
  ref <- fromJSON(file.path(OLD, "data/fig5_log_ef_matched.json")); chk6 <- fromJSON(file.path(C6, "c6_5e_per_unit_check.json"))
  mp <- mp[is.finite(mean_matched_percentile)]
  memb <- mp[group == "age_declining_member"]; othr <- mp[group == "other_encoded_gene"]
  stopifnot(nrow(memb) == 48, nrow(othr) == 14990, nrow(au) == 11, ref$n_members == 48, ref$n_other == 14990)
  wtt <- wilcox.test(memb$mean_matched_percentile, othr$mean_matched_percentile, exact = FALSE, correct = TRUE)
  auc <- unname(wtt$statistic) / (nrow(memb) * nrow(othr))
  stopifnot(abs(auc - ref$auc) < 1e-9, abs(wtt$p.value - ref$mannwhitney_p_two_sided) / ref$mannwhitney_p_two_sided < 1e-4,
            abs(100 * median(memb$mean_matched_percentile) - ref$median_members) < 1e-9, sum(au$auc_matched > 0.5) == chk6$per_unit_matched$units_auc_above_half)
  RGC_LAB <- c(HRGC3 = "HRGC3", HRGC4 = "HRGC4", HRGC5 = "HRGC5", HRGC9 = "HRGC9", HRGC10 = "HRGC10", HRGC11 = "HRGC11", MG_OFF = "Midget OFF",
               MG_ON = "Midget ON", PG_OFF = "Parasol OFF", PG_ON = "Parasol ON", ipRGC = "ipRGC")
  stopifnot(setequal(au$short_name, names(RGC_LAB)))
  au <- au[order(auc_matched)]; au[, pos := seq_len(.N)]
  memb[, pct := 100 * mean_matched_percentile]
  list(memb = memb, au = au, auc = auc, p = wtt$p.value, RGC_LAB = RGC_LAB, n_above = sum(au$auc_matched > 0.5))
}
H_SRC <- c("analyses/perturbation_derived_statistics/c6_5e_member_matched_percentile.tsv", "analyses/perturbation_derived_statistics/c6_5e_per_unit_auc.tsv",
           "analyses/figure_inputs/Figure5/base/data/fig5_log_ef_matched.json")

if ("h2" %in% only) panel("h2", {
  suppressPackageStartupMessages(library(ggdist))
  W <- PW[["h2"]]; H <- PH[["h2"]]; D <- h_data(); memb <- D$memb; au <- D$au
  POS_R <- 1.0; WS <- 3.3                          # slab from POS_R + 0.16 WS to POS_R + 1.16 WS
  stopifnot(sum(memb$pct < 34) <= 2, min(memb$pct) > 0, max(memb$pct) < 100)      # the text sits in the upper left: 2 of 48 members lie below percentile 34
  TXT <- data.table(x = c(4.30, 3.45), y = c(2.0, 2.0), lab = c(sprintf("AUC = %.2f", D$auc), sprintf("P = %.4f", D$p)))
  ph <- ggplot() +
    geom_hline(yintercept = 50, linetype = "22", colour = MID, linewidth = 0.28) +
    ggdist::stat_halfeye(data = memb, aes(x = POS_R, y = pct), adjust = 0.85, width = WS, .width = 0, justification = -0.16,
                         density = ggdist::density_bounded(bounds = c(0, 100)), trim = FALSE,
                         point_colour = NA, slab_colour = INK, slab_linewidth = 0.24, fill = blend_hex(RGCC, 0.45), orientation = "vertical") +
    geom_boxplot(data = memb, aes(x = POS_R, y = pct, group = 1), width = 0.95, outlier.shape = NA, linewidth = 0.26, colour = INK, fill = "#FFFFFF") +
    geom_point(data = memb, aes(x = POS_R, y = pct), position = position_jitter(width = 0.28, height = 0, seed = 7), size = 0.55, stroke = 0, colour = INK) +
    geom_text(data = TXT, aes(x = x, y = y, label = lab), hjust = 0, vjust = 0.5, family = "Arial", size = 5.0 / .pt, colour = INK) +
    scale_x_continuous(breaks = POS_R, labels = "Age-declining\nmembers (48)", expand = c(0, 0)) +
    scale_y_continuous(breaks = c(0, 25, 50, 75, 100), labels = c("0", "25", "50", "75", "100")) +      # the whole percentile scale: 50 (no difference) is in the middle
    coord_flip(xlim = c(0.35, POS_R + 1.16 * WS + 0.25), ylim = c(0, 100), expand = FALSE, clip = "off") +
    labs(x = NULL, y = "Percentile among genes of similar prevalence") +
    theme_eye() +
    theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(), axis.text.y = element_text(size = 5.2, hjust = 1, colour = INK, lineheight = 0.95),
          axis.text.x = element_text(size = 5.2), axis.title = element_text(size = 5.6), plot.margin = margin(3.0, 3.0, 0.6, 0.6, "mm"))
  wt(memb[, .(gene, percentile_among_matched_genes = pct)], "Fig5g_member_percentiles.tsv")
  numbers <- c(sprintf("gene as unit: 48 age-declining members vs 14,990 other genes of similar prevalence, AUC %.3f, two-sided Mann-Whitney P = %.4f (= fig5_log_ef_matched.json); member median percentile %.1f",
                       D$auc, D$p, median(memb$pct)),
               "the unmatched comparison (AUC 0.39) is not drawn here: Supplementary Fig. 13 and the legend sentence")
  PROV$h2 <- prov("panel g")
  save_r_panel(ph, "Fig5g", W, H, OUT, legend_boxes_mm = list(), provenance = PROV$h2)
  LOG$h2 <- list(auc = D$auc, p = D$p)
})

cat("FIG5 R PANELS DONE:", paste(names(PROV), collapse = " "), "\n")
if (any(grepl("^failed_", names(LOG)))) { cat("FAILED PANELS:", paste(sub("^failed_", "", grep("^failed_", names(LOG), value = TRUE)), collapse = " "), "\n"); quit(status = 1) }
