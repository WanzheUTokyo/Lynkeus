#!/usr/bin/env Rscript
# Figure 7, panel h: the cells of the 15 cell types on three UMAP coordinates.
options(warn = 1)
HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(HERE, "..", "common", "lynkeus_common.R"))
suppressPackageStartupMessages(library(scatterplot3d))
M7 <- src_path("maps_fig7"); SRC <- src_path("Fig7"); OUT <- NULL
SCRIPT <- "fig7/render_fig7_h.R"
s <- panel_size("Fig7h"); W <- s[["W"]]; H <- s[["H"]]
fmt <- function(v) format(v, big.mark = ",", trim = TRUE)
txt_w_mm <- function(s, pt, italic = FALSE, bold = FALSE) systemfonts::string_width(s, family = "Arial", italic = italic, weight = if (bold) "bold" else "normal", size = pt, res = 72) / 72 * 25.4
wt <- function(d, n) { dir.create(SRC, showWarnings = FALSE, recursive = TRUE); tmp <- file.path(SRC, paste0(".", n, ".tmp")); fwrite(d, tmp, sep = "\t", na = "NA"); stopifnot(file.rename(tmp, file.path(SRC, n))) }
if (want("h")) {
  d <- fread(file.path(M7, "map3d_cells.tsv.gz")); ty <- fread(file.path(M7, "map3d_types.tsv")); rec <- jsonlite::read_json(file.path(M7, "map3d_record.json"))
  GRP15 <- c("Rod", "Cone", "HC", "RB", "DB4", "IMB", "GB", "DB1", "DB2", "DB3a", "DB3b", "FMB", "AC", "MG", "Astrocyte")
  stopifnot(nrow(d) == 60000, rec$cells_in_map == 60000, rec$donors == 21, identical(ty$cell_type, GRP15), identical(ty$number, 1:15), setequal(unique(d$cell_type), GRP15), !anyNA(d$u1), !anyNA(d$u2), !anyNA(d$u3),
            all(d[, .N, by = cell_type][match(GRP15, cell_type)]$N == ty$cells_in_map), uniqueN(d$donor_id) == 21, setequal(unique(d$region), c("macula", "periphery")))
  bc_key <- c(RB = "RB", DB4 = "DB4a", IMB = "IMB", GB = "GB", DB1 = "DB1", DB2 = "DB2", DB3a = "DB3a", DB3b = "DB3b", FMB = "FMB")      # the colours of the cell types in the other panels (render_fig7.R)
  gcol <- stats::setNames(vapply(GRP15, function(g) if (g %in% names(bc_key)) eye_col("bc_type", bc_key[[g]]) else eye_col("broad19", g), ""), GRP15)
  n01 <- function(v) (v - min(v)) / (max(v) - min(v)); U <- cbind(n01(d$u1), n01(d$u2), n01(d$u3)); UN <- c("UMAP 1", "UMAP 2", "UMAP 3")      # every axis runs over the range of its coordinate
  SPAN <- c(u1 = diff(range(d$u1)), u2 = diff(range(d$u2)), u3 = diff(range(d$u3)))
  # ---- the view.  A box has twelve views of this kind: which coordinate runs into the page (3), which end of it is far (2), and which of the other two
  # runs along the page (2).  Rule: for every view, the share of the print-grid places of a cell type on which that cell type is the one in front
  # (1 = nothing of it is hidden); the view in which the worst-off cell type shows the largest share is drawn (ties: the larger mean share, then the
  # lower number; view 1 is the view of panel 5i).  A view with a cell under the panel letter is not eligible.  All twelve are in Fig7h_views.tsv.
  VW <- data.table(view = 1:12, depth = rep(c(3L, 2L, 1L), each = 4), far = rep(rep(c("high", "low"), each = 2), 3), along_first = rep(c(TRUE, FALSE), 6))
  view_axes <- function(v) { k <- VW$depth[v]; o <- setdiff(1:3, k); if (!VW$along_first[v]) o <- rev(o)
    list(along = o[1], up = o[2], depth = k, ax = U[, o[1]], az = U[, o[2]], ay = if (VW$far[v] == "high") U[, k] else 1 - U[, k]) }
  GRIDMM <- 0.22
  seen <- function(xm, ym, depth) {
    dt <- data.table(k = paste(floor(xm / GRIDMM), floor(ym / GRIDMM)), depth = depth, type = d$cell_type)
    al <- unique(dt[, .(k, type)])[, .(places = .N), by = type]; fr <- dt[order(depth)][!duplicated(k)][, .(front = .N), by = type]
    m <- merge(al, fr, by = "type", all.x = TRUE); m[is.na(front), front := 0L]; m[, share := front / places]; m[match(GRP15, type)] }
  KT <- GRP15; CXT <- 5 / 6; KS <- 3.0; KROWS <- 3L; kc <- (seq_len(15) - 1) %/% KROWS; kr <- (seq_len(15) - 1) %% KROWS            # the key stands under the box: five columns of three cell types, number, dot and name
  COLW <- vapply(0:4, function(c_) 4.9 + max(txt_w_mm(KT[kc == c_], 5.0)) + 2.4, 0); KEYW <- sum(COLW) - 2.4; KX0 <- (W - KEYW) / 2; KXC <- KX0 + c(0, cumsum(COLW)[-5]); KEYH <- KROWS * KS + 3.6
  stopifnot(KX0 >= 0.8)
  ND <- NULL; AXC <- "#64748B"; BOXMM <- NULL; SEL <- NULL; TAG <- NULL; TR <- 1.35; VSC <- NULL; BEST <- NULL; A <- NULL
  draw_h <- function() {
    par(family = "Arial", ps = 6, xpd = NA); LMM <- par("csi") * 25.4
    s3 <- scatterplot3d::scatterplot3d(x = c(0, 1), y = c(0, 1), z = c(0, 1), type = "n", angle = 40, scale.y = 0.5, box = FALSE, grid = TRUE, col.grid = "#DAE1F1", lty.grid = 1, col.axis = AXC,
                                        xlim = c(0, 1), ylim = c(0, 1), zlim = c(0, 1), lab = c(5, 5), lab.z = 5, xlab = "", ylab = "", zlab = "", tick.marks = FALSE, label.tick.marks = FALSE,
                                        mar = c(4.4 + KEYH, 4.8, 3.4, 1.2) / LMM)
    cv <- s3$xyz.convert
    gk <- seq(0, 1, 0.2); wl <- function(x0, y0, z0, x1, y1, z1) { n <- length(gk); a <- cv(rep_len(x0, n), rep_len(y0, n), rep_len(z0, n)); b <- cv(rep_len(x1, n), rep_len(y1, n), rep_len(z1, n)); segments(a$x, a$y, b$x, b$y, col = "#DAE1F1", lwd = 0.75) }
    wl(gk, 1, 0, gk, 1, 1); wl(0, 1, gk, 1, 1, gk)                            # wall at the far end of the coordinate that runs into the page
    wl(0, gk, 0, 0, gk, 1); wl(0, 0, gk, 0, 1, gk)                            # wall at the low end of the coordinate that runs along the page
    mmx <- function(u) grconvertX(u, "user", "inches") * 25.4; mmy <- function(u) grconvertY(u, "user", "inches") * 25.4
    ux <- function(mm) grconvertX(mm / 25.4, "inches", "user"); uy <- function(mm) grconvertY(mm / 25.4, "inches", "user")
    dy <- function(mm) mm / 25.4 * diff(par("usr")[3:4]) / par("pin")[2]; dx <- function(mm) mm / 25.4 * diff(par("usr")[1:2]) / par("pin")[1]
    first <- is.null(SEL)
    if (first) {
      sc <- rbindlist(lapply(VW$view, function(v) { a <- view_axes(v); q <- cv(a$ax, a$ay, a$az); xm <- mmx(q$x); ym <- mmy(q$y); m <- seen(xm, ym, a$ay)
        data.table(view = v, runs_into_the_page = UN[a$depth], far_end = VW$far[v], runs_along_the_page = UN[a$along], runs_upward = UN[a$up], cell_type = m$type, places = m$places, in_front = m$front, share_in_front = m$share,
                   cells_under_the_panel_letter = sum(xm < 5.0 & ym > H - 5.0)) }))
      vs <- sc[, .(least = min(share_in_front), least_type = cell_type[which.min(share_in_front)], mean = mean(share_in_front), under_letter = cells_under_the_panel_letter[1]), by = .(view, runs_into_the_page, far_end, runs_along_the_page, runs_upward)]
      el <- vs[under_letter == 0]; stopifnot(nrow(el) > 0); BEST <<- el[order(-least, -mean, view)]$view[1]; vs[, drawn := view == BEST]; VSC <<- list(by_type = sc, by_view = vs)
    }
    a <- view_axes(BEST); if (first) A <<- a
    q <- cv(a$ax, a$ay, a$az); dd <- data.table(i = seq_len(nrow(d)), x = mmx(q$x), y = mmy(q$y), depth = a$ay, type = d$cell_type, col = unname(gcol[d$cell_type]))
    stopifnot(dd[x < 5.0 & y > H - 5.0, .N] == 0)                            # no cell under the panel letter
    if (first) SEL <<- print_grid(dd, GRIDMM, order_by = -dd$depth)$i        # of the cells on one place of the print grid the nearest to the viewer (smallest depth) is kept
    g <- dd[SEL]; g <- g[order(-depth)]; points(ux(g$x), uy(g$y), pch = 16, cex = 0.20, col = g$col)
    if (first) ND <<- nrow(g)
    # the number of every cell type on a white disc beside its cells: the nearest free place around the middle of the cells of the type (median place on
    # the page), found by place_point_labels() of code/common with every drawn dot as an obstacle; a short line joins a disc that stands apart from its cells
    if (first) { tg <- dd[, .(x = stats::median(x), y = stats::median(y), r = stats::quantile(sqrt((x - stats::median(x))^2 + (y - stats::median(y))^2), 0.8)), by = type][match(GRP15, type)]; tg[, `:=`(x0 = x, y0 = y, num = seq_len(.N))]
      ob <- g[, .(x = mean(x), y = mean(y)), by = .(gx = floor(x / 0.45), gy = floor(y / 0.45))]; ob <- data.frame(x = ob$x, y = ob$y, r = 0.32, own = 0L, free = FALSE)
      pl <- place_point_labels(tg$x0, tg$y0, rep(2 * TR, 15), 2 * TR, pmin(tg$r, 3.0), c(0.8, W - 0.8), c(KEYH + 5.0, H - 1.0), circles = ob, rects = data.frame(x0 = 0, x1 = 5.0, y0 = H - 5.0, y1 = H),
                               pad = 0.1, clr = 0.15, dists = c(0, 0.4, 0.9, 1.5, 2.2, 3.0, 4.0, 5.2, 6.6, 8.2, 10), lead_min = 0.9, cross_w = 0.5)
      if (any(pl$hard > 0)) cat("7h NUMBERS WITHOUT A FREE PLACE:", paste(which(pl$hard > 0), collapse = ", "), "\n")
      tg[, `:=`(x = pl$cx, y = pl$cy, lead = pl$lead, lx0 = pl$lx0, ly0 = pl$ly0, lx1 = pl$lx1, ly1 = pl$ly1)]; TAG <<- tg }
    ld <- TAG[lead == TRUE]; if (nrow(ld)) segments(ux(ld$lx0), uy(ld$ly0), ux(ld$lx1), uy(ld$ly1), col = "#64748B", lwd = 0.5)
    symbols(ux(TAG$x), uy(TAG$y), circles = rep(dx(TR), 15), inches = FALSE, add = TRUE, bg = "#FFFFFF", fg = unname(gcol[TAG$type]), lwd = 1.0)
    text(ux(TAG$x), uy(TAG$y), as.character(TAG$num), cex = CXT, col = "#111111")
    # names of the three axes
    xr <- cv(c(0, 1), c(0, 0), c(0, 0)); text(mean(xr$x), xr$y[1] - dy(2.0), UN[a$along], cex = CXT, col = "#222222")
    ya <- cv(1, 0, 0); yb <- cv(1, 1, 0); ang <- atan2(mmy(yb$y) - mmy(ya$y), mmx(yb$x) - mmx(ya$x)) * 180 / pi
    text((ya$x + yb$x) / 2 + dx(1.5), (ya$y + yb$y) / 2 - dy(1.5), UN[a$depth], srt = ang, cex = CXT, col = "#222222")
    za <- cv(0, 0, 0.5); text(za$x - dx(2.0), za$y, UN[a$up], srt = 90, cex = CXT, col = "#222222")
    o <- cv(0, 0, 0)
    if (first) BOXMM <<- c(x_axis = mmx(xr$x[2]) - mmx(xr$x[1]), depth_dx = mmx(yb$x) - mmx(ya$x), depth_dy = mmy(yb$y) - mmy(ya$y), z_axis = mmy(cv(0, 0, 1)$y) - mmy(o$y), origin_x = mmx(o$x), origin_y = mmy(o$y))
    # key under the box: number, colour and name; five columns of three
    kx <- KXC[kc + 1L]; ky <- KEYH - 4.0 - kr * KS
    text(ux(kx + 2.3), uy(ky), as.character(1:15), adj = c(1, 0.5), cex = CXT, col = "#111111")
    points(ux(kx + 3.6), uy(ky), pch = 16, cex = 0.75, col = unname(gcol)); text(ux(kx + 4.9), uy(ky), KT, adj = c(0, 0.5), cex = CXT, col = "#222222")
    text(ux(KX0 + 0.2), uy(KEYH - 1.2), "Cell type", adj = c(0, 0.5), cex = CXT, col = "#111111")
  }
  wt(data.table(number = 1:15, cell_type = GRP15, cells_in_the_map = ty$cells_in_map, cells_selected = ty$cells_all, colour = unname(gcol)), "Fig7h_types.tsv")
  PROV <- list(script = SCRIPT, panel = "panel h")
  save_r_panel(draw_h, "Fig7h", W, H, OUT, pointsize = 6, legend_boxes_mm = list(c(KX0 - 0.3, H - KEYH + 0.2, KX0 + KEYW + 0.3, H - 1.9)), provenance = PROV)
  stopifnot(!is.null(BEST), !is.null(VSC), !is.null(A))
  vb <- VSC$by_view[view == BEST]
  cat("7h view", BEST, ": into the page", UN[A$depth], "(far end:", VW$far[BEST], "), along", UN[A$along], ", upward", UN[A$up], "| least visible cell type", vb$least_type, sprintf("%.3f", vb$least), "| view 1 (panel 5i):", sprintf("%.3f (%s)", VSC$by_view[view == 1]$least, VSC$by_view[view == 1]$least_type), "\n")
  print(VSC$by_view[order(-least)])
  cat("7h box on the page (mm):", paste(names(BOXMM), round(BOXMM, 1), collapse = "  "), "| dots", ND, "| discs up to", round(max(sqrt((TAG$x - TAG$x0)^2 + (TAG$y - TAG$y0)^2)), 2), "mm from the middle of their cells\n")
  wt(VSC$by_view[, .(view, runs_into_the_page, far_end, runs_along_the_page, runs_upward, least_share_in_front = round(least, 4), least_visible_cell_type = least_type, mean_share_in_front = round(mean, 4), cells_under_the_panel_letter = under_letter, drawn)], "Fig7h_views.tsv")
  wt(VSC$by_type[, .(view, cell_type, places, in_front, share_in_front = round(share_in_front, 4))], "Fig7h_views_by_type.tsv")
  wt(TAG[, .(number = num, cell_type = type, disc_x_mm = round(x, 3), disc_y_mm_from_top = round(H - y, 3), median_x_mm = round(x0, 3), median_y_mm_from_top = round(H - y0, 3), disc_radius_mm = TR)], "Fig7h_numbers.tsv")
  lg <- file.path(SRC, "Fig7_log_h.json"); tmp <- paste0(lg, ".tmp", Sys.getpid())
  jsonlite::write_json(list(h = list(cells = nrow(d), dots = ND, types = as.list(stats::setNames(ty$cells_in_map, GRP15)), box_mm = as.list(BOXMM), view = list(number = BEST, into_the_page = UN[A$depth], far_end = VW$far[BEST], along = UN[A$along], upward = UN[A$up],
                                 least_share_in_front = vb$least, least_visible_cell_type = vb$least_type), spans = as.list(SPAN))), tmp, auto_unbox = TRUE, pretty = TRUE, digits = NA, null = "null")
  stopifnot(file.rename(tmp, lg))
}
cat("FIG7 h DONE\n")
