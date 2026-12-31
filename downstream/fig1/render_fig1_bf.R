#!/usr/bin/env Rscript
# Figure 1, panels b and f.
#   b  reference panorama: UMAP of the fitted cells inside rings of cells, donors, regional composition and donor age for the 19 major classes
#   f  cells of two public datasets (GSE203499, GSE221042) on the UMAP of panel b
options(warn = 1)
HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(HERE, "..", "common", "lynkeus_common.R"))
suppressPackageStartupMessages(library(ggforce))
MAPS <- src_path("maps"); SRC <- src_path("Fig1"); OUT <- NULL
LET <- c("b", "f"); only <- LET[vapply(LET, want, TRUE)]
SCRIPT <- "fig1/render_fig1_bf.R"
PW <- list(); PH <- list()
for (k in LET) { s <- panel_size(paste0("Fig1", k)); PW[[k]] <- s[["W"]]; PH[[k]] <- s[["H"]] }
ORD <- EYE_BROAD19_ORDER; B19 <- EYE_BROAD19_COL; BLAB <- EYE_BROAD19_LABEL
SHORT <- BLAB; SHORT[c("Immune Cell", "Schwann Cell", "Endothelium")] <- c("Immune", "Schwann", "Endothel.")
DARK <- stats::setNames(blend_hex(unname(B19), 0.72, bg = "#111111"), names(B19))
PROV <- list(); LOG <- list()
panel <- function(id, expr) tryCatch(expr, error = function(e) { cat(sprintf("PANEL %s FAILED: %s\n", id, conditionMessage(e))); LOG[[paste0("failed_", id)]] <<- conditionMessage(e) })
prov <- function(fn) list(script = SCRIPT, panel = fn)
wt <- function(d, n) { dir.create(SRC, showWarnings = FALSE, recursive = TRUE); tmp <- file.path(SRC, paste0(".", n, ".tmp")); fwrite(d, tmp, sep = "\t", na = "NA"); stopifnot(file.rename(tmp, file.path(SRC, n))) }
fmt <- function(v) format(v, big.mark = ",", trim = TRUE)
main_islands <- function(own, keys) { for (k in keys) { i <- which(own$island == k); set(own, i = i[!largest_island(own$x[i], own$y[i])], j = "island", value = paste0(k, " (other island)")) }; own }
# Names of a map.  Several orders of choosing are tried (the most crowded island first, the smallest first, the largest first, four random orders);
# kept is the layout with the fewest names that find no white place within max_d of their island, then the one with the shortest lines.
best_names <- function(labdt, own, W, H, ...) {
  n <- nrow(labdt); sz <- own[, .N, by = island][match(labdt$island, island)]$N
  ords <- c(list(NULL, order(sz), order(-sz)), lapply(1:4, function(s) { set.seed(100 + s); sample.int(n) })); best <- NULL
  for (o in ords) {
    lab <- tryCatch(place_labels(labdt, own, W, H, ..., on_fail = "skip", ord = o), error = function(e) NULL); if (is.null(lab)) next
    miss <- sum(is.na(lab$x)); len <- sum(lab[leader == TRUE, sqrt((lx - tx)^2 + (ly - ty)^2)]); sc <- miss * 1000 + len
    if (is.null(best) || sc < best$sc) best <- list(lab = lab, sc = sc, miss = miss, len = len)
  }
  cat(sprintf("names: %d of %d on white beside their island (lines together %.1f mm), %d without such a place\n", n - best$miss, n, best$len, best$miss)); best$lab
}
at_island <- function(lab, own, W, H, keep_off = NULL, boxes = NULL, also = NULL, weight = NULL, abut = 0, abut_clear = 0.8, pt = 5, face = "bold", pad = 0.3, reach = 0.6, step = 0.3) {   # weight: function(island keys, key of the name) -> how much a covered share counts (f: the reference cells of the name's own class 0.08, everything else 1 - a name may stand on the grey cells of its own island, not on another class); abut: what is added when the name stands closer than abut_clear to visible cells of another class (f: 0.10, the names there are all grey)
  placed <- attr(lab, "placed"); segs <- attr(lab, "segs"); box <- NULL; all <- rbind(own[, .(x, y, island)], also); nis <- all[, .N, by = island]
  if (!is.null(boxes)) placed <- rbind(placed, boxes[, .(x0, y0, x1, y1)])
  sp <- if (is.null(segs) || !nrow(segs)) NULL else rbindlist(lapply(seq_len(nrow(segs)), function(s) { t <- seq(0, 1, length.out = max(2, ceiling(sqrt((segs[s, 3] - segs[s, 1])^2 + (segs[s, 4] - segs[s, 2])^2) / 0.3))); data.table(x = segs[s, 1] + t * (segs[s, 3] - segs[s, 1]), y = segs[s, 2] + t * (segs[s, 4] - segs[s, 2])) }))
  for (i in which(is.na(lab$x))) {
    me <- own[island == lab$island[i]]; cx <- stats::median(me$x); cy <- stats::median(me$y); wt <- if (is.null(weight)) rep(1, nrow(nis)) else weight(nis$island, lab$island[i])
    w <- text_w(lab$label[i], pt, face) / 2 + pad; h <- pt * 25.4 / 72 * 0.46 + pad
    cand <- CJ(x = seq(min(me$x) - w - reach, max(me$x) + w + reach, step), y = seq(min(me$y) - h - reach, max(me$y) + h + reach, step))
    cand <- cand[x - w > 0.4 & x + w < W - 0.4 & y - h > 0.4 & y + h < H - 0.4]
    wx <- range(cand$x) + c(-1, 1) * (w + 0.6); wy <- range(cand$y) + c(-1, 1) * (h + 0.6); win <- function(d) if (is.null(d)) NULL else d[x > wx[1] & x < wx[2] & y > wy[1] & y < wy[2]]
    loc <- win(all); ko <- win(keep_off); sl <- win(sp)
    hit <- function(d, m) if (is.null(d) || !nrow(d)) rep(FALSE, nrow(cand)) else vapply(seq_len(nrow(cand)), function(j) any(abs(d$x - cand$x[j]) < w + m & abs(d$y - cand$y[j]) < h + m), TRUE)
    bad <- hit(ko, 0) | hit(sl, 0.3)
    if (!is.null(placed)) for (k in seq_len(nrow(placed))) bad <- bad | !(cand$x + w < placed$x0[k] - 0.2 | cand$x - w > placed$x1[k] + 0.2 | cand$y + h < placed$y0[k] - 0.2 | cand$y - h > placed$y1[k] + 0.2)
    cand <- cand[!bad]; if (!nrow(cand)) stop("no place for ", lab$label[i], " at its island")
    cand[, near := vapply(seq_len(.N), function(j) min(sqrt(pmax(abs(me$x - x[j]) - w, 0)^2 + pmax(abs(me$y - y[j]) - h, 0)^2)), 0)]              # distance of the box to its own island (0 = on it)
    cand <- cand[near <= reach]; if (!nrow(cand)) stop("no place for ", lab$label[i], " that touches its island")
    sc <- lapply(seq_len(nrow(cand)), function(j) { hd <- loc[abs(x - cand$x[j]) < w & abs(y - cand$y[j]) < h, .N, by = island]; if (!nrow(hd)) c(0, 0, NA) else { m <- match(hd$island, nis$island); sh <- hd$N / nis$N[m] * wt[m]; c(max(sh), sum(hd$N), which.max(sh)) } })
    cand[, `:=`(worst = vapply(sc, `[`, 0, 1), hidden = vapply(sc, `[`, 0, 2))]
    oth <- loc[island != lab$island[i] & !startsWith(island, paste0(lab$island[i], " ("))]                                               # free distance to the cells of other classes that stay visible (capped at 1.5 mm): a name should not lean on a neighbour
    cand[, clr := vapply(seq_len(.N), function(j) { dd <- sqrt(pmax(abs(oth$x - x[j]) - w, 0)^2 + pmax(abs(oth$y - y[j]) - h, 0)^2); dd <- dd[dd > 0]; if (length(dd)) min(dd) else 9 }, 0)]
    o <- order(round((cand$worst + abut * (cand$clr < abut_clear)) / 0.02), -pmin(round(cand$clr / 0.3), 5), cand$hidden, sqrt((cand$x - cx)^2 + (cand$y - cy)^2))[1]; z <- cand[o]
    hd <- loc[abs(x - z$x) < w & abs(y - z$y) < h, .N, by = island]; if (nrow(hd)) hd[, share := N / nis$N[match(island, nis$island)]]
    set(lab, i, "x", z$x); set(lab, i, "y", z$y); bx <- data.table(x0 = z$x - w, y0 = z$y - h, x1 = z$x + w, y1 = z$y + h); placed <- rbind(placed, bx)
    box <- rbind(box, cbind(bx, island = lab$island[i], covered_dots = z$hidden, largest_share_of_one_island_covered = if (nrow(hd)) max(hd$share) else 0, that_island = if (nrow(hd)) hd$island[which.max(hd$share)] else NA_character_))
  }
  list(lab = lab, box = box)
}
white_grounds <- function(box) if (is.null(box)) NULL else geom_rect(data = box, aes(xmin = x0, xmax = x1, ymin = y0, ymax = y1), fill = "#FFFFFF", colour = NA)

# ======================================================================================================================= b
if ("b" %in% only) panel("b", {
  W <- PW[["b"]]; H <- PH[["b"]]
  st <- fread(rel_path("analyses/figure_inputs/Figure1/data_v2/1b_ring_stats.tsv")); ref <- fread(file.path(MAPS, "panorama_reference.tsv.gz"))
  n <- length(ORD); stopifnot(identical(st$broad, ORD), nrow(ref) == 250133, setequal(unique(ref$broad), ORD), n == 19)
  REG <- c("fovea", "macula", "periphery", "anterior"); AGE <- c("<40", "40–64", "65–79", "80+")
  rv <- paste0("region_", REG); av <- paste0("age_", AGE); stopifnot(all(c(rv, av) %in% names(st)), max(abs(rowSums(st[, ..rv]) - 1)) < 1e-6, max(abs(rowSums(st[, ..av]) - 1)) < 1e-6)
  REG_COL <- c(blend_hex(EYE_REGION_COL[["macula"]], 0.5), EYE_REGION_COL[["macula"]], EYE_REGION_COL[["periphery"]], unname(eye_col("direction", "ns")))
  AGE_COL <- unname(EYE_AGE_BIN_COL); stopifnot(length(AGE_COL) == 4)
  GREY <- "#4D4D4D"; CELL_COL <- GREY; DONOR_COL <- blend_hex(GREY, 0.60); TRACK <- blend_hex(GREY, 0.10)
  G_TOP <- 6; G_SEG <- 6; G_IN <- 0.9; arc <- (360 - G_TOP - G_SEG - (n - 2) * G_IN) / n
  t0 <- G_TOP / 2 + c(0, cumsum((arc + ifelse(seq_len(n) == 10, G_SEG, G_IN))[-n])); t1 <- t0 + arc; rad <- pi / 180; stopifnot(abs(t1[n] + G_TOP / 2 - 360) < 1e-6)
  t0 <- t0 + 180; t1 <- t1 + 180
  tot <- sum(st$n_cells); maxd <- max(st$n_donors); KP <- 2.8; sq <- 1.3
  kl <- c(sprintf("%.2f M cells", tot / 1e6), "98 donors", "Rings, in → out", "1  Cells (log scale)", sprintf("2  Donors (≤ %d)", maxd), "3  Region", "4  Donor age (yr)"); RN4 <- c("Fovea", "Macula", "Periphery", "Anterior")
  kl[4] <- "1  Cells (log)"
  KW <- max(text_w(kl[1:2], 5), text_w(kl[3], 5, "bold"), text_w(c(kl[4:5], RN4, AGE), 5) + 2.0, text_w(kl[6:7], 5)); XK <- 0.9; XR <- XK + KW + 1.6       # the wheel stands at the right of x = XR
  tm <- (t0 + t1) / 2; nm <- unname(BLAB[ORD]); tw <- text_w(nm, 5)
  need <- function(r) { ex <- (r + 7.7 + tw) * sin(tm * rad); ey <- (r + 7.7 + tw) * cos(tm * rad); max(max(ex, r + 6.6) - min(ex, -r - 6.6) - (W - 1.0 - XR), max(ey, r + 6.6) - min(ey, -r - 6.6) - (H - 2.0)) }
  RU <- floor(stats::uniroot(need, c(8, 45))$root * 10) / 10
  BAND <- lapply(list(cells = c(0.6, 1.6), donor = c(1.9, 2.9), region = c(3.2, 4.2), age = c(4.5, 5.5), id = c(5.8, 6.6)), function(b) RU + b); RL <- RU + 7.7
  ab <- function(b, s, e, fill, r = NULL) data.table(r0 = b[1], r = if (is.null(r)) b[2] else r, s = s * rad, e = e * rad, fill = fill)
  part <- function(v, cols, b) rbindlist(lapply(seq_len(n), function(i) { f <- unlist(st[i, ..v]); c1 <- cumsum(f) / sum(f); c0 <- c(0, c1[-length(c1)]); ab(b, t0[i] + c0 * arc, t0[i] + c1 * arc, cols)[f > 0] }))
  LOG0 <- 2; fc <- (log10(st$n_cells) - LOG0) / (max(log10(st$n_cells)) - LOG0); fd <- st$n_donors / max(st$n_donors); grow <- function(b, f) b[1] + f * (b[2] - b[1]); stopifnot(min(st$n_cells) > 10^LOG0)
  A <- rbind(ab(BAND$cells, t0, t1, TRACK), ab(BAND$cells, t0, t1, CELL_COL, grow(BAND$cells, fc)), ab(BAND$donor, t0, t1, TRACK), ab(BAND$donor, t0, t1, DONOR_COL, grow(BAND$donor, fd)),
             part(rv, REG_COL, BAND$region), part(av, AGE_COL, BAND$age), ab(BAND$id, t0, t1, unname(B19[ORD]))); A[, k := .I]
  tm <- (t0 + t1) / 2; nm <- unname(BLAB[ORD]); tw <- text_w(nm, 5)
  ex0 <- (RL + tw) * sin(tm * rad); ey0 <- (RL + tw) * cos(tm * rad); rr <- BAND$id[2]                                                 # outer end of every radial name, from the centre
  CX <- XR - min(ex0, -rr) + ((W - 1.0 - XR) - (max(ex0, rr) - min(ex0, -rr))) / 2; CY <- 1.0 - min(ey0, -rr) + ((H - 2.0) - (max(ey0, rr) - min(ey0, -rr))) / 2
  cat(sprintf("radius of the map %.1f mm; ring centre %.1f, %.1f mm; names reach x %.1f..%.1f, y %.1f..%.1f\n", RU, CX, CY, CX + min(ex0), CX + max(ex0), CY + min(ey0), CY + max(ey0)))
  stopifnot(CX + min(ex0) >= XR - 0.1, CX + max(ex0) <= W - 0.9, CY + min(ey0) >= 0.9, CY + max(ey0) <= H - 0.9)
  stopifnot(!any(CX + (RL + tw) * sin(tm * rad) < 5.2 & CY + (RL + tw) * cos(tm * rad) > H - 5.2))                                    # the corner of the panel letter stays free of the ends of the names
  tq <- tm %% 360
  L <- data.table(x = CX + RL * sin(tm * rad), y = CY + RL * cos(tm * rad), t = nm, a = fifelse(tq <= 180, 90 - tq, 270 - tq), h = fifelse(tq <= 180, 0, 1))
  hp <- ref[chull(x, y)]; g <- CJ(x = seq(min(ref$x), max(ref$x), length.out = 121), y = seq(min(ref$y), max(ref$y), length.out = 121)); g[, r := sapply(seq_len(.N), function(i) max((hp$x - x[i])^2 + (hp$y - y[i])^2))]; o <- g[which.min(r)]; s <- (RU - 0.7) / sqrt(o$r)
  ref[, `:=`(ux = x, uy = y)]; ref[, `:=`(x = CX + s * (ux - o$x), y = CY + s * (uy - o$y))]; m <- print_grid(ref, 0.145)
  cat("dots drawn", nrow(m), "of", nrow(ref), "; map", round(s * diff(range(ref$ux)), 1), "x", round(s * diff(range(ref$uy)), 1), "mm\n")
  # class names on white inside the disc: everything from the ring outwards is closed to names
  out <- CJ(x = seq(0.15, W, 0.3), y = seq(0.15, H, 0.3)); out <- out[(x - CX)^2 + (y - CY)^2 > (RU - 0.25)^2]
  own <- main_islands(m[, .(x, y, island = broad)], ORD)
  lab <- best_names(data.table(label = unname(SHORT[ORD]), island = ORD), own, W, H, boxes = NULL, pt = 5, dia = 0.17, pad = 0.5, keep_off = out, face = "bold", leader_from = 1.4, margin = 0.4, max_d = 9, cross_ok = TRUE, clear = TRUE, max_fh = 0, leader_clear = 1.6)
  oi <- at_island(lab, own, W, H, keep_off = out); lab <- oi$lab; cat("names on white beside their island:", sum(!(lab$island %in% oi$box$island)), "; at their island on a white ground:", paste(lab$label[lab$island %in% oi$box$island], collapse = ", "), "\n")
  if (!is.null(oi$box)) print(oi$box[, .(island, covered_dots, largest_share_of_one_island_covered = round(largest_share_of_one_island_covered, 3), that_island)])
  nmp <- rbindlist(lapply(seq_len(n), function(i) { r <- seq(BAND$id[2], RL + tw[i], by = 0.3); data.table(x = CX + r * sin(tm[i] * rad), y = CY + r * cos(tm[i] * rad)) }))
  rim <- data.table(x = CX + BAND$id[2] * sin(seq(0, 2 * pi, length.out = 721)), y = CY + BAND$id[2] * cos(seq(0, 2 * pi, length.out = 721)))
  free <- function(bx) nmp[x > bx[1] - 1.5 & x < bx[3] + 1.5 & y > bx[2] - 1.5 & y < bx[4] + 1.5, .N] == 0 && rim[x > bx[1] - 0.8 & x < bx[3] + 0.8 & y > bx[2] - 0.8 & y < bx[4] + 0.8, .N] == 0
  BLK <- list(list(list("t", kl[1], GREY, "plain"), list("t", kl[2], GREY, "plain")),
              list(list("t", kl[3], "#111111", "bold"), list("sw", kl[4], CELL_COL, "plain"), list("sw", kl[5], DONOR_COL, "plain")),
              c(list(list("t", kl[6], "#111111", "plain")), lapply(1:4, function(i) list("sw", RN4[i], REG_COL[i], "plain"))),
              c(list(list("t", kl[7], "#111111", "plain")), lapply(1:4, function(i) list("sw", AGE[i], AGE_COL[i], "plain"))))
  bh <- vapply(BLK, length, 0L) * KP; YTOP <- H - 4.6; YBOT <- 0.9; gapk <- (YTOP - YBOT - sum(bh)) / (length(BLK) - 1); stopifnot(gapk >= 1.4)       # below the panel letter, down to the foot of the panel
  ytops <- YTOP - c(0, cumsum(bh + gapk)[-length(bh)])
  KB <- lapply(seq_along(BLK), function(j) { rows <- BLK[[j]]; ytop <- ytops[j]; out <- list(kt = list(), ks = list(), box = c(XK, ytop - bh[j], XK + KW, ytop))
    for (i in seq_along(rows)) { r <- rows[[i]]; y <- ytop - (i - 0.5) * KP
      if (r[[1]] == "sw") { out$ks[[length(out$ks) + 1]] <- data.table(x = XK, y = y, f = r[[3]]); out$kt[[length(out$kt) + 1]] <- data.table(x = XK + 2.0, y = y, t = r[[2]], col = "#111111", face = "plain") }
      else out$kt[[length(out$kt) + 1]] <- data.table(x = XK, y = y, t = r[[2]], col = r[[3]], face = r[[4]]) }
    cat(sprintf("key block %d: %.1f..%.1f x %.1f..%.1f mm, free of the wheel %s\n", j, XK, XK + KW, ytop - bh[j], ytop, free(out$box))); stopifnot(free(out$box)); out })
  kt <- rbindlist(lapply(KB, function(b) rbindlist(b$kt))); ks <- rbindlist(lapply(KB, function(b) rbindlist(b$ks)))
  pb <- mm_canvas(W, H) + dots(m, unname(B19[m$broad]), 0.17) +
    geom_arc_bar(data = A, aes(x0 = CX, y0 = CY, r0 = r0, r = r, start = s, end = e, group = k, fill = I(fill)), colour = NA) +
    geom_text(data = L, aes(x, y, label = t, angle = a, hjust = h), family = "Arial", size = A5, colour = "#1F1F1F") +
    white_grounds(oi$box) + label_layers(lab, colour = unname(DARK[lab$island]), face = "bold", lead = "#8C8C8C") +
    geom_rect(data = ks, aes(xmin = x, xmax = x + sq, ymin = y - sq / 2, ymax = y + sq / 2), fill = ks$f, colour = NA) +
    geom_text(data = kt[face == "plain"], aes(x, y, label = t), colour = kt[face == "plain"]$col, hjust = 0, vjust = 0.5, family = "Arial", size = A5) +
    geom_text(data = kt[face == "bold"], aes(x, y, label = t), colour = kt[face == "bold"]$col, hjust = 0, vjust = 0.5, family = "Arial", fontface = "bold", size = A5)
  wt(data.table(class = ORD, name_on_the_ring = nm, name_on_the_map = unname(SHORT[ORD]), cells = st$n_cells, donors = st$n_donors, fitted_cells_in_the_map = ref[, .N, by = broad][match(ORD, broad)]$N, dots = m[, .N, by = broad][match(ORD, broad)]$N,
                name_has_line = lab$leader[match(ORD, lab$island)], name_on_a_white_ground_at_the_island = ORD %in% oi$box$island), "Fig1b_classes.tsv")
  if (!is.null(oi$box)) wt(oi$box[, .(class = island, covered_dots, largest_share_of_one_island_covered, that_island)], "Fig1b_names_on_white_ground.tsv")
  PROV$b <- prov("panel b")
  save_r_panel(pb, "Fig1b", W, H, OUT, legend_boxes_mm = lapply(KB, function(b) legend_box(b$box[1] - 0.4, b$box[2] - 0.3, b$box[3] + 0.4, b$box[4] + 0.3, H)), provenance = PROV$b)
  LOG$b <- list(map_cells = nrow(ref), dots = nrow(m), ring_centre = c(CX, CY), names_with_line = sum(lab$leader), map_radius_mm = RU, key_blocks = lapply(KB, function(b) round(b$box, 2)))
})

# ======================================================================================================================= f
if ("f" %in% only) panel("f", {
  W <- PW[["f"]]; H <- PH[["f"]]
  ref <- fread(file.path(MAPS, "panorama_reference.tsv.gz")); q <- fread(file.path(MAPS, "external_on_panorama.tsv.gz")); rep_ <- jsonlite::read_json(file.path(MAPS, "placement_report.json"))
  stopifnot(nrow(ref) == 250133, nrow(q) == 309330)
  ann <- q[pred_broad %in% ORD]; und <- nrow(q) - nrow(ann); stopifnot(nrow(ann) == 308659, und == 671)
  KT <- c("Reference", sprintf("%s cells", fmt(nrow(ref))), "Unseen query", sprintf("%s cells", fmt(nrow(ann)))); KDY <- c(0, 2.4, 6.0, 8.4)
  KW <- 2.6 + max(text_w(KT, 5)) + 0.8; KH <- 1.6 + max(KDY) + 1.6
  WIDE <- W / H > 1.9
  m <- fit_map(ref$x, ref$y, c(if (WIDE) 0.4 + KW + 1.0 else 2.6, 2.4, W - 2.6, H - 4.4)); ref[, `:=`(x = m$fx(x), y = m$fy(y))]; ann[, `:=`(x = m$fx(x), y = m$fy(y))]
  stopifnot(min(ann$x) > 0.3, max(ann$x) < W - 0.3, min(ann$y) > 0.3, max(ann$y) < H - 0.3)
  gr <- print_grid(ref, 0.145); gq <- print_grid(ann, 0.145)
  LIGHT <- blend_hex(unname(eye_col("direction", "ns")), 0.70); QCOL <- EYE_EXPR_HEX[4]
  cat("reference cells", nrow(ref), "dots", nrow(gr), "| query cells", nrow(ann), "dots", nrow(gq), "| map box (mm)", round(m$box, 1), "\n")
  allg <- rbind(gr[, .(x, y)], gq[, .(x, y)]); cnt <- function(x0, y0) allg[x > x0 - 0.4 & x < x0 + KW + 0.4 & y > y0 - 0.4 & y < y0 + KH + 0.4, .N]
  cand <- data.table(corner = c("left band, middle", "top right", "bottom right", "bottom left", "top left"), x0 = c(0.4, W - KW - 0.6, W - KW - 0.6, 0.6, 5.0), y0 = c((H - KH) / 2, H - KH - 0.6, 0.6, 0.6, H - KH - 0.6))
  if (!WIDE) cand <- cand[corner != "left band, middle"]
  cand[, n := mapply(cnt, x0, y0)]; cat("dots under the key:", paste(sprintf("%s %d", cand$corner, cand$n), collapse = ", "), "\n")
  if (all(cand$n > 0)) stop("no corner is free of cells for the key")
  kc <- cand[n == 0][1]
  LEG <- data.table(x0 = c(0, kc$x0), y0 = c(H - 4, kc$y0), x1 = c(4, kc$x0 + KW), y1 = c(H, kc$y0 + KH))
  own <- main_islands(gr[, .(x, y, island = broad)], ORD)
  lab <- best_names(data.table(label = unname(BLAB[ORD]), island = ORD), own, W, H, boxes = LEG, pt = 5, dia = 0.17, pad = 0.6, keep_off = gq[, .(x, y)], face = "bold", leader_from = 1.8, max_d = 9, cross_ok = TRUE, clear = TRUE, max_fh = 0, leader_clear = 0.9, satellite = " (other island)")   # f: 0.9 mm - with 1.6 mm (as in b) 'Ciliary muscle' lost its line and stood between three islands
  oi <- at_island(lab, own, W, H, boxes = LEG, also = gq[, .(x, y, island = paste(pred_broad, "(query)"))], weight = function(k, me) ifelse(k == me | startsWith(k, paste0(me, " (other")), 0.08, 1), abut = 0.10); lab <- oi$lab; cat("names on white beside their island:", sum(!(lab$island %in% oi$box$island)), "; at their island on a white ground:", paste(lab$label[lab$island %in% oi$box$island], collapse = ", "), "\n")
  if (!is.null(oi$box)) { print(oi$box[, .(island, covered_dots, largest_share_of_one_island_covered = round(largest_share_of_one_island_covered, 3), that_island)]); wt(oi$box[, .(class = island, covered_dots, largest_share_of_one_island_covered, that_island)], "Fig1f_names_on_white_ground.tsv") }
  for (k in c("Ciliary_Muscle", "CB_NPCE")) {
    i <- which(lab$island == k); stopifnot(length(i) == 1); if (lab$leader[i]) next
    me <- own[island == k]; w <- text_w(lab$label[i], 5, "bold") / 2 + 0.3; h <- 5 * 25.4 / 72 * 0.46 + 0.3; cx <- stats::median(me$x); cy <- stats::median(me$y)
    sx <- min(max(cx, lab$x[i] - w), lab$x[i] + w); sy <- min(max(cy, lab$y[i] - h), lab$y[i] + h)                                       # point of the name's box nearest to the middle of its island
    len <- sqrt((cx - sx)^2 + (cy - sy)^2); if (len <= 1.5) { cat("no line for", k, ": its name stands at its island\n"); next }; f <- min(1, 4 / len); tx <- sx + f * (cx - sx); ty <- sy + f * (cy - sy)  # at most 4 mm long
    t <- seq(0.1, 1, length.out = 40); oth <- rbind(own[island != k & !startsWith(island, paste0(k, " (")), .(x, y)], gq[pred_broad != k, .(x, y)])
    clear <- sqrt(min(vapply(t, function(a) min((oth$x - (sx + a * (tx - sx)))^2 + (oth$y - (sy + a * (ty - sy)))^2), 0)))
    cat(sprintf("line for %s: %.1f mm long, %.2f mm from the nearest cell of another class\n", k, f * len, clear)); if (clear <= 0.2) { cat("no line for", k, ": it would touch the cells of another class\n"); next }
    set(lab, i, "lx", sx); set(lab, i, "ly", sy); set(lab, i, "tx", tx); set(lab, i, "ty", ty); set(lab, i, "leader", TRUE)
  }
  kx <- kc$x0 + 0.5; ky <- kc$y0 + KH - 1.6
  pf <- mm_canvas(W, H) + dots(gr, LIGHT, 0.17) + dots(gq, QCOL, 0.17) +
    white_grounds(oi$box) + label_layers(lab, colour = "#4D4D4D", face = "bold", lead = "#8C8C8C") +
    annotate("point", x = kx + 0.6, y = ky - KDY[c(1, 3)], colour = c(LIGHT, QCOL), size = pt_mm(1.0), stroke = 0, shape = 16) +
    annotate("text", x = kx + 2.0, y = ky - KDY, label = KT, hjust = 0, vjust = 0.5, family = "Arial", size = A5, colour = c("#222222", "#4D4D4D")[c(1, 2, 1, 2)])
  ex <- rep_$by_query_set[["two public datasets"]]; n_coh <- ann[, .N, keyby = cohort]
  wt(merge(data.table(class = ORD), ann[, .(query_cells = .N), by = .(class = pred_broad)], by = "class", all.x = TRUE)[match(ORD, class)][, .(class, query_cells = fifelse(is.na(query_cells), 0L, query_cells))], "Fig1f_query_cells_by_class.tsv")
  PROV$f <- prov("panel f")
  save_r_panel(pf, "Fig1f", W, H, OUT, legend_boxes_mm = list(legend_box(kc$x0, kc$y0, kc$x0 + KW, kc$y0 + KH, H)), provenance = PROV$f)
  LOG$f <- list(query_cells = nrow(ann), query_dots = nrow(gq), reference_dots = nrow(gr), key_corner = kc$corner, names_with_line = sum(lab$leader))
})

lg <- file.path(SRC, sprintf("Fig1_log_%s.json", paste(only, collapse = ""))); dir.create(SRC, showWarnings = FALSE, recursive = TRUE); tmp <- paste0(lg, ".tmp", Sys.getpid())
jsonlite::write_json(LOG, tmp, auto_unbox = TRUE, pretty = TRUE, digits = NA, null = "null"); stopifnot(file.rename(tmp, lg))
cat("FIG1 b f DONE:", paste(names(PROV), collapse = " "), "\n")
if (any(grepl("^failed_", names(LOG)))) { cat("FAILED PANELS:", paste(sub("^failed_", "", grep("^failed_", names(LOG), value = TRUE)), collapse = " "), "\n"); quit(status = 1) }
