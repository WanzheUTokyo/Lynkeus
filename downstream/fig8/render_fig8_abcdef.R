#!/usr/bin/env Rscript
# Figure 8, panels a to f.
#   a  organoid cells on the adult reference map, coloured by culture day
#   b  assignment of the cells of each author label to the adult major classes
#   c  density of the cells of the NR2E3-deficient and of the corrected line on the adult map, and the log2 ratio of the two
#   d  UMAP of the photoreceptor lineage, coloured by pseudotime, with the lineage curves
#   e  pseudotime by culture day
#   f  mean rod-cone margin of the three lines along the pseudotime of the rod lineage
options(warn = 1)
HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(HERE, "..", "common", "lynkeus_common.R"))
D <- rel_path("analyses/figure_inputs/Figure8/base/data"); C11 <- rel_path("analyses/organoid_pseudotime")
SRC <- src_path("Fig8"); MAPS <- src_path("maps"); OUT <- NULL
LET <- c("a", "b", "c", "d", "e", "f"); only <- LET[vapply(LET, want, TRUE)]
SCRIPT <- "fig8/render_fig8_abcdef.R"
PW <- list(); PH <- list()
for (k in LET) { s <- panel_size(paste0("Fig8", k)); PW[[k]] <- s[["W"]]; PH[[k]] <- s[["H"]] }
ORG <- eye_set("organoid_condition")
LINE_COL <- c(nd_control = blend_hex(ORG[["Control"]], 0.45), iso_control = ORG[["Control"]], nr2e3_null = ORG[["NR2E3_loss"]])
LINE_LAB <- c(nd_control = "Healthy", iso_control = "Corrected", nr2e3_null = "NR2E3-null")
ramp_of <- function(stops) { cr <- grDevices::colorRamp(stops, space = "Lab"); function(t) { q <- cr(pmin(pmax(t, 0), 1)); grDevices::rgb(q[, 1], q[, 2], q[, 3], maxColorValue = 255) } }
DAYC <- ramp_of(EYE_SCORE_HEX[2:5]); day_col <- function(d) DAYC((d - 40) / 240)
PTC <- ramp_of(EYE_EXPR_HEX[2:5])
PROV <- list(); LOG <- list()
panel <- function(id, expr) tryCatch(expr, error = function(e) { cat(sprintf("PANEL %s FAILED: %s\n", id, conditionMessage(e))); LOG[[paste0("failed_", id)]] <<- conditionMessage(e) })
prov <- function(fn) list(script = SCRIPT, panel = fn)
wt <- function(d, n) { dir.create(SRC, showWarnings = FALSE, recursive = TRUE); tmp <- file.path(SRC, paste0(".", n, ".tmp")); fwrite(d, tmp, sep = "\t", na = "NA"); stopifnot(file.rename(tmp, file.path(SRC, n))) }
lwp <- function(pt) pt / (0.75 * .pt)
fmt <- function(v) format(v, big.mark = ",", trim = TRUE)
# horizontal colour bar of opaque vector steps at (x, y) mm with tick labels under it and a title above it
bar_h <- function(x, y, w, h, cols, at, labels, title) {
  n <- length(cols); k <- seq_len(n) - 1; d <- data.table(x0 = x + k * w / n, x1 = x + (k + 1) * w / n, f = cols); l <- data.table(x = x + at * w, t = labels)
  list(geom_rect(data = d, aes(xmin = x0, xmax = x1, ymin = y, ymax = y + h), fill = d$f, colour = d$f, linewidth = lwp(0.25)),
       annotate("rect", xmin = x, xmax = x + w, ymin = y, ymax = y + h, fill = NA, colour = "#475569", linewidth = lwp(0.3)),
       geom_segment(data = l, aes(x = x, xend = x, y = y, yend = y - 0.5), colour = "#475569", linewidth = lwp(0.3), inherit.aes = FALSE),
       geom_text(data = l, aes(x = x, y = y - 0.8, label = t), family = "Arial", size = 5 / .pt, colour = "#222222", hjust = 0.5, vjust = 1, inherit.aes = FALSE),
       annotate("text", x = x, y = y + h + 0.8, label = title, family = "Arial", size = 5 / .pt, colour = "#111111", hjust = 0, vjust = 0))
}

# ======================================================================================================================= a
if ("a" %in% only) panel("a", {
  W <- PW[["a"]]; H <- PH[["a"]]
  ref <- fread(file.path(MAPS, "panorama_reference.tsv.gz")); org <- fread(file.path(MAPS, "organoid_on_panorama.tsv.gz")); rep_ <- jsonlite::read_json(file.path(MAPS, "placement_report.json"))
  DAYS <- c(D40 = 40, D80 = 80, D120 = 120, D130 = 130, D160 = 160, D260 = 260, D280 = 280)
  stopifnot(nrow(ref) == 250133, nrow(org) == 142179, all(org$author_timepoint %in% names(DAYS)), setequal(unique(ref$broad), names(EYE_BROAD19_COL)))
  org[, day := unname(DAYS[author_timepoint])]
  m <- fit_map(ref$x, ref$y, c(2.6, 2.4, W - 2.6, H - 4.4)); ref[, `:=`(x = m$fx(x), y = m$fy(y))]; org[, `:=`(x = m$fx(x), y = m$fy(y))]
  stopifnot(min(org$x) > 0.3, max(org$x) < W - 0.3, min(org$y) > 0.3, max(org$y) < H - 0.3)
  gr <- print_grid(ref, 0.145); go <- print_grid(org, 0.145); go[, col := day_col(day)]
  LIGHT <- blend_hex(unname(eye_col("direction", "ns")), 0.70)
  cat("reference cells", nrow(ref), "dots", nrow(gr), "| organoid cells", nrow(org), "dots", nrow(go), "| map box (mm)", round(m$box, 1), "\n")
  KEYS <- c("Rod", "Cone", "BC", "AC", "HC", "RGC", "MG", "Astrocyte", "Microglia", "RPE", "CB_NPCE")
  NAME <- EYE_BROAD19_LABEL[KEYS]; NAME[["Astrocyte"]] <- "Astro"
  n_cls <- org[, .N, by = neighbour_majority]
  # key (culture-day ramp and the grey of the reference) in a corner without cells
  KW <- 23.0; KH <- 9.4; allg <- rbind(gr[, .(x, y)], go[, .(x, y)])
  cnt <- function(x0, y0) allg[x > x0 - 0.4 & x < x0 + KW + 0.4 & y > y0 - 0.4 & y < y0 + KH + 0.4, .N]
  cand <- data.table(corner = c("top right", "bottom right", "bottom left", "top left"), x0 = c(W - KW - 0.6, W - KW - 0.6, 0.6, 5.0), y0 = c(H - KH - 0.6, 0.6, 0.6, H - KH - 0.6))
  cand[, n := mapply(cnt, x0, y0)]; cat("dots under the key:", paste(sprintf("%s %d", cand$corner, cand$n), collapse = ", "), "\n")
  if (all(cand$n > 0)) stop("no corner is free of cells for the key")
  kc <- cand[n == 0][1]
  LEG <- data.table(x0 = c(0, kc$x0), y0 = c(H - 4, kc$y0), x1 = c(4, kc$x0 + KW), y1 = c(H, kc$y0 + KH))                               # panel letter, key
  own <- gr[, .(x, y, island = broad)]
  for (k in KEYS) {                                                         # a class has several islands: its name stands at the island on which most of the organoid cells of the class fall (fewer than 30 such cells: at its largest island)
    i <- which(own$island == k); o <- go[neighbour_majority == k]; il <- island_labels(c(own$x[i], o$x), c(own$y[i], o$y)); li <- il[seq_along(i)]; lo <- il[-seq_along(i)]
    best <- as.integer(names(which.max(table(if (length(lo) >= 30 && any(lo %in% li)) lo[lo %in% li] else li))))
    set(own, i = i[li != best], j = "island", value = paste0(k, " (other island)")) }
  lab <- place_labels(data.table(label = unname(NAME[KEYS]), island = KEYS), own, W, H, boxes = LEG, pt = 5, dia = 0.17, pad = 0.6, keep_off = go[, .(x, y)], face = "bold", leader_from = 1.8, cross_ok = TRUE, clear = TRUE)
  kx <- kc$x0 + 0.6; ky <- kc$y0
  pa <- mm_canvas(W, H) + dots(gr, LIGHT, 0.17) + dots(go, go$col, 0.17) +
    label_layers(lab, colour = "#4D4D4D", face = "bold", lead = "#8C8C8C") +
    bar_h(kx, ky + 5.6, 12.0, 1.3, day_col(seq(40, 280, length.out = 48)), c(0, 0.5, 1), c("40", "160", "280"), "Culture day") +
    annotate("point", x = kx + 0.6, y = ky + 1.1, colour = LIGHT, size = pt_mm(1.0), stroke = 0, shape = 16) +
    annotate("text", x = kx + 2.0, y = ky + 1.1, label = "Adult reference", hjust = 0, vjust = 0.5, family = "Arial", size = 5 / .pt, colour = "#222222")
  oo <- rep_$by_query_set$organoid
  wt(merge(data.table(class = names(EYE_BROAD19_COL)), n_cls, by.x = "class", by.y = "neighbour_majority", all.x = TRUE)[, .(class, organoid_cells_whose_neighbours_vote_for_it = fifelse(is.na(N), 0L, N), named_in_the_panel = class %in% KEYS)], "Fig8a_cells_by_class.tsv")
  PROV$a <- prov("panel a")
  save_r_panel(pa, "Fig8a", W, H, OUT, legend_boxes_mm = list(legend_box(kc$x0, kc$y0, kc$x0 + KW, kc$y0 + KH, H)), provenance = PROV$a)
  LOG$a <- list(organoid_cells = nrow(org), organoid_dots = nrow(go), reference_dots = nrow(gr), key_corner = kc$corner, names_with_line = sum(lab$leader))
})

# ======================================================================================================================= b
if ("b" %in% only) panel("b", {
  suppressPackageStartupMessages(library(ggalluvial))
  W <- PW[["b"]]; H <- PH[["b"]]
  ct <- fread(file.path(D, "8b_crosstab_counts_assigned.tsv")); fr <- fread(file.path(D, "8b_crosstab_fraction_assigned.tsv"))
  ROWS <- ct$author_group; COLS <- setdiff(names(ct), "author_group")
  stopifnot(length(ROWS) == 11, identical(COLS, c("Rod", "Cone", "BC", "AC", "HC", "RGC", "MG", "Astrocyte", "Microglia", "RPE")), identical(fr$author_group, ROWS))
  long <- melt(ct, id.vars = "author_group", variable.name = "class", value.name = "n"); long[, class := as.character(class)]
  long[, w := n / sum(n), by = author_group]
  mf <- melt(fr, id.vars = "author_group", variable.name = "class", value.name = "f"); mf[, class := as.character(class)]
  chk <- merge(long, mf, by = c("author_group", "class")); stopifnot(nrow(chk) == nrow(long), max(abs(chk$w - chk$f)) < 1e-6)
  tot <- long[, .(n = sum(n)), by = author_group][match(ROWS, author_group)]
  d <- long[n > 0]
  AK <- paste0("author:", ROWS); CK <- paste0("class:", COLS)
  d[, `:=`(a_f = factor(paste0("author:", author_group), levels = AK), c_f = factor(paste0("class:", class), levels = CK), flow = paste0("flow:", class))]
  B19 <- EYE_BROAD19_COL[COLS]
  FILL <- c(setNames(blend_hex(unname(B19), 0.45), paste0("flow:", COLS)), setNames(unname(B19), CK), setNames(rep("#C9CED4", length(AK)), AK))
  # geometry in mm: label zones left and right, the two axes between them; the plot area is the panel minus the margins below
  ML <- 0.6; MR <- 0.6; MT <- 5.6; MB <- 0.8; pw <- W - ML - MR; ph <- H - MT - MB
  LL <- sprintf("%s (%s)", ROWS, fmt(tot$n)); RL <- unname(EYE_BROAD19_LABEL[COLS])
  wl <- max(text_w(LL, 5)); wr <- max(text_w(RL, 5)); SW <- 3.0
  xa1 <- wl + 1.4 + SW / 2; xa2 <- pw - wr - 3.4 - SW / 2; ux <- xa2 - xa1; stopifnot(ux > 25)
  mmx <- function(mm) 1 + (mm - xa1) / ux                                     # mm from the left edge of the plot area -> x of the plot (axes at 1 and 2)
  p0 <- ggplot(d, aes(y = w, axis1 = a_f, axis2 = c_f)) +
    ggalluvial::geom_alluvium(aes(fill = flow), width = SW / ux, knot.pos = 0.40, alpha = 1, colour = "#FFFFFF", linewidth = 0.13, show.legend = FALSE) +
    ggalluvial::geom_stratum(aes(fill = after_stat(stratum)), width = SW / ux, colour = "#FFFFFF", linewidth = 0.13, show.legend = FALSE) +
    scale_fill_manual(values = FILL, guide = "none")
  st <- as.data.table(ggplot_build(p0)$data[[2]])[, .(x, stratum = as.character(stratum), ymin, ymax)]
  stopifnot(nrow(st) == length(AK) + length(CK), abs(max(st$ymax) - length(ROWS)) < 1e-6)
  YT <- length(ROWS); mmy <- ph / YT
  spread <- function(y, gap, lo, hi) { o <- order(-y); v <- y[o]; n <- length(v); v[1] <- min(v[1], hi)          # labels from the top down, each at its place or one line under the label above it; a stack that runs out at the bottom is pushed up
    for (i in seq_len(n)[-1]) v[i] <- min(v[i], v[i - 1] - gap)
    if (v[n] < lo) { v[n] <- lo; for (i in rev(seq_len(n - 1))) v[i] <- max(v[i], v[i + 1] + gap) }
    y[o] <- v; y }
  L <- st[x == 1][match(AK, stratum)]; L[, `:=`(yc = (ymin + ymax) / 2, lab = LL)]
  Rr <- st[x == 2][match(CK, stratum)]; Rr[, `:=`(yc = (ymin + ymax) / 2, lab = RL, h_mm = (ymax - ymin) * mmy)]
  Rr[, yl := spread(yc, 2.15 / mmy, 1.0 / mmy, YT - 1.0 / mmy)]; Rr[, moved := abs(yl - yc) * mmy > 0.3]
  stopifnot(all(abs(diff(sort(L$yc))) * mmy > 2.0), min(Rr$yl) * mmy > 0.9, max(Rr$yl) * mmy < ph - 0.9)
  fl <- d[w >= 0.40]; fl[, lab := sprintf("%d", round(100 * w))]
  al <- as.data.table(ggplot_build(p0)$data[[1]]); al <- al[x == 1, .(alluvium = as.integer(as.character(alluvium)), y)]
  key <- d[, .(alluvium = .I, author_group, class, w)]                       # one alluvium per row of d, in row order
  stopifnot(nrow(al) == nrow(d)); al <- merge(al, key, by = "alluvium"); fl <- merge(fl, al[, .(author_group, class, y)], by = c("author_group", "class"))
  pb <- p0 +
    geom_text(data = L, aes(x = mmx(xa1 - SW / 2 - 0.9), y = yc, label = lab), hjust = 1, vjust = 0.5, family = "Arial", size = 5 / .pt, colour = "#222222", inherit.aes = FALSE) +
    geom_segment(data = Rr[moved == TRUE], aes(x = mmx(xa2 + SW / 2 + 0.2), xend = mmx(xa2 + SW / 2 + 2.3), y = yc, yend = yl), colour = "#8C8C8C", linewidth = lwp(0.3), inherit.aes = FALSE) +
    geom_text(data = Rr, aes(x = mmx(xa2 + SW / 2 + 2.7), y = yl, label = lab), hjust = 0, vjust = 0.5, family = "Arial", size = 5 / .pt, colour = "#222222", inherit.aes = FALSE) +
    geom_text(data = fl, aes(x = mmx(xa1 + SW / 2 + 0.9), y = y, label = lab), hjust = 0, vjust = 0.5, family = "Arial", size = 5 / .pt, colour = "#111111", inherit.aes = FALSE) +
    annotate("text", x = mmx(xa1 + SW / 2), y = YT + 1.1 / mmy, label = "Author label (cells)", hjust = 1, vjust = 0, family = "Arial", size = 5 / .pt, colour = "#111111") +
    annotate("text", x = mmx(xa2 - SW / 2), y = YT + 1.1 / mmy, label = "Adult class (Lynkeus)", hjust = 0, vjust = 0, family = "Arial", size = 5 / .pt, colour = "#111111") +
    scale_y_continuous(expand = c(0, 0)) +                                    # x is the discrete scale of ggalluvial (axes at 1 and 2); the labels are placed by numbers on it
    coord_cartesian(xlim = c(mmx(0), mmx(pw)), ylim = c(0, YT), clip = "off") +
    theme_void(base_family = "Arial") + theme(plot.margin = margin(MT, MR, MB, ML, "mm"), plot.background = element_rect(fill = "#FFFFFF", colour = NA))
  wt(chk[order(match(author_group, ROWS), match(class, COLS)), .(author_group, adult_class = class, cells = n, share_of_the_author_label = round(w, 6))], "Fig8b_flows.tsv")
  pick <- function(a, c_) 100 * long[author_group == a & class == c_]$w
  PROV$b <- prov("panel b")
  save_r_panel(pb, "Fig8b", W, H, OUT, legend_boxes_mm = list(), provenance = PROV$b)
  LOG$b <- list(cells = sum(long$n), flows = nrow(d), shares_printed = nrow(fl), right_labels_moved = sum(Rr$moved))
})

# ======================================================================================================================= c
if ("c" %in% only) panel("c", {
  W <- PW[["c"]]; H <- PH[["c"]]
  g <- fread(file.path(SRC, "Fig8c_density_grid.tsv.gz")); rec <- jsonlite::read_json(file.path(SRC, "Fig8c_record.json")); ref <- fread(file.path(MAPS, "panorama_reference.tsv.gz"))
  lims <- unlist(rec$limits); mt <- rec[["main time course"]]
  stopifnot(nrow(g) == 90000, mt$cells_per_line == 21882)
  py <- 8.6; mh <- H - 3.6 - py; sc <- mh / (lims[4] - lims[3]); mw <- sc * (lims[2] - lims[1]); gap <- (W - 3 * mw) / 3; stopifnot(gap > 1.0); px <- gap / 2 + (0:2) * (mw + gap)
  g[, `:=`(x = (x - lims[1]) * sc, y = (y - lims[3]) * sc)]
  B <- g[, .(x, y, z = reference)]; lev <- rec$silhouette_level_share_of_max * max(B$z)
  A <- g[, .(x, y, z = null)]; C <- g[, .(x, y, z = corrected)]; R <- g[, .(x, y, r = log2_ratio)]
  mx <- max(A$z, C$z); br <- c(mx * 2^(-8:-1), Inf)                          # eight classes, each twice the one before: the cells crowd on a few spots, so equal steps would show only those
  rb <- c(-Inf, -1, -0.6, -0.3, -0.12, 0.12, 0.3, 0.6, 1, Inf); rc <- RATIO_COL; rc[5] <- NA
  mv <- function(d, k) { d <- copy(d); d[, `:=`(x = x + px[k], y = y + py)]; d }
  cls <- function(k, d, breaks, cols, val) { d <- mv(d, k); lapply(which(!is.na(cols)), function(i) geom_contour_filled(data = d, aes(x, y, z = .data[[val]]), breaks = breaks[i + 0:1], fill = cols[i])) }
  sil <- function(k) silhouette_layers(mv(B, k), lev); line <- function(k) geom_contour(data = mv(B, k), aes(x, y, z = z), breaks = lev, colour = "#8A97A6", linewidth = 0.2)
  NM <- c("NR2E3-null", "Corrected", "NR2E3-null against corrected")
  ttl <- annotate("text", x = px + mw / 2, y = H - 1.9, label = NM, family = "Arial", size = text_pt(5.5), colour = "#111111", vjust = 0.5)
  # the adult rod and cone islands are named on the third map, on white (outside the silhouette)
  rr <- copy(ref); rr[, `:=`(x = (x - lims[1]) * sc + px[3], y = (y - lims[3]) * sc + py)]
  own <- print_grid(rr, 0.3); ob <- own[, .(x, y)]; own <- own[, .(x, y, island = broad)]
  for (k in c("Rod", "Cone")) { i <- which(own$island == k); set(own, i = i[!largest_island(own$x[i], own$y[i], cell = 0.6)], j = "island", value = paste0(k, " (other island)")) }   # the name belongs to the largest island of the class
  pl <- place_labels(data.table(label = c("Rod", "Cone"), island = c("Rod", "Cone")), own, W, H, boxes = data.table(x0 = c(0, 0, 0), y0 = c(0, H - 3.6, 0), x1 = c(W, W, px[3] - 0.4), y1 = c(py - 0.2, H, H)),
                     dia = 0.9, keep_off = ob, leader_from = 1.2, margin = 0.4, cross_ok = TRUE)
  r1 <- px[1] + mw + gap / 2 - 13; r2 <- px[3] + mw / 2 - 13
  pc <- mm_canvas(W, H) + sil(1) + cls(1, A, br, DENSITY_RAMP, "z") + line(1) + sil(2) + cls(2, C, br, DENSITY_RAMP, "z") + line(2) + sil(3) + cls(3, R, rb, rc, "r") + line(3) + ttl +
    label_layers(pl, colour = "#333F4D") +
    bar_h(r1, 3.4, 26, 1.4, c(SILHOUETTE, DENSITY_RAMP), c(0.06, 0.94), c("Low", "High"), "Cell density (each step doubles)") +
    bar_h(r2, 3.4, 26, 1.4, replace(RATIO_COL, 5, SILHOUETTE), c(1 / 9, 0.5, 8 / 9), c("−1", "0", "1"), "log2 (NR2E3-null / corrected)")
  dd <- rbindlist(lapply(mt$culture_days, as.data.table))
  wt(dd, "Fig8c_cells_by_culture_day.tsv")
  sb <- rec[["separate batch"]]
  PROV$c <- prov("panel c")
  save_r_panel(pc, "Fig8c", W, H, OUT, legend_boxes_mm = list(legend_box(r1 - 0.4, 0.6, r1 + 26.4, 7.4, H), legend_box(r2 - 0.4, 0.6, r2 + 26.4, 7.4, H)), provenance = PROV$c)
  LOG$c <- list(map_mm = c(mw, mh), gap_mm = gap, highest_density = mx, ratio_range = range(R$r))
})

# ======================================================================================================================= d, e, f share the lineage table
lineage <- function() {
  sl <- fread(cmd = sprintf("gzip -dc %s", shQuote(file.path(C11, "c11_pr_lineage_slingshot.tsv.gz")))); cv <- fread(file.path(C11, "c11_pr_lineage_slingshot_curves.tsv"))
  meta <- jsonlite::read_json(file.path(C11, "c11_pseudotime_meta.json")); old <- jsonlite::read_json(file.path(D, "panel_checks.json"))
  stopifnot(nrow(sl) == 52940, meta$n_cells == 52940, setequal(unique(cv$lineage), c("Rod", "Cone")))
  list(sl = sl, cv = cv, meta = meta, old = old)
}

if ("d" %in% only) panel("d", {
  W <- PW[["d"]]; H <- PH[["d"]]; Lg <- lineage(); sl <- Lg$sl; cv <- Lg$cv
  m <- fit_map(sl$ux, sl$uy, c(2.4, 2.4, W - 2.4, H - 4.4)); sl[, `:=`(x = m$fx(ux), y = m$fy(uy))]; cv[, `:=`(px = m$fx(x), py = m$fy(y))]; setorder(cv, lineage, idx)
  g <- print_grid(sl, 0.145); g[, col := PTC(pseudotime01)]
  cat("cells", nrow(sl), "dots drawn", nrow(g), "map box (mm)", round(m$box, 1), "\n")
  CL <- c(RPC = "RPC", Transition = "Transitional", Rod = "Rod", Cone = "Cone"); stopifnot(setequal(unique(sl$cluster), names(CL)))
  KW <- 9.6; KH <- 16.6
  cnt <- function(x0, y0) g[x > x0 - 0.4 & x < x0 + KW + 0.4 & y > y0 - 0.4 & y < y0 + KH + 0.4, .N]
  cand <- data.table(corner = c("bottom right", "top right", "bottom left", "top left"), x0 = c(W - KW - 0.6, W - KW - 0.6, 0.6, 5.0), y0 = c(0.6, H - KH - 0.6, 0.6, H - KH - 0.6))
  cand[, n := mapply(cnt, x0, y0)]; cat("dots under the key:", paste(sprintf("%s %d", cand$corner, cand$n), collapse = ", "), "\n")
  if (all(cand$n > 0)) stop("no corner is free of cells for the key")
  kc <- cand[n == 0][1]
  dense_path <- cv[, { i <- seq_len(.N - 1); rbindlist(lapply(i, function(k) { n <- max(2, ceiling(sqrt((px[k + 1] - px[k])^2 + (py[k + 1] - py[k])^2) / 0.15)); t <- seq(0, 1, length.out = n); data.table(x = px[k] + t * (px[k + 1] - px[k]), y = py[k] + t * (py[k + 1] - py[k])) })) }, by = lineage][, .(x, y)]
  LEG <- data.table(x0 = c(0, kc$x0), y0 = c(H - 4, kc$y0), x1 = c(4, kc$x0 + KW), y1 = c(H, kc$y0 + KH))
  lab <- place_labels(data.table(label = unname(CL), island = names(CL)), g[, .(x, y, island = cluster)], W, H, boxes = LEG, pt = 5.4, dia = 0.17, pad = 0.6, keep_off = dense_path, face = "bold", leader_from = 1.6, cross_ok = TRUE)
  NS <- 40; kx <- kc$x0 + 1.0; ky <- kc$y0 + 1.6; kh <- 11.0
  kb <- data.table(y0 = ky + (seq_len(NS) - 1) / NS * kh, y1 = ky + seq_len(NS) / NS * kh, f = PTC((seq_len(NS) - 0.5) / NS)); tk <- data.table(y = ky + c(0, 0.5, 1) * kh, lab = c("0", "0.5", "1"))
  pd_ <- mm_canvas(W, H) + dots(g, g$col, 0.17) +
    geom_path(data = cv, aes(px, py, group = lineage), colour = INK, linewidth = lwp(1.0), lineend = "round", arrow = arrow(length = unit(1.7, "mm"), type = "closed", angle = 24)) +
    label_layers(lab, colour = INK, pt = 5.4, face = "bold", lead = "#6B7280") +
    geom_rect(data = kb, aes(xmin = kx, xmax = kx + 1.3, ymin = y0, ymax = y1), fill = kb$f, colour = kb$f, linewidth = lwp(0.25)) +
    annotate("rect", xmin = kx, xmax = kx + 1.3, ymin = ky, ymax = ky + kh, fill = NA, colour = "#475569", linewidth = lwp(0.3)) +
    geom_segment(data = tk, aes(x = kx + 1.3, xend = kx + 1.9, y = y, yend = y), colour = "#475569", linewidth = lwp(0.3)) +
    geom_text(data = tk, aes(x = kx + 2.3, y = y, label = lab), hjust = 0, vjust = 0.5, family = "Arial", size = 5 / .pt, colour = "#222222") +
    annotate("text", x = kx - 0.6, y = ky + kh + 1.2, label = "Pseudotime", hjust = 0, vjust = 0, family = "Arial", size = 5 / .pt, colour = "#111111")
  PROV$d <- prov("panel d")
  save_r_panel(pd_, "Fig8d", W, H, OUT, legend_boxes_mm = list(legend_box(kc$x0, kc$y0, kc$x0 + KW, kc$y0 + KH, H)), provenance = PROV$d)
  LOG$d <- list(cells = nrow(sl), dots = nrow(g), key_corner = kc$corner)
})

if ("e" %in% only) panel("e", {
  W <- PW[["e"]]; H <- PH[["e"]]; Lg <- lineage(); sl <- Lg$sl
  days <- c(40, 80, 120, 160, 260); stopifnot(setequal(unique(sl$day), days))
  sl[, xi := match(day, days)]
  qs <- sl[, .(q1 = quantile(pseudotime01, 0.25), md = median(pseudotime01), q3 = quantile(pseudotime01, 0.75), n = .N), keyby = .(day, xi)]
  stopifnot(max(abs(qs$md - unlist(Lg$old$d_median_pt_by_day)[as.character(days)])) < 1e-4, all(qs$n == unlist(Lg$old$d_n_by_day)[as.character(days)]))
  dc <- stats::setNames(vapply(days, day_col, ""), as.character(days)); sl[, fillc := unname(dc[as.character(day)])]
  pe <- ggplot() +
    geom_violin(data = sl, aes(x = xi, y = pseudotime01, group = xi, fill = I(fillc)), scale = "width", width = 0.8, trim = TRUE, colour = "#555555", linewidth = lwp(0.3)) +
    geom_segment(data = qs, aes(x = xi, xend = xi, y = q1, yend = q3), colour = INK, linewidth = lwp(0.9)) +
    geom_point(data = qs, aes(x = xi, y = md), shape = 21, fill = "#FFFFFF", colour = INK, size = pt_mm(1.0), stroke = 0.25) +
    scale_x_continuous(breaks = seq_along(days), labels = as.character(days), limits = c(0.45, length(days) + 0.55), expand = c(0, 0)) +
    scale_y_continuous(breaks = seq(0, 1, 0.2), labels = c("0", "0.2", "0.4", "0.6", "0.8", "1"), expand = c(0, 0)) +
    coord_cartesian(ylim = c(-0.02, 1.02)) + labs(x = "Culture day", y = "Pseudotime") + theme_eye() +
    theme(axis.text = element_text(size = 5.2), axis.title = element_text(size = 5.4), plot.margin = margin(3.0, 0.8, 0.6, 0.6, "mm"))
  wt(qs[, .(culture_day = day, cells = n, first_quartile = round(q1, 4), median = round(md, 4), third_quartile = round(q3, 4))], "Fig8e_pseudotime_by_day.tsv")
  PROV$e <- prov("panel e")
  save_r_panel(pe, "Fig8e", W, H, OUT, legend_boxes_mm = list(), provenance = PROV$e)
  LOG$e <- list(medians = as.list(setNames(round(qs$md, 4), qs$day)))
})

if ("f" %in% only) panel("f", {
  suppressPackageStartupMessages(library(plot3D))
  W <- PW[["f"]]; H <- PH[["f"]]; Lg <- lineage(); sl <- Lg$sl; old <- Lg$old
  E <- fread(file.path(D, "8e_margin_along_pseudotime.tsv")); LINES <- c("nd_control", "iso_control", "nr2e3_null")
  rl <- sl[w_Rod > 0.5 & !is.na(pt_Rod)]; rl[, pt := pt_Rod / max(pt_Rod)]
  stopifnot(nrow(rl) == old$e_n_rod_lineage, all(rl[, .N, by = author_line][match(LINES, author_line)]$N == unlist(old$e_n_by_line)[LINES]), setequal(E$line, LINES),
            nrow(E) == 60, !anyNA(E$mean), !anyNA(E$lo), !anyNA(E$hi), all(E$lo <= E$mean & E$mean <= E$hi))
  piv <- dcast(E, bin ~ line, value.var = "mean"); piv[, diff := nr2e3_null - (nd_control + iso_control) / 2]
  first_div <- piv[!is.na(diff) & diff < -0.1, min(bin)]; pt_div <- E[bin == first_div, mean(pt_mid)]
  stopifnot(first_div == old$e_first_divergent_bin, abs(pt_div - old$e_pt_at_divergence) < 1e-9)
  x0 <- max(E[, min(pt_mid), by = line]$V1); x1 <- min(E[, max(pt_mid), by = line]$V1); gx <- seq(x0, x1, length.out = 96)             # the stretch of pseudotime that all three lines cover
  Z <- vapply(LINES, function(ln) { e <- E[line == ln][order(pt_mid)]; stats::approx(e$pt_mid, e$mean, xout = gx)$y }, numeric(length(gx)))
  stopifnot(!anyNA(Z), ncol(Z) == 3)
  ZT <- seq(0, 0.6, 0.2); ZL <- c(min(floor(min(E$lo) * 20) / 20, -0.05), ceiling(max(E$hi) * 20) / 20); XT <- seq(0, 1, 0.2); YL <- c(0.45, 3.55); HW <- 0.29
  stopifnot(min(E$lo) > ZL[1], max(E$hi) < ZL[2], min(E$pt_mid) > 0, max(E$pt_mid) < 1)
  RAMP <- grDevices::colorRampPalette(c("#244C73", "#2A788E", "#22A884", "#7AD151", "#FDE725"), space = "Lab")(120)
  PHI <- 20; THETA <- -35; CX <- 5 / 6; GRID <- "#DCE3EA"; AXC <- "#475569"
  ORDER <- c("nr2e3_null", "iso_control", "nd_control")                      # front to back: the NR2E3-null ribbon stands in front, where it hides nothing
  Zo <- Z[, ORDER]; pmat <- NULL
  draw_f <- function() {
    par(mai = c(0.20, 0.24, 0.03, 0.44), family = "Arial", ps = 6, xpd = NA)
    pm <- plot3D::ribbon3D(x = gx, y = seq_along(ORDER), z = Zo, along = "x", space = 1 - 2 * HW, colvar = Zo, col = RAMP, clim = ZL, border = NA, facets = TRUE,
                           phi = PHI, theta = THETA, d = 5, expand = 0.88, xlim = c(0, 1), ylim = YL, zlim = ZL, bty = "n", axes = FALSE, box = FALSE, colkey = FALSE, plot = FALSE)
    seg <- function(a, b, col = GRID, lwd = 0.6, lty = 1) plot3D::segments3D(x0 = a[[1]], y0 = a[[2]], z0 = a[[3]], x1 = b[[1]], y1 = b[[2]], z1 = b[[3]], col = col, lwd = lwd, lty = lty, add = TRUE, plot = FALSE)
    n6 <- length(XT); n4 <- length(ZT)
    # floor, left wall (x = 0) and back wall (far y): grid lines at the tick values
    seg(list(XT, rep(YL[1], n6), rep(ZL[1], n6)), list(XT, rep(YL[2], n6), rep(ZL[1], n6)))
    seg(list(rep(0, n4), rep(YL[1], n4), ZT), list(rep(0, n4), rep(YL[2], n4), ZT))
    seg(list(rep(0, n4), rep(YL[2], n4), ZT), list(rep(1, n4), rep(YL[2], n4), ZT))
    seg(list(XT, rep(YL[2], n6), rep(ZL[1], n6)), list(XT, rep(YL[2], n6), rep(ZL[2], n6)))
    # the edges that carry the axes: the floor and the vertical edge at the far left
    seg(list(c(0, 0, 1, 0), c(YL[1], YL[1], YL[1], YL[2]), rep(ZL[1], 4)), list(c(1, 0, 1, 1), c(YL[1], YL[2], YL[2], YL[2]), rep(ZL[1], 4)), col = AXC, lwd = 0.7)
    seg(list(0, YL[2], ZL[1]), list(0, YL[2], ZL[2]), col = AXC, lwd = 0.7)
    seg(list(c(pt_div, pt_div), c(YL[1], YL[2]), c(ZL[1], ZL[1])), list(c(pt_div, pt_div), c(YL[2], YL[2]), c(ZL[1], ZL[2])), col = LINE_COL[["nr2e3_null"]], lwd = 0.9, lty = 3)
    for (k in seq_along(ORDER)) {
      ln <- ORDER[k]; e <- E[line == ln][order(pt_mid)]
      for (s in c(-1, 1)) plot3D::lines3D(x = gx, y = rep(k + s * HW, length(gx)), z = Zo[, k], col = LINE_COL[[ln]], lwd = 1.3, add = TRUE, plot = FALSE, colkey = FALSE)
      plot3D::segments3D(x0 = e$pt_mid, y0 = rep(k - HW, nrow(e)), z0 = e$lo, x1 = e$pt_mid, y1 = rep(k - HW, nrow(e)), z1 = e$hi, col = "#1F1F1F", lwd = 0.8, add = TRUE, plot = FALSE)
      plot3D::text3D(x = 1.04, y = k, z = Zo[nrow(Zo), k], labels = unname(LINE_LAB[ln]), col = LINE_COL[[ln]], cex = CX, adj = 0, add = TRUE, plot = FALSE, colkey = FALSE)
    }
    plot3D::text3D(x = XT, y = rep(YL[1] - 0.30, n6), z = rep(ZL[1], n6), labels = c("0", "0.2", "0.4", "0.6", "0.8", "1"), col = "#222222", cex = CX, add = TRUE, plot = FALSE, colkey = FALSE)
    plot3D::text3D(x = 0.50, y = YL[1] - 0.95, z = ZL[1], labels = "Rod-lineage pseudotime", col = "#111111", cex = 5.4 / 6, add = TRUE, plot = FALSE, colkey = FALSE)
    plot3D::text3D(x = rep(-0.05, n4), y = rep(YL[2], n4), z = ZT, labels = c("0", "0.2", "0.4", "0.6"), col = "#222222", cex = CX, adj = 1, add = TRUE, plot = FALSE, colkey = FALSE)
    plot3D::text3D(x = pt_div, y = YL[2], z = ZL[2] + 0.035, labels = sprintf("%.2f", pt_div), col = LINE_COL[["nr2e3_null"]], cex = CX, add = TRUE, plot = FALSE, colkey = FALSE)
    plot3D::plotdev()
    pmat <<- if (is.matrix(pm)) pm else plot3D::getplist()$mat
    dx <- function(v) grconvertX(v, "ndc", "user"); dy <- function(v) grconvertY(v, "ndc", "user")
    text(dx(0.035), dy(0.60), "Rod–Cone margin", srt = 90, cex = 5.4 / 6, col = "#111111")
    kx <- seq(0.05, 0.33, length.out = length(RAMP) + 1); rect(dx(kx[-length(kx)]), dy(0.105), dx(kx[-1]), dy(0.130), col = RAMP, border = RAMP, lwd = 0.5)
    rect(dx(0.05), dy(0.105), dx(0.33), dy(0.130), col = NA, border = AXC, lwd = 0.5)
    kt <- c(0, 0.2, 0.4, 0.6); kp <- 0.05 + 0.28 * (kt - ZL[1]) / diff(ZL)
    segments(dx(kp), dy(0.105), dx(kp), dy(0.093), col = AXC, lwd = 0.5); text(dx(kp), dy(0.072), c("0", "0.2", "0.4", "0.6"), cex = CX, col = "#222222")
    text(dx(0.05), dy(0.158), "Colour: Rod–Cone margin", adj = c(0, 0.5), cex = CX, col = "#111111")
    text(dx(0.05), dy(0.030), "Black bars: 95% CI (cell bootstrap)", adj = c(0, 0.5), cex = CX, col = "#555555")
  }
  gx_dens <- seq(0, 1, length.out = 200)
  dens <- rbindlist(lapply(LINES, function(ln) { v <- rl[author_line == ln]$pt; bw <- 0.06 * stats::sd(v); data.table(line = ln, x = gx_dens, k = vapply(gx_dens, function(z) mean(stats::dnorm((z - v) / bw)) / bw, 0)) }))
  wt(dens[, .(line = LINE_LAB[line], pseudotime = round(x, 5), density = signif(k, 6))], "Fig8f_density_along_pseudotime.tsv")
  wt(E[, .(line = LINE_LAB[line], bin, pseudotime_mid = pt_mid, cells = n, mean, ci_low = lo, ci_high = hi)], "Fig8f_ribbon_bins.tsv")
  md <- function(ln) E[line == ln & bin == first_div]$mean
  PROV$f <- prov("panel f")
  save_r_panel(draw_f, "Fig8f", W, H, OUT, pointsize = 6, legend_boxes_mm = list(), provenance = PROV$f)
  stopifnot(is.matrix(pmat), all(dim(pmat) == c(4, 4)))
  tmpj <- file.path(SRC, ".Fig8f_projection.json.tmp"); jsonlite::write_json(list(function_ = "plot3D::ribbon3D + plotdev", phi = PHI, theta = THETA, xlim = c(0, 1), ylim = YL, zlim = ZL, half_width = HW, pmat = pmat),
                                                                          tmpj, auto_unbox = TRUE, digits = NA, pretty = TRUE); stopifnot(file.rename(tmpj, file.path(SRC, "Fig8f_projection.json")))
  LOG$f <- list(first_divergent_bin = first_div, pseudotime_at_divergence = pt_div, ribbon_range = c(x0, x1), zlim = ZL)
})

lg <- file.path(SRC, sprintf("Fig8_log_%s.json", paste(only, collapse = ""))); dir.create(SRC, showWarnings = FALSE, recursive = TRUE); tmp <- paste0(lg, ".tmp", Sys.getpid())
jsonlite::write_json(LOG, tmp, auto_unbox = TRUE, pretty = TRUE, digits = NA, null = "null"); stopifnot(file.rename(tmp, lg))
cat("FIG8 a-f DONE:", paste(names(PROV), collapse = " "), "\n")
if (any(grepl("^failed_", names(LOG)))) { cat("FAILED PANELS:", paste(sub("^failed_", "", grep("^failed_", names(LOG), value = TRUE)), collapse = " "), "\n"); quit(status = 1) }
