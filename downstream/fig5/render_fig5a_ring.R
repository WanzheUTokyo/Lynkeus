#!/usr/bin/env Rscript
# Figure 5, panel a: age enrichment scores of 12 Gene Ontology pathways in 18 major classes as a ring, with the numbers of genes rising and
# falling with age as outer bars.

HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(HERE, "..", "common", "lynkeus_common.R"))
suppressPackageStartupMessages({ library(circlize); library(ComplexHeatmap) })
C7 <- rel_path("analyses/ageing"); DIN <- rel_path("analyses/figure_inputs/Figure5/data")
NAME <- "Fig5a"; SZ <- panel_size(NAME); W <- SZ[["W"]]; H <- SZ[["H"]]
SCRIPT <- "fig5/render_fig5a_ring.R"
LEAD <- "#8C8C8C"; FS <- 5.2; KEY_DARK <- "#5A6470"
txt_w_mm <- function(s, pt, italic = FALSE, bold = FALSE) systemfonts::string_width(s, family = "Arial", italic = italic, weight = if (bold) "bold" else "normal", size = pt, res = 72) / 72 * 25.4

COL19 <- eye_set("broad19"); LAB19 <- eye_labels("broad19"); NSG <- eye_col("direction", "ns")
cov <- fread(file.path(C7, "c7_class_coverage.tsv"))
stopifnot(nrow(cov) == 19, sum(cov$status == "COMPUTED") == 18, all(cov$majorclass %in% names(COL19)))
CLS_POST <- intersect(names(COL19), cov[status == "COMPUTED" & segment == "posterior"]$majorclass)
CLS_ANT <- intersect(names(COL19), cov[status == "COMPUTED" & segment == "anterior"]$majorclass)
CLS18 <- c(CLS_POST, CLS_ANT)
stopifnot(length(CLS_POST) == 9, length(CLS_ANT) == 9, identical(cov[status != "COMPUTED"]$majorclass, "RPE"))
A <- cov[status == "COMPUTED"][match(CLS18, majorclass)]
stopifnot(nrow(A) == 18, all(A$n_age_up_q05 + A$n_age_down_q05 == A$n_age_genes_q05), all(A$n_genes_tested == 7088),
          A[majorclass == "RGC"]$n_age_genes_q05 == 648, A[majorclass == "RGC"]$n_age_up_q05 == 274, A[majorclass == "RGC"]$n_age_down_q05 == 374,
          A[which.max(n_age_genes_q05)]$majorclass == "RGC")
UPN <- setNames(A$n_age_up_q05, A$majorclass); DNN <- setNames(A$n_age_down_q05, A$majorclass); DON <- setNames(A$n_donors, A$majorclass)
S <- fread(file.path(DIN, "5b_circos_cells.tsv"))
sel <- fread(file.path(C7, "c7_5a_selected_pathways.tsv"))[order(order)]
stopifnot(nrow(S) == 216, setequal(S$majorclass, CLS18), setequal(S$pathway, sel$pathway), nrow(sel) == 12)
PWY <- sel$pathway; NP <- length(PWY); TERM <- sel$term
NESM <- matrix(NA_real_, 18, NP, dimnames = list(CLS18, PWY)); DOT <- matrix("none", 18, NP, dimnames = list(CLS18, PWY))
for (i in seq_len(nrow(S))) { NESM[S$majorclass[i], S$pathway[i]] <- S$NES[i]; DOT[S$majorclass[i], S$pathway[i]] <- S$dot[i] }
stopifnot(!anyNA(NESM), all(DOT %in% c("none", "filled", "open")))
stopifnot(DOT["RGC", "GO:0006119"] == "open", DOT["RGC", "GO:0002181"] == "filled")
LIM <- 3
col_nes <- circlize::colorRamp2(seq(-LIM, LIM, length.out = 5), eye_ramp("ramp_diverging"))
segf <- factor(ifelse(CLS18 %in% CLS_POST, "Retina", "Anterior segment"), levels = c("Retina", "Anterior segment"))
id_mat <- matrix(seq_along(CLS18), ncol = 1, dimnames = list(unname(LAB19[CLS18]), "id"))
col_id <- circlize::colorRamp2(seq_along(CLS18), unname(COL19[CLS18]))
cnt <- S[, .(up = sum(q_family < .05 & NES > 0), dn = sum(q_family < .05 & NES < 0), rob = sum(robust)), by = pathway][match(PWY, pathway)]
CLAB <- unname(LAB19[CLS18])
TERM_FULL <- paste0(toupper(substr(TERM, 1, 1)), substring(TERM, 2))              # GO BP names, first letter capitalised
ss <- function(v) sqrt(abs(v))

# ---------------------------------------------------------------- geometry (mm): tracks from the outside inwards
BAR_MM <- 4.6; SEG_MM <- 2.3; DON_MM <- 2.3; ID_MM <- 1.15; TH_MM <- 1.55; HOLE_MM <- 4.8; TM <- 0.003
GAP_NUM <- 1.0; GAP_NAME <- 1.8
PAD <- 0.8; HH <- 0.95
R <- (BAR_MM + SEG_MM + DON_MM + ID_MM + NP * TH_MM + HOLE_MM) / (1 - (NP + 4) * 2 * TM)     # top of the bar track = unit circle of circlize
BAR_H <- BAR_MM / R; SEG_H <- SEG_MM / R; DON_H <- DON_MM / R; ID_H <- ID_MM / R; TH <- TH_MM / R
YBAR <- ss(max(UPN, DNN)); MMY <- YBAR / BAR_MM                             # the tallest bar fills the track; y units per mm
TIP <- pmax(ss(UPN), ss(DNN))                                              # the taller of the two bars of a class (y units)
NUM_LEN <- setNames(pmax(txt_w_mm(as.character(UPN), 5), txt_w_mm(as.character(DNN), 5)), names(UPN))
NAME_R0 <- R - BAR_MM + TIP / MMY + GAP_NUM + NUM_LEN + GAP_NAME           # where the class name starts, mm from the centre
START <- 0; GAPS <- c(4, 90)
ANG <- local({ n <- as.integer(table(segf)); per <- (360 - sum(GAPS)) / sum(n)      # polar degrees of the class-name anchors; sectors run clockwise
               c(START - (seq_len(n[1]) - 0.5) * per, START - n[1] * per - GAPS[1] - (seq_len(n[2]) - 0.5) * per) })
EXT <- local({ a <- ANG * pi / 180; r1 <- NAME_R0 + txt_w_mm(CLAB, FS); dx <- HH * abs(sin(a)); dy <- HH * abs(cos(a))      # mm extents of the 18 radial class names, y up
               list(x0 = pmin(NAME_R0 * cos(a), r1 * cos(a)) - dx, x1 = pmax(NAME_R0 * cos(a), r1 * cos(a)) + dx,
                    y0 = pmin(NAME_R0 * sin(a), r1 * sin(a)) - dy, y1 = pmax(NAME_R0 * sin(a), r1 * sin(a)) + dy) })
TOP <- max(R, EXT$y1); BOT <- max(R, -EXT$y0); LEFT <- max(R, -EXT$x0)
if (TOP + BOT + 2 * PAD > H) stop(sprintf("the ring needs %.1f mm of height, the panel has %.1f", TOP + BOT + 2 * PAD, H))
CX <- PAD + LEFT; CY <- PAD + TOP + (H - 2 * PAD - TOP - BOT) / 2           # centre: mm from the left, mm from the top
span_y <- H / (1.08 * R); span_x <- W / (1.08 * R)                          # circlize opens the plot with xaxs = "r" (4 % added on each side)
YT <- CY / R - 0.04 * span_y; YB <- YT - span_y; XL0 <- -CX / R + 0.04 * span_x
gy <- function(mm) unit(H - mm, "mm"); gx <- function(mm) unit(mm, "mm")
GEO <- list()

ring <- function() {
  par(omi = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), family = "Arial", lwd = 0.7, xpd = NA)
  circos.clear()
  circos.par(start.degree = START, gap.degree = GAPS, track.margin = c(TM, TM), cell.padding = c(0, 0, 0, 0),
             points.overflow.warning = FALSE, canvas.xlim = c(XL0, XL0 + span_x), canvas.ylim = c(YB, YT))
  circos.heatmap.initialize(id_mat, split = segf, cluster = FALSE)
  mid <- function() { i <- get.current.track.index(); (get.cell.meta.data("cell.bottom.radius", sector.index = "Retina", track.index = i) +
                                                       get.cell.meta.data("cell.top.radius", sector.index = "Retina", track.index = i)) / 2 }
  # 1 genes rising / falling with age: two bars per class, square-root height; both counts start beyond the taller bar, the class name follows them
  circos.track(ylim = c(0, YBAR), track.height = BAR_H, bg.border = NA, panel.fun = function(x, y) {
    k <- CLS18[segf == CELL_META$sector.index]; nm <- unname(LAB19[k]); y0 <- TIP[k] + GAP_NUM * MMY
    for (i in seq_along(k)) {
      circos.rect(i - 0.90, 0, i - 0.52, ss(UPN[[k[i]]]), col = unname(COL19[k[i]]), border = NA)
      circos.rect(i - 0.48, 0, i - 0.10, ss(DNN[[k[i]]]), col = blend_hex(unname(COL19[k[i]]), 0.44), border = NA)
    }
    circos.text(seq_along(k) - 0.71, y0, labels = as.character(UPN[k]), facing = "clockwise", niceFacing = TRUE, adj = c(0, 0.5), cex = 5.0 / 6, col = INK)
    circos.text(seq_along(k) - 0.29, y0, labels = as.character(DNN[k]), facing = "clockwise", niceFacing = TRUE, adj = c(0, 0.5), cex = 5.0 / 6, col = INK)
    circos.text(seq_along(k) - 0.5, y0 + (NUM_LEN[k] + GAP_NAME) * MMY, labels = nm, facing = "clockwise", niceFacing = TRUE, adj = c(0, 0.5), cex = FS / 6, col = INK)
  })
  usr <- par("usr")
  GEO$usr_err <<- max(abs(usr - c(-CX / R, (W - CX) / R, -(H - CY) / R, CY / R)))
  if (GEO$usr_err >= 2e-3) stop(sprintf("canvas mismatch: par('usr') = %s", paste(signif(usr, 6), collapse = " ")))
  GEO$r_bar <<- mid()
  circos.track(ylim = c(0, 1), track.height = SEG_H, bg.border = NA, bg.col = blend_hex(NSG, 0.45), panel.fun = function(x, y) {
    w <- strsplit(CELL_META$sector.index, " ")[[1]]; wd <- txt_w_mm(w, FS); gap <- 2.0
    at <- cumsum(c(0, head(wd + gap, -1))) + wd / 2 - (sum(wd) + gap * (length(w) - 1)) / 2           # word centres, mm along the band from the middle of the sector
    upper <- sin((CELL_META$cell.start.degree + CELL_META$cell.end.degree) / 2 * pi / 180) >= 0       # upper half: read clockwise; lower half: read anticlockwise
    circos.text(CELL_META$xcenter + (if (upper) 1 else -1) * convert_x(at, "mm"), rep(0.5, length(w)), labels = w, facing = "inside", niceFacing = TRUE, cex = FS / 6, col = INK)
  })
  circos.track(ylim = c(0, 1), track.height = DON_H, bg.border = NA, bg.col = eye_ramp("ramp_expression")[2], panel.fun = function(x, y) {
    k <- CLS18[segf == CELL_META$sector.index]
    circos.text(seq_along(k) - 0.5, rep(0.5, length(k)), labels = as.character(DON[k]), facing = "inside", niceFacing = TRUE, cex = 5.0 / 6, col = INK)
  })
  GEO$r_don <<- mid()
  circos.heatmap(id_mat, col = col_id, track.height = ID_H, cell.border = "#FFFFFF", cell.lwd = 0.5, bg.border = NA)
  rmid <- numeric(NP)
  for (j in seq_len(NP)) {
    circos.heatmap(matrix(pmin(pmax(NESM[, j], -LIM), LIM), ncol = 1), col = col_nes, track.height = TH, cell.border = "#FFFFFF", cell.lwd = 0.4, bg.border = NA)
    idx <- get.current.track.index()
    for (k in which(DOT[, j] != "none")) {
      sec <- as.character(segf[k]); lx <- sum(segf[1:k] == sec) - 0.5
      if (DOT[k, j] == "filled") circos.points(lx, 0.5, sector.index = sec, track.index = idx, pch = 16, cex = 0.44, col = "#111111")
      else circos.points(lx, 0.5, sector.index = sec, track.index = idx, pch = 21, cex = 0.44, col = "#111111", bg = "#FFFFFF")
    }
    rmid[j] <- mid()
  }
  circos.clear()
  GEO$rmid <<- rmid
  invisible(rmid)
}
legends <- function() {
  gt <- gpar(fontsize = FS, fontfamily = "Arial", fontface = "bold", col = INK); gl <- gpar(fontsize = FS, fontfamily = "Arial", col = INK)
  l1 <- Legend(col_fun = col_nes, at = c(-3, 0, 3), labels = c("≤−3", "0", "≥3"), title = "Age NES", direction = "horizontal",
               legend_width = unit(18, "mm"), grid_height = unit(2.0, "mm"), title_position = "topleft", title_gp = gt, labels_gp = gl, title_gap = unit(1.0, "mm"))
  l2 <- Legend(labels = c("also with covariates", "main model only"), title = "q < 0.05", type = "points", pch = c(16, 21),
               legend_gp = gpar(col = "#111111", fill = "#FFFFFF", lwd = 0.7), size = unit(1.25, "mm"), background = "#FFFFFF",
               grid_height = unit(2.5, "mm"), grid_width = unit(2.2, "mm"), title_gp = gt, labels_gp = gl, title_gap = unit(0.8, "mm"))
  packLegend(l1, l2, direction = "vertical", row_gap = unit(2.2, "mm"))
}
lg_size <- function(pk) c(w = convertWidth(grobWidth(pk@grob), "mm", valueOnly = TRUE), h = convertHeight(grobHeight(pk@grob), "mm", valueOnly = TRUE))   # needs an open device

PITCH <- 2.3; STUB <- 0.8; RUN <- 4.0; SQ <- 2.0
ROWS <- c("Genes", "Donors", TERM_FULL)                                     # one row per track that has a name, outer track on top
draw_a <- function() {
  rmid <- ring()
  r_mm <- c(GEO$r_bar, GEO$r_don, rmid) * R                             # track centres, mm above the ring centre along the lip at 12 o'clock
  n <- length(r_mm)
  yc <- min(CY - mean(r_mm), CY - 2.2 - (n - 1) / 2 * PITCH)            # list centre (mm from the top): the last row clears the lip at 3 o'clock
  yl <- yc + (seq_len(n) - (n + 1) / 2) * PITCH
  x0 <- CX + 0.6; x1 <- x0 + STUB; x2 <- x1 + RUN; x3 <- x2 + STUB; xt <- x3 + 0.6
  for (j in seq_len(n)) grid.lines(x = gx(c(x0, x1, x2, x3)), y = gy(c(CY - r_mm[j], CY - r_mm[j], yl[j], yl[j])), gp = gpar(col = LEAD, lwd = 0.45, lineend = "butt", linejoin = "round"))
  grid.text(ROWS, x = gx(xt), y = gy(yl), just = c("left", "centre"), gp = gpar(fontsize = FS, fontfamily = "Arial", col = INK, fontface = c("bold", "bold", rep("plain", NP))))
  # the first row is also the key of the bars: dark square = rising with age, light square = falling with age
  xa <- xt + txt_w_mm("Genes", FS, bold = TRUE) + 1.4; ta <- "rising"; tb <- "falling with age"
  xb <- xa + SQ + 0.7 + txt_w_mm(ta, FS) + 1.6
  grid.rect(x = gx(c(xa, xb)), y = gy(yl[1]), width = unit(SQ, "mm"), height = unit(SQ, "mm"), just = c("left", "centre"), gp = gpar(fill = c(KEY_DARK, blend_hex(KEY_DARK, 0.44)), col = NA))
  grid.text(c(ta, tb), x = gx(c(xa, xb) + SQ + 0.7), y = gy(yl[1]), just = c("left", "centre"), gp = gpar(fontsize = FS, fontfamily = "Arial", col = INK))
  row1_end <- xb + SQ + 0.7 + txt_w_mm(tb, FS)
  pk <- legends(); sz <- lg_size(pk)
  nb <- cbind(CX + EXT$x0, CY - EXT$y1, CX + EXT$x1, CY - EXT$y0)        # name boxes, mm from the top left
  # lower right of the ring, as far inside the panel as the class names allow: the key should sit nearer to its own ring than to the next panel
  g <- CJ(kx = seq(W - 0.8 - sz[["w"]], CX, by = -0.2), ky = seq(H - 0.8 - sz[["h"]], CY, by = -0.2))
  g[, ok := sqrt((kx - CX)^2 + (ky - CY)^2) > R + 1.5]
  for (i in seq_len(nrow(nb))) g[, ok := ok & !(nb[i, 1] < kx + sz[["w"]] + 0.8 & nb[i, 3] > kx - 0.8 & nb[i, 2] < ky + sz[["h"]] + 0.8 & nb[i, 4] > ky - 0.8)]
  if (!any(g$ok)) stop("no place for the key in the lower right corner")
  g <- g[ok == TRUE][, m := pmin(W - kx - sz[["w"]], H - ky - sz[["h"]])][order(-m, -kx)][1]
  kx <- g$kx; ky <- g$ky
  draw(pk, x = gx(kx), y = gy(ky), just = c("left", "top"))
  GEO$key <<- c(kx, ky, kx + sz[["w"]], ky + sz[["h"]]); GEO$key2 <<- c(xa, yl[1] - 1.1, row1_end, yl[1] + 1.1)
  GEO$list <<- c(xt, min(yl) - 1.1, max(row1_end, xt + max(txt_w_mm(ROWS, FS))), max(yl) + 1.1)
  if (GEO$list[3] > W - 0.6) stop(sprintf("the list needs %.1f mm of width, the panel has %.1f", GEO$list[3] + 0.6, W))
  stopifnot(GEO$list[4] < CY - 0.6)
  invisible(NULL)
}

if (want("a")) {
  tf <- tempfile(fileext = ".svg")
  svglite::svglite(tf, width = W / 25.4, height = H / 25.4, pointsize = 6, system_fonts = list(sans = "Arial", serif = "Arial", mono = "Arial"))
  draw_a(); invisible(dev.off()); unlink(tf)
  numbers <- c(sprintf("%s: %d rising, %d falling with age (%d of 7,088 tested), %d donors", A$majorclass, A$n_age_up_q05, A$n_age_down_q05, A$n_age_genes_q05, A$n_donors),
               sprintf("track %d %s (%s): q < 0.05 up in %d, down in %d of 18 classes; %d of these also with technical covariates", seq_len(NP), TERM, PWY, cnt$up, cnt$dn, cnt$rob),
               sprintf("dots: %d filled, %d open, %d cells without dot", sum(DOT == "filled"), sum(DOT == "open"), sum(DOT == "none")),
               sprintf("ring radius %.2f mm, pathway track %.2f mm, tallest bar %.1f mm, open centre %.1f mm, centre at %.1f / %.1f mm", R, TH_MM, BAR_MM, HOLE_MM, CX, CY))
  PROV <- list(script = SCRIPT, panel = "panel a")
  save_panel(draw_a, NAME, W, H, legends = list(round(GEO$key, 2), round(GEO$key2, 2)), provenance = PROV)
  d <- src_path("Fig5"); dir.create(d, showWarnings = FALSE, recursive = TRUE)
  fwrite(A[, .(majorclass, segment, genes_rising_with_age = n_age_up_q05, genes_falling_with_age = n_age_down_q05, donors = n_donors)], file.path(d, ".Fig5a_bars.tsv.tmp"), sep = "\t")
  stopifnot(file.rename(file.path(d, ".Fig5a_bars.tsv.tmp"), file.path(d, "Fig5a_bars.tsv")))
  fwrite(S, file.path(d, ".Fig5a_ring_cells.tsv.tmp"), sep = "\t"); stopifnot(file.rename(file.path(d, ".Fig5a_ring_cells.tsv.tmp"), file.path(d, "Fig5a_ring_cells.tsv")))
  cat(sprintf("FIG5A DONE  R %.2f mm  centre %.1f / %.1f  needs %.1f x %.1f mm  key %s\n", R, CX, CY, max(GEO$list[3] + 0.6, CX + max(R, EXT$x1) + PAD), TOP + BOT + 2 * PAD, paste(round(GEO$key, 1), collapse = " ")))
}
