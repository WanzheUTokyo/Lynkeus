#!/usr/bin/env Rscript
# Figure 4, panels a, b, d and e.
#   a  the 18 published fine types of the anterior segment on their UMAP
#   b  the three state readouts (glucocorticoid response, contractile tone, matrix remodelling) in nine fine types
#   d  partial correlations among the three readouts within donors, one triangle per fine type
#   e  contractile tone and matrix remodelling across the deciles of the glucocorticoid response
options(warn = 1)                              # warnings are printed where they arise
HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(HERE, "..", "common", "lynkeus_common.R"))
suppressPackageStartupMessages({ library(gtable); library(ggh4x) })
DAT <- rel_path("analyses/figure_inputs/Figure4/data"); OLD <- rel_path("analyses/figure_inputs/Figure4/base/data")
SRC <- src_path("Fig4"); OUT <- NULL
LET <- c("a", "b", "d", "e"); only <- LET[vapply(LET, want, TRUE)]
SCRIPT <- "fig4/render_fig4_abde.R"
PW <- list(); PH <- list()
for (k in LET) { s <- panel_size(paste0("Fig4", k)); PW[[k]] <- s[["W"]]; PH[[k]] <- s[["H"]] }
OUTFLOW <- c("Fibroblast::JCT", "Fibroblast::BeamA", "Fibroblast::BeamB", "Fibroblast::CB_Fibro", "Pericyte::Pericyte1")   # palette order
ACOL <- eye_set("anterior_subtype"); ALAB <- eye_labels("anterior_subtype")
TCOL <- ACOL[OUTFLOW]; TLAB <- ALAB[OUTFLOW]
stopifnot(length(ACOL) == 18, identical(unname(TLAB), c("JCT", "Beam A", "Beam B", "CB fibroblast", "Pericyte")))
MID <- "#9A9A9A"; NSG <- unname(eye_col("direction", "ns"))
STATE_COL <- c(DEX = "#CC156D", CONTRACTILE = "#FF8A1F", ECM = "#2F7DE1")
PROV <- list(); LOG <- list()
panel <- function(id, expr) tryCatch(expr, error = function(e) { cat(sprintf("PANEL %s FAILED: %s\n", id, conditionMessage(e))); LOG[[paste0("failed_", id)]] <<- conditionMessage(e) })
prov <- function(fn) list(script = SCRIPT, panel = fn)
wt <- function(d, n) { tmp <- file.path(SRC, paste0(".", n, ".tmp")); fwrite(d, tmp, sep = "\t", na = "NA"); stopifnot(file.rename(tmp, file.path(SRC, n))) }
mns <- function(s) gsub("-", "−", s, fixed = TRUE)
lwp <- function(pt) pt / (0.75 * .pt)                                       # ggplot linewidth of a line that is pt points wide
legend_boxes <- function(p, W, H) { grDevices::pdf(NULL, width = W / 25.4, height = H / 25.4); on.exit(grDevices::dev.off()); lapply(.eye_ggplot_legend_boxes(p, W, H), `[[`, "box") }

# ======================================================================================================================= a
if ("a" %in% only) panel("a", {
  suppressPackageStartupMessages(library(mascarade))
  W <- PW[["a"]]; H <- PH[["a"]]
  d <- fread(file.path(SRC, "Fig4a_anterior_umap_all_cells.tsv.gz"))
  KEYS <- names(ACOL); FOCUS <- KEYS[1:9]                                    # the nine fine types of panel b (palette order)
  stopifnot(nrow(d) == 250017, setequal(unique(d$fine_type), KEYS),
            identical(FOCUS, c(OUTFLOW, "Ciliary_Muscle::Ciliary_Muscle", "CB_NPCE::CB_NPCE_1", "CB_NPCE::CB_NPCE_2", "CB_PCE::CB_PCE")))
  NAME <- ALAB[KEYS]; NAME[["Schwann Cell::Schwann-my"]] <- "Schwann-my"; NAME[["Schwann Cell::Schwann-nmy"]] <- "Schwann-nmy"
  FILL <- stats::setNames(ifelse(KEYS %in% FOCUS, ACOL[KEYS], blend_hex(NSG, 0.70)), KEYS)                                             # context fine types: the reference grey of Figs 1f and 8a
  DARK <- stats::setNames(ifelse(KEYS %in% FOCUS, blend_hex(ACOL[KEYS], 0.72, bg = "#111111"), "#8C8C8C"), KEYS)
  m <- fit_map(d$x, d$y, c(2.2, 2.2, W - 2.2, H - 3.6)); d[, `:=`(ux = x, uy = y)]; d[, `:=`(x = m$fx(ux), y = m$fy(uy))]
  g <- print_grid(d, 0.145); g[, col := FILL[fine_type]]
  cat("cells", nrow(d), "dots drawn", nrow(g), "map box (mm)", round(m$box, 1), "\n")
  msk <- as.data.table(mascarade::generateMask(dims = cbind(x = d$x, y = d$y), clusters = d$fine_type, minSize = 50)); setnames(msk, 1:2, c("x", "y")); msk[, cl := as.character(cluster)]
  stopifnot(setequal(unique(msk$cl), KEYS))
  dense <- function(mk, step = 0.12) mk[, { i <- seq_len(.N); j <- c(i[-1], 1L); rbindlist(lapply(i, function(k) { n <- max(2, ceiling(sqrt((x[j[k]] - x[k])^2 + (y[j[k]] - y[k])^2) / step)); t <- seq(0, 1, length.out = n); data.table(x = x[k] + t * (x[j[k]] - x[k]), y = y[k] + t * (y[j[k]] - y[k])) })) }, by = group][, .(x, y)]
  KT <- c("Fine type (18)", "In colour: fine types analysed in b–i"); KW <- 7.2 + max(text_w(KT, 5)) + 0.6; KH <- 6.4
  cnt <- function(x0, y0) g[x > x0 & x < x0 + KW & y > y0 & y < y0 + KH, .N]
  cand <- data.table(x0 = W - KW - 0.6, y0 = c(H - KH - 0.6, 0.6)); cand[, n := mapply(cnt, x0, y0)]; kc <- cand[which.min(n)]
  stopifnot(kc$n == 0)
  LEG <- data.table(x0 = c(0, 0, kc$x0), y0 = c(H - 4, 0, kc$y0), x1 = c(4, 13.5, kc$x0 + KW), y1 = c(H, 10, kc$y0 + KH))               # panel letter, axis arrows, key
  lab <- place_labels(data.table(label = unname(NAME[KEYS]), island = KEYS), g[, .(x, y, island = fine_type)], W, H, boxes = LEG, dia = 0.17, pad = 0.9, keep_off = dense(msk), face = "bold", leader_from = 2.2, cross_ok = TRUE)   # JCT, Beam A and Beam B touch each other; pad 0.9: two names never stand closer than 1.8 mm
  lab[, col := DARK[island]]
  ky <- kc$y0 + KH - 1.7; kx <- kc$x0 + 0.3
  pa <- mm_canvas(W, H) + dots(g, g$col, 0.17) +
    geom_polygon(data = msk, aes(x, y, group = group), fill = NA, colour = DARK[msk$cl], linewidth = lwp(0.35), linetype = "42") +
    label_layers(lab, colour = lab$col, face = "bold", lead = "#8C8C8C") + umap_arrows(names = c("UMAP 1", "UMAP 2")) +
    annotate("segment", x = kx, xend = kx + 5.6, y = ky, yend = ky, colour = "#555555", linewidth = lwp(0.35), linetype = "42") +
    annotate("point", x = kx + c(1.0, 2.8, 4.6), y = ky - 3.0, colour = unname(ACOL[c("Fibroblast::JCT", "Fibroblast::BeamA", "Fibroblast::BeamB")]), size = pt_mm(1.2), stroke = 0, shape = 16) +
    annotate("text", x = kx + 6.8, y = c(ky, ky - 3.0), label = KT, hjust = 0, vjust = 0.5, family = "Arial", size = 5.0 / .pt, colour = "#222222")
  n_ft <- d[, .N, by = fine_type][match(KEYS, fine_type)]
  wt(data.table(fine_type = KEYS, name = unname(NAME[KEYS]), cells = n_ft$N, in_colour = KEYS %in% FOCUS, label_x_mm = round(lab$x[match(KEYS, lab$island)], 2), label_y_mm = round(lab$y[match(KEYS, lab$island)], 2)), "Fig4a_fine_types.tsv")
  PROV$a <- prov("panel a")
  save_r_panel(pa, "Fig4a", W, H, OUT, legend_boxes_mm = list(legend_box(kc$x0, kc$y0, kc$x0 + KW, kc$y0 + KH, H)), provenance = PROV$a)
  LOG$a <- list(cells = nrow(d), dots = nrow(g), key_corner = as.list(kc))
})

# ======================================================================================================================= b
if ("b" %in% only) panel("b", {
  suppressPackageStartupMessages(library(circlize))
  W <- PW[["b"]]; H <- PH[["b"]]
  summ <- fread(file.path(SRC, "Fig4b_ridge_summary.tsv"))
  ST <- c(DEX = "Glucocorticoid", CONTRACTILE = "Contractile", ECM = "Matrix")
  STC <- STATE_COL
  ROWS <- names(ACOL)[names(ACOL) %in% summ$subtype]
  stopifnot(setequal(summ$state, names(ST)), length(ROWS) == 9, nrow(summ) == 19, sum(summ[, .(n = n_cells[1]), by = subtype]$n) == 683443, !anyNA(summ$median),
            all(summ$q25 <= summ$median & summ$median <= summ$q75), !anyDuplicated(summ[, .(subtype, state)]))
  YL <- c(-0.50, 0.65); GRIDY <- c(-0.25, 0.25, 0.50); SLOT <- c(DEX = 1, CONTRACTILE = 2, ECM = 3); CX <- 5 / 6
  stopifnot(min(summ$q25) > YL[1], max(summ$q75) < YL[2])
  FCT <- factor(ROWS, levels = ROWS); CAN <- 1.16; PALE <- stats::setNames(blend_hex(unname(STC), 0.34), names(STC))
  draw_b <- function() {
    par(mar = c(0, 0, 0, 0), family = "Arial", ps = 6, xpd = NA)
    circos.clear()
    circos.par(start.degree = 90 - 9, clock.wise = TRUE, gap.after = c(rep(4, length(ROWS) - 1), 18), track.margin = c(0.004, 0.004), cell.padding = c(0, 0, 0, 0),
               canvas.xlim = c(-CAN, CAN), canvas.ylim = c(-CAN, CAN), points.overflow.warning = FALSE)         # the wide gap at the top carries the value axis
    circos.initialize(factors = FCT, xlim = c(0, 3))
    circos.track(factors = FCT, ylim = c(0, 1), track.height = 0.035, bg.col = unname(ACOL[ROWS]), bg.border = NA, panel.fun = function(x, y) {
      circos.text(CELL_META$xcenter, 1 + convert_y(1.0, "mm"), unname(ALAB[CELL_META$sector.index]), facing = "inside", niceFacing = TRUE, cex = 5.2 / 6, adj = c(0.5, 0), col = INK)   # whole words, one text each
    })
    circos.track(factors = FCT, ylim = YL, track.height = 0.52, bg.col = blend_hex(unname(ACOL[ROWS]), 0.13), bg.border = NA, panel.fun = function(x, y) {
      d <- summ[subtype == CELL_META$sector.index]
      for (g in GRIDY) circos.lines(c(0, 3), c(g, g), col = "#FFFFFF", lwd = 0.7)
      for (i in seq_len(nrow(d))) { k <- SLOT[[d$state[i]]]; circos.rect(k - 0.86, d$q25[i], k - 0.14, d$q75[i], col = PALE[[d$state[i]]], border = NA) }       # quartiles of the cells
      circos.lines(c(0, 3), c(0, 0), col = "#374151", lwd = 0.7)
      for (i in seq_len(nrow(d))) { k <- SLOT[[d$state[i]]]; circos.rect(k - 0.86, 0, k - 0.14, d$median[i], col = STC[[d$state[i]]], border = INK, lwd = 0.5) }   # median, from zero
    })
    circos.yaxis(side = "left", at = c(-0.5, 0, 0.5), labels = c("−0.5", "0", "0.5"), sector.index = ROWS[1], track.index = 2, labels.cex = CX, lwd = 0.6, col = "#4B5563", labels.col = "#222222")
    circos.clear()
    # key in the middle of the ring (canvas units)
    text(0, 0.34, "Sentence readout", cex = CX, col = "#111111"); text(0, 0.26, "(High − Low)", cex = CX, col = "#111111")
    ky <- c(0.15, 0.06, -0.03)
    rect(-0.25, ky - 0.033, -0.18, ky + 0.033, col = unname(STC), border = INK, lwd = 0.5)
    text(-0.14, ky, unname(ST), adj = c(0, 0.5), cex = CX, col = "#222222")
    text(0, -0.14, "bar: median of the cells", cex = CX, col = "#555555"); text(0, -0.22, "pale box: quartiles", cex = CX, col = "#555555"); text(0, -0.30, "no bar: not licensed", cex = CX, col = "#555555")
  }
  nl <- summ[, .N, by = subtype][match(ROWS, subtype)]
  wt(summ[order(match(subtype, ROWS), SLOT[state]), .(fine_type = unname(ALAB[subtype]), subtype, readout = unname(ST[state]), state, cells = n_cells, donors = n_donors, median, q25, q75)], "Fig4b_sector_bars.tsv")
  PROV$b <- prov("panel b")
  save_r_panel(draw_b, "Fig4b", W, H, OUT, pointsize = 6, legend_boxes_mm = list(), provenance = PROV$b)
  LOG$b <- list(sectors = unname(ALAB[ROWS]), bars = nrow(summ), bars_per_sector = as.list(stats::setNames(nl$N, unname(ALAB[ROWS]))), value_axis = YL)
})

iha_text_col <- function(hex) { v <- grDevices::col2rgb(hex); lum <- 0.299 * v[1, ] + 0.587 * v[2, ] + 0.114 * v[3, ]; ifelse(lum < 128, "#FFFFFF", "#111111") }   # IHA cell 0 is_dark_color
strip_label <- function(gr) {
  if (inherits(gr, "gtable")) { for (x in gr$grobs) { l <- strip_label(x); if (!is.null(l)) return(l) }; return(NULL) }
  if (inherits(gr, "titleGrob")) { for (x in gr$children) if (inherits(x, "text")) return(x$label); return(NULL) }
  if (inherits(gr, "gTree")) { for (x in gr$children) { l <- strip_label(x); if (!is.null(l)) return(l) } }
  NULL
}
strip_paint <- function(gr, fillc, txtc, hits = new.env()) {
  if (inherits(gr, "gtable")) { for (k in seq_along(gr$grobs)) gr$grobs[[k]] <- strip_paint(gr$grobs[[k]], fillc, txtc, hits); return(gr) }
  if (inherits(gr, "titleGrob")) { for (k in seq_along(gr$children)) if (inherits(gr$children[[k]], "text")) { gr$children[[k]]$gp$col <- txtc; hits$text <- TRUE }; return(gr) }
  if (inherits(gr, "rect")) { gr$gp$fill <- fillc; gr$gp$col <- NA; hits$rect <- TRUE; return(gr) }
  if (inherits(gr, "gTree")) { for (k in seq_along(gr$children)) gr$children[[k]] <- strip_paint(gr$children[[k]], fillc, txtc, hits); return(gr) }
  gr
}
e_parts <- function(W, H) {
  S <- fread(file.path(DAT, "4e_deciles_summary.tsv")); P <- fread(file.path(DAT, "4e_deciles_donor.tsv")); Fd <- fread(file.path(DAT, "4d_forest.tsv"))
  nd <- P[, .(n = uniqueN(donor)), by = subtype]; nd_d <- Fd[pair == "DEX_vs_ECM", .(subtype, n_donors)]
  chk <- merge(nd, nd_d, by = "subtype"); stopifnot(nrow(chk) == 5, all(chk$n == chk$n_donors), all(S$n_donors == chk$n[match(S$subtype, chk$subtype)]))
  stopifnot(all(P[, .N, by = .(subtype, donor)]$N == 10))
  SLAB <- setNames(unname(TLAB[nd$subtype]), nd$subtype)[OUTFLOW]
  SER <- c(contractile = "Contractile tone", matrix = "Matrix remodelling")
  SCOL <- c(contractile = STATE_COL[["CONTRACTILE"]], matrix = STATE_COL[["ECM"]])
  L <- melt(P, id.vars = c("subtype", "donor", "decile"), measure.vars = c("contractile", "matrix"), variable.name = "series", value.name = "value")
  L[, series := as.character(series)]; L[, xd := decile + ifelse(series == "contractile", -0.17, 0.17)]; L[, facet := factor(SLAB[subtype], levels = SLAB)]
  S[, facet := factor(SLAB[subtype], levels = SLAB)]; S[, ser := factor(SER[series], levels = SER)]
  PTC <- c(contractile = blend_hex(SCOL[["contractile"]], 0.42), matrix = blend_hex(SCOL[["matrix"]], 0.42))
  pe <- ggplot() +
    geom_hline(yintercept = 0, linetype = "22", colour = MID, linewidth = 0.25) +
    geom_point(data = L, aes(x = xd, y = value, shape = "One donor"), colour = unname(PTC[L$series]), size = 0.28, stroke = 0) +
    geom_ribbon(data = S, aes(x = decile, ymin = mean - se, ymax = mean + se, fill = ser), colour = NA) +
    geom_line(data = S, aes(x = decile, y = mean, colour = ser), linewidth = 0.5) +
    scale_colour_manual(values = setNames(unname(SCOL), SER), name = "Mean ± s.e.\nover donors") +
    scale_fill_manual(values = setNames(blend_hex(unname(SCOL), 0.30), SER), name = "Mean ± s.e.\nover donors") +
    scale_shape_manual(values = c("One donor" = 16), name = NULL) +
    guides(colour = guide_legend(order = 1), fill = guide_legend(order = 1), shape = guide_legend(order = 2, override.aes = list(colour = "#8C8C8C", size = 0.9))) +
    facet_wrap2(~ facet, nrow = 1, ncol = 5, axes = "all", scales = "free_y") +
    scale_x_continuous(breaks = c(1, 5, 10), expand = expansion(add = 0.45)) +
    scale_y_continuous(labels = function(v) mns(format(v, trim = TRUE))) +
    labs(x = "Decile of the glucocorticoid read-out (within donor)", y = "Read-out, depth-adjusted\nrank (percentile points;\n0 = donor mean)") +
    theme_eye() +
    theme(strip.background = element_rect(fill = "#FFFFFF", colour = NA, linewidth = 0), strip.text = element_text(size = 5.2, margin = margin(0.45, 0, 0.45, 0, "mm")),
          axis.text = element_text(size = 5.0), axis.title = element_text(size = 5.4, lineheight = 0.95), axis.title.y = element_text(margin = margin(r = 1.2, unit = "mm")), panel.spacing.x = unit(1.0, "mm"),
          legend.position = "right", legend.justification = c(0, 0.5),
          legend.title = element_text(size = 5.1, face = "plain", colour = "#111111"), legend.text = element_text(size = 5.1),
          legend.key.size = unit(2.4, "mm"), legend.spacing.y = unit(0.6, "mm"), legend.box.just = "left", legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1.2, "mm"),
          plot.margin = margin(3.0, 0.8, 0.6, 0.6, "mm"))
  lb <- legend_boxes(pe, W, H)
  g <- ggplot_gtable(ggplot_build(pe))
  strips <- which(grepl("strip-", g$layout$name)); done <- character(0)
  for (i in seq_along(strips)) {
    sg <- g$grobs[[strips[i]]]
    if (inherits(sg, "zeroGrob")) next
    lab <- strip_label(sg); if (is.null(lab)) next
    key <- names(SLAB)[match(lab, SLAB)]; if (is.na(key)) stop("strip label not in the facet table: ", lab)
    fillc <- blend_hex(TCOL[[key]], 0.8); hits <- new.env()
    sg <- strip_paint(sg, fillc, iha_text_col(fillc), hits)
    if (!isTRUE(hits$rect) || !isTRUE(hits$text)) stop("strip of ", lab, ": no rect or no title text found")
    g$grobs[[strips[i]]] <- sg; done <- c(done, lab)
  }
  stopifnot(setequal(done, SLAB))
  xs <- c(0, cumsum(.units_mm(g$widths, W, TRUE))); l <- g$layout[grepl("^panel", g$layout$name), ]; l <- l[order(l$l), ]
  stopifnot(nrow(l) == 5)
  gb <- g$layout[grepl("^guide-box-right", g$layout$name), ]
  list(g = g, lb = lb, SLAB = SLAB, done = done, facets = data.table(subtype = OUTFLOW, x0 = xs[l$l], x1 = xs[l$r + 1]), key_x0 = xs[gb$l[1]])
}
if ("e" %in% only) panel("e", {
  W <- PW[["e"]]; H <- PH[["e"]]
  E <- e_parts(W, H)
  SL <- fread(file.path(DAT, "4e_vs_d.tsv"))
  numbers <- sprintf("%s, %s: D1 %+.1f -> D10 %+.1f percentile points (slope %+.2f per decile; d rho %+.3f, q %.2g)", TLAB[SL$subtype], SL$series, SL$e_mean_D1, SL$e_mean_D10, SL$e_slope_per_decile_pp, SL$d_mean, SL$d_q)
  PROV$e <- prov("panel e")
  save_r_panel(E$g, "Fig4e", W, H, OUT, legend_boxes_mm = E$lb, provenance = PROV$e)
  LOG$e <- list(strips_coloured = E$done, facets_mm = E$facets)
})

if ("d" %in% only) panel("d", {
  suppressPackageStartupMessages({ library(igraph); library(ggraph) })
  W <- PW[["d"]]; H <- PH[["d"]]
  stopifnot(W == PW[["e"]])                                                    # d stands on e: same x and width on the page (page.json)
  Fd <- fread(file.path(DAT, "4d_forest.tsv")); FX <- e_parts(PW[["e"]], PH[["e"]])
  PAIRS <- c("DEX_vs_CONTRACTILE", "DEX_vs_ECM", "CONTRACTILE_vs_ECM")
  stopifnot(nrow(Fd) == 15, setequal(Fd$subtype, OUTFLOW), setequal(Fd$pair, PAIRS), all(is.finite(Fd$mean)), all(is.finite(Fd$q_BH15)))
  SIDE <- 12.0; HT <- SIDE * sqrt(3) / 2; YB <- 6.4                            # triangle side and height, y of its base (mm)
  fc <- FX$facets[, .(subtype, cx = (x0 + x1) / 2)]
  ND <- rbindlist(lapply(seq_len(nrow(fc)), function(k) data.table(name = paste(fc$subtype[k], c("G", "C", "M")), subtype = fc$subtype[k], let = c("G", "C", "M"),
                                                                   x = fc$cx[k] + c(-SIDE / 2, 0, SIDE / 2), y = YB + c(0, HT, 0))))
  ENDS <- list(DEX_vs_CONTRACTILE = c("G", "C"), DEX_vs_ECM = c("G", "M"), CONTRACTILE_vs_ECM = c("C", "M"))
  ED <- Fd[, .(subtype, pair, rho = mean, lo = ci_lo, hi = ci_hi, q = q_BH15, n = n_donors)]
  ED[, `:=`(from = paste(subtype, vapply(pair, function(p) ENDS[[p]][1], "")), to = paste(subtype, vapply(pair, function(p) ENDS[[p]][2], "")), sig = q < 0.05)]
  WMM <- function(r) 0.30 + 3.6 * pmax(r, 0)                                   # line width in mm: 0.30 at rho 0, 1.38 at rho 0.3
  ED[, `:=`(w = ifelse(sig, WMM(rho), 0.30) / 0.7528, col = ifelse(sig, unname(TCOL[subtype]), "#8C8C8C"), lty = ifelse(sig, "solid", "22"))]
  mid <- merge(merge(ED, ND[, .(from = name, x1 = x, y1 = y)], by = "from"), ND[, .(to = name, x2 = x, y2 = y)], by = "to")
  mid[, `:=`(mx = (x1 + x2) / 2, my = (y1 + y2) / 2, lab = mns(sprintf("%.2f", ifelse(abs(rho) < 0.005, 0, rho))))]
  mid[, `:=`(lx = mx + c(DEX_vs_CONTRACTILE = -1.7, DEX_vs_ECM = 0, CONTRACTILE_vs_ECM = 1.7)[pair], ly = my + c(DEX_vs_CONTRACTILE = 0.6, DEX_vs_ECM = -2.1, CONTRACTILE_vs_ECM = 0.6)[pair],
             hj = c(DEX_vs_CONTRACTILE = 1, DEX_vs_ECM = 0.5, CONTRACTILE_vs_ECM = 0)[pair])]
  gr <- igraph::graph_from_data_frame(ED[, .(from, to, w, col, lty)], directed = FALSE, vertices = ND[, .(name, let)])
  ND <- ND[match(igraph::V(gr)$name, name)]
  NM <- data.table(subtype = fc$subtype, x = fc$cx, y = YB + HT + 4.5, lab = sprintf("%s (%d)", unname(TLAB[fc$subtype]), Fd[pair == "DEX_vs_ECM"][match(fc$subtype, subtype)]$n_donors), col = blend_hex(unname(TCOL[fc$subtype]), 0.72, bg = "#111111"))
  KX <- FX$key_x0 + 3.2; stopifnot(KX + 16.5 <= W)                             # key column: above the key of e
  KR <- H - 4.2 - (0:6) * 2.5
  pd <- ggraph(gr, layout = "manual", x = ND$x, y = ND$y) +
    geom_edge_link(aes(edge_width = w, edge_colour = col, edge_linetype = lty), lineend = "round") +
    scale_edge_width_identity() + scale_edge_colour_identity() + scale_edge_linetype_identity() +
    geom_node_point(shape = 16, colour = "#555555", size = pt_mm(1.1), stroke = 0) +
    annotate("text", x = ND$x + c(G = -1.5, C = 0, M = 1.5)[ND$let], y = ND$y + c(G = 0, C = 1.8, M = 0)[ND$let], label = ND$let, hjust = c(G = 1, C = 0.5, M = 0)[ND$let], vjust = 0.5, family = "Arial", fontface = "bold", size = 5.0 / .pt, colour = "#111111") +      # the corner letters stand outside the triangle
    annotate("text", x = mid$lx, y = mid$ly, label = mid$lab, hjust = mid$hj, vjust = 0.5, family = "Arial", size = 5.0 / .pt, colour = ifelse(mid$sig, "#111111", "#7A7A7A")) +
    annotate("text", x = NM$x, y = NM$y, label = NM$lab, hjust = 0.5, vjust = 0.5, family = "Arial", fontface = "bold", size = 5.2 / .pt, colour = NM$col) +
    annotate("text", x = mean(range(fc$cx)), y = 1.7, label = "Within-donor partial ρ of two read-outs (depth-adjusted)", hjust = 0.5, vjust = 0.5, family = "Arial", size = 5.4 / .pt, colour = "#111111") +
    annotate("text", x = KX, y = KR[1:3], label = c("G", "C", "M"), hjust = 0, vjust = 0.5, family = "Arial", fontface = "bold", size = 5.0 / .pt, colour = "#111111") +
    annotate("text", x = KX + 2.6, y = KR[1:3], label = c("Glucocorticoid", "Contractile", "Matrix"), hjust = 0, vjust = 0.5, family = "Arial", size = 5.0 / .pt, colour = "#222222") +
    annotate("segment", x = KX, xend = KX + 4.4, y = KR[4:5], yend = KR[4:5], colour = "#6E6E6E", linewidth = WMM(c(0.1, 0.3)) / 0.7528, lineend = "round") +
    annotate("segment", x = KX, xend = KX + 4.4, y = KR[6], yend = KR[6], colour = "#8C8C8C", linewidth = 0.30 / 0.7528, linetype = "22") +
    annotate("text", x = KX + 5.6, y = KR[4:6], label = c("ρ = 0.1", "ρ = 0.3", "q ≥ 0.05"), hjust = 0, vjust = 0.5, family = "Arial", size = 5.0 / .pt, colour = "#222222") +
    annotate("text", x = KX, y = KR[7], label = "(n), donors", hjust = 0, vjust = 0.5, family = "Arial", size = 5.0 / .pt, colour = "#222222") +
    coord_fixed(ratio = 1, xlim = c(0, W), ylim = c(0, H), expand = FALSE, clip = "off") +
    theme_void(base_size = 5, base_family = "Arial") + theme(plot.margin = margin(0, 0, 0, 0), legend.position = "none", plot.background = element_rect(fill = "#FFFFFF", colour = NA))
  wt(ED[, .(fine_type = unname(TLAB[subtype]), pair, donors = n, partial_rho = rho, ci_low = lo, ci_high = hi, q_BH15 = q, drawn_solid = sig, line_width_mm = round(ifelse(sig, WMM(rho), 0.30), 3))], "Fig4d_coupling_triangles.tsv")
  PROV$d <- prov("panel d")
  save_r_panel(pd, "Fig4d", W, H, OUT, legend_boxes_mm = list(legend_box(KX - 0.4, min(KR) - 1.4, W - 0.4, max(KR) + 1.4, H)), provenance = PROV$d)
  LOG$d <- list(n_sig = sum(ED$sig), centres_mm = fc)
})

cat("FIG4 a b d e DONE:", paste(names(PROV), collapse = " "), "\n")
if (any(grepl("^failed_", names(LOG)))) { cat("FAILED PANELS:", paste(sub("^failed_", "", grep("^failed_", names(LOG), value = TRUE)), collapse = " "), "\n"); quit(status = 1) }
