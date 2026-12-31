#!/usr/bin/env Rscript
# Supplementary Fig. 15: additional results of the NR2E3 organoid analysis.
options(warn = 1)
HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(HERE, "..", "common", "lynkeus_common.R"))
D <- rel_path("analyses/figure_inputs/FigureS15/data"); DR <- rel_path("analyses/figure_inputs/FigureS15/revision/data")
SRC <- src_path("SuppFig_15"); MAPS <- src_path("maps"); F8 <- src_path("Fig8"); OUT <- NULL
LET <- letters[1:10]; only <- LET[vapply(LET, want, TRUE)]
SCRIPT <- "supp/render_supp15.R"; ST <- "SuppFig_15"
PW <- list(); PH <- list()
for (k in LET) { s <- panel_size(paste0(ST, k)); PW[[k]] <- s[["W"]]; PH[[k]] <- s[["H"]] }
ORG <- eye_set("organoid_condition"); BR <- EYE_BROAD19_COL; BLAB <- EYE_BROAD19_LABEL
COND_COL <- c("Healthy" = blend_hex(ORG[["Control"]], 0.45), "Corrected" = ORG[["Control"]], "NR2E3-null" = ORG[["NR2E3_loss"]], "AAV-GFP" = blend_hex(ORG[["NR2E3_loss"]], 0.5),
              "AAV-NR2E3" = ORG[["AAV_NR2E3"]], "Patient 2" = blend_hex(ORG[["NR2E3_loss"]], 0.28))
COLS10 <- c("Rod", "Cone", "BC", "AC", "HC", "RGC", "MG", "Astrocyte", "Microglia", "RPE")
LIB <- fread(file.path(D, "s15_libraries.tsv")); setorder(LIB, order); NL <- nrow(LIB); stopifnot(NL == 25, identical(LIB$order, 0:24), all(LIB$condition %in% names(COND_COL)))
EXPL <- unique(LIB$exp_label); SHORT <- c("Main time course" = "Main", "Separate batch" = "Separate", "AAV (NR2E3-null)" = "AAV", "Patient 2" = "P2"); stopifnot(setequal(EXPL, names(SHORT)))
LIB[, `:=`(lib = factor(order, levels = order), exp = factor(exp_label, EXPL))]
PROV <- list(); LOG <- list()
panel <- function(id, expr) tryCatch(expr, error = function(e) { cat(sprintf("PANEL %s FAILED: %s\n", id, conditionMessage(e))); LOG[[paste0("failed_", id)]] <<- conditionMessage(e) })
prov <- function(fn) list(script = SCRIPT, panel = fn)
wt <- function(d, n) { dir.create(SRC, showWarnings = FALSE, recursive = TRUE); tmp <- file.path(SRC, paste0(".", n, ".tmp")); fwrite(d, tmp, sep = "\t", na = "NA"); stopifnot(file.rename(tmp, file.path(SRC, n))) }
lwp <- function(pt) pt / (0.75 * .pt)
fmt <- function(v) format(v, big.mark = ",", trim = TRUE)
scott <- function(x) stats::sd(x) * length(x)^(-1 / 5)
# horizontal colour bar of opaque vector steps at (x, y) mm with tick labels under it and a title above it (code/fig8/render_fig8_abcdef.R; panel j)
bar_h <- function(x, y, w, h, cols, at, labels, title) {
  n <- length(cols); k <- seq_len(n) - 1; d <- data.table(x0 = x + k * w / n, x1 = x + (k + 1) * w / n, f = cols); l <- data.table(x = x + at * w, t = labels)
  list(geom_rect(data = d, aes(xmin = x0, xmax = x1, ymin = y, ymax = y + h), fill = d$f, colour = d$f, linewidth = lwp(0.25)),
       annotate("rect", xmin = x, xmax = x + w, ymin = y, ymax = y + h, fill = NA, colour = "#475569", linewidth = lwp(0.3)),
       geom_segment(data = l, aes(x = x, xend = x, y = y, yend = y - 0.5), colour = "#475569", linewidth = lwp(0.3), inherit.aes = FALSE),
       geom_text(data = l, aes(x = x, y = y - 0.8, label = t), family = "Arial", size = 5 / .pt, colour = "#222222", hjust = 0.5, vjust = 1, inherit.aes = FALSE),
       annotate("text", x = x, y = y + h + 0.8, label = title, family = "Arial", size = 5 / .pt, colour = "#111111", hjust = 0, vjust = 0))
}
txt <- function(x, y, label, pt = 5, colour = "#222222", hjust = 0.5, vjust = 0.5, angle = 0, face = "plain") annotate("text", x = x, y = y, label = label, family = "Arial", size = pt / .pt, colour = colour, hjust = hjust, vjust = vjust, angle = angle, fontface = face)
base_theme <- theme_eye() + theme(axis.line = element_line(linewidth = .3), axis.ticks = element_line(linewidth = .25), axis.text = element_text(size = 5.2, colour = "#202020"), axis.title = element_text(size = 5.6),
                                  legend.text = element_text(size = 5.0), legend.title = element_text(size = 5.2), legend.key.size = unit(2.4, "mm"), panel.grid = element_blank())

if (any(c("a", "b") %in% only)) {
  q <- fread(file.path(D, "s15a_qc_cells.tsv")); stopifnot(nrow(q) == sum(LIB$n_cells), setequal(q$order, LIB$order))
  k <- match(q$order, LIB$order); q[, `:=`(lib = LIB$lib[k], exp = LIB$exp[k], cond = factor(LIB$condition[k], names(COND_COL)))]
  st <- q[, .(q1 = as.numeric(quantile(n_detected_genes, 0.25)), md = as.numeric(median(n_detected_genes)), q3 = as.numeric(quantile(n_detected_genes, 0.75)), n = .N), keyby = order]
  stopifnot(max(abs(st$md - LIB$median_genes)) <= 0.5)
  fr <- fread(file.path(D, "s15b_class_fraction.tsv")); setorder(fr, order); stopifnot(identical(fr$order, LIB$order), max(abs(rowSums(fr[, ..COLS10]) - 1)) < 1e-4)
  m <- melt(fr, id.vars = "order", variable.name = "cls", value.name = "f", variable.factor = FALSE); m[, cls := factor(cls, levels = COLS10)]; k <- match(m$order, LIB$order); m[, `:=`(lib = LIB$lib[k], exp = LIB$exp[k])]
  tfac <- theme(strip.background = element_blank(), panel.spacing.x = unit(1.5, "mm"), legend.key.size = unit(2.1, "mm"), legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1.2, "mm"), legend.key.spacing.y = unit(0, "mm"))
  mk_a <- function(mg) ggplot(q, aes(lib, n_detected_genes)) +
    geom_violin(aes(fill = cond), scale = "width", width = 0.8, trim = TRUE, colour = "#555555", linewidth = lwp(0.3)) +
    stat_summary(fun.min = function(v) stats::quantile(v, 0.25), fun.max = function(v) stats::quantile(v, 0.75), geom = "linerange", colour = INK, linewidth = lwp(0.8)) +
    stat_summary(fun = stats::median, geom = "point", shape = 21, fill = "#FFFFFF", colour = INK, size = 0.75, stroke = 0.28) +
    facet_grid(. ~ exp, scales = "free_x", space = "free_x") + scale_fill_manual(values = COND_COL, name = NULL, drop = FALSE) +
    scale_y_continuous(breaks = c(2000, 4000, 6000), labels = fmt, limits = c(0, NA), expand = expansion(mult = c(0, 0.03))) + labs(x = NULL, y = "Genes per cell") +
    base_theme + tfac + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), strip.text = element_blank(), plot.margin = margin(mg[1], mg[2], mg[3], mg[4], "mm"))
  mk_b <- function(mg) ggplot(m, aes(lib, f, fill = cls)) +
    geom_col(position = position_fill(reverse = TRUE), width = 0.62) +
    geom_text(data = LIB, aes(x = lib, y = 1.10, label = sprintf("%.0f", 100 * assigned_frac)), inherit.aes = FALSE, vjust = 0, family = "Arial", size = 5 / .pt, colour = "#333333") +
    facet_grid(. ~ exp, scales = "free_x", space = "free_x", switch = "x", labeller = as_labeller(c(SHORT[1:3], "Patient 2" = "P2"))) +
    scale_fill_manual(values = BR[COLS10], labels = unname(BLAB[COLS10]), name = NULL) + scale_x_discrete(labels = stats::setNames(LIB$label, as.character(LIB$lib))) +
    scale_y_continuous(breaks = c(0, 0.5, 1, 1.175), labels = c("0", "0.5", "1", "Assigned (%)"), limits = c(0, 1.27), expand = c(0, 0)) + labs(x = NULL, y = "Share of assigned cells") +
    base_theme + tfac + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 5.0), strip.placement = "outside", strip.text = element_text(size = 5.0, colour = "#222222", margin = margin(0.6, 0, 0, 0, "mm")),
                              strip.clip = "off", axis.title.y = element_text(hjust = 0.3), plot.margin = margin(mg[1], mg[2], mg[3], mg[4], "mm"))
  MA <- c(3.0, 0.6, 0.6, 0.6); MB <- c(3.0, 0.6, 0.6, 0.6); Wab <- PW[["a"]]; stopifnot(PW[["b"]] == Wab)
  ra <- panel_range(mk_a(MA), Wab); rb <- panel_range(mk_b(MB), Wab); x0 <- max(ra[1], rb[1]); x1 <- min(ra[2], rb[2])                       # the common plotting area of the two panels
  MA[4] <- MA[4] + x0 - ra[1]; MA[2] <- MA[2] + ra[2] - x1; MB[4] <- MB[4] + x0 - rb[1]; MB[2] <- MB[2] + rb[2] - x1
  pa <- mk_a(MA); pb <- mk_b(MB); ra2 <- panel_range(pa, Wab); rb2 <- panel_range(pb, Wab); stopifnot(max(abs(ra2 - rb2)) < 0.05)
  LOG$ab <- list(plotting_area_mm = round(ra2, 2), difference_between_a_and_b_mm = max(abs(ra2 - rb2)))
}
if ("a" %in% only) panel("a", {
  wt(st[, .(library = LIB$label, condition = LIB$condition, experiment = LIB$exp_label, cells = n, genes_per_cell_q25 = q1, median = md, q75 = q3)], "SuppFig15a_genes_per_cell.tsv")
  PROV$a <- prov("panel a")
  save_r_panel(pa, paste0(ST, "a"), PW[["a"]], PH[["a"]], OUT, provenance = PROV$a)
  LOG$a <- list(cells = nrow(q), libraries = NL)
})
if ("b" %in% only) panel("b", {
  wt(cbind(LIB[, .(library = label, condition, experiment = exp_label, cells = n_cells, assigned_share = assigned_frac)], fr[, ..COLS10]), "SuppFig15b_class_shares.tsv")
  PROV$b <- prov("panel b")
  save_r_panel(pb, paste0(ST, "b"), PW[["b"]], PH[["b"]], OUT, provenance = PROV$b)
  LOG$b <- list(libraries = NL)
})

if ("c" %in% only) panel("c", {
  suppressPackageStartupMessages(library(ggridges))
  W <- PW[["c"]]; H <- PH[["c"]]
  qr <- fread(file.path(D, "s15e_rod_margin_cells.tsv")); libs <- LIB[order %in% unique(qr$order)]; n <- nrow(libs); xr <- c(-0.7, 1.0); gx <- seq(xr[1], xr[2], length.out = 300); OVER <- 2.2; GAP <- 0.9
  base <- numeric(n); cur <- 0
  for (i in n:1) { base[i] <- cur; cur <- cur + 1 + (if (i > 1 && libs$exp[i - 1] != libs$exp[i]) GAP else 0) }                    # the last library at the bottom; extra space between experiments (as panel 4b)
  libs[, `:=`(y = base, n_rod = vapply(order, function(o) sum(qr$order == o), 0L))]; ytop <- max(base) + OVER + 0.2
  R <- rbindlist(lapply(seq_len(n), function(k) { r <- libs[k]; v <- qr[order == r$order, lynkeus_rod_cone_margin]
    de <- stats::density(v, bw = scott(v), kernel = "gaussian", from = xr[1], to = xr[2], n = 300)$y; data.table(order = r$order, lib = r$label, cond = r$condition, y = r$y, x = gx, h = de / max(de) * OVER) }))
  R[, cond := factor(cond, names(COND_COL))]; grp <- libs[, .(y = (min(y) + max(y)) / 2 + 0.4), by = exp]; grp[, lab := unname(SHORT[as.character(exp)])]
  pc <- ggplot() + geom_vline(xintercept = 0, colour = "#777777", linewidth = lwp(0.4), linetype = "22")
  for (k in seq_len(n)) pc <- pc + ggridges::geom_ridgeline(data = R[order == libs$order[k]], aes(x = x, y = y, height = h, fill = cond), colour = "#333333", linewidth = lwp(0.4))      # from the top row down: a ridge lies in front of the row above it
  pc <- pc + geom_text(data = grp, aes(x = xr[2] + 0.035 * diff(xr), y = y, label = lab), angle = 270, hjust = 0.5, vjust = 0, family = "Arial", size = 5 / .pt, colour = "#222222") +
    scale_fill_manual(values = COND_COL, guide = "none") + scale_x_continuous(breaks = c(-0.5, 0, 0.5, 1.0), labels = ticks, expand = c(0, 0)) +
    scale_y_continuous(breaks = libs$y + 0.18, labels = libs$label, limits = c(-0.25, ytop), expand = c(0, 0)) + coord_cartesian(xlim = xr, clip = "off") +
    labs(x = "Rod–Cone margin (rod-labelled cells)", y = NULL) +
    base_theme + theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(), axis.text.y = element_text(size = 5.0, colour = "#333333", vjust = 0), axis.title.x = element_text(size = 5.4), plot.margin = margin(3.0, 4.2, 0.6, 0.6, "mm"))
  wt(libs[, .(library = label, condition, experiment = exp_label, base_line = y, rod_labelled_cells = n_rod)], "SuppFig15c_libraries.tsv")
  wt(R[, .(library = lib, order, x, height_in_rows = h)], "SuppFig15c_ridges.tsv")
  PROV$c <- prov("panel c")
  save_r_panel(pc, paste0(ST, "c"), W, H, OUT, provenance = PROV$c)
  LOG$c <- list(libraries = n, cells = nrow(qr))
})

if ("d" %in% only) panel("d", {
  W <- PW[["d"]]; H <- PH[["d"]]
  ref <- fread(file.path(MAPS, "panorama_reference.tsv.gz")); org <- fread(file.path(MAPS, "organoid_on_panorama.tsv.gz")); old <- fread(file.path(DR, "s15c_author_ganglion.tsv"))
  g <- org[author_celltype == "RGC"]; stopifnot(nrow(ref) == 250133, nrow(g) == 2608, nrow(old) == 2608)
  nn <- vapply(seq_len(nrow(g)), function(i) which.min(abs(old$pano_x - g$x_release[i]) + abs(old$pano_y - g$y_release[i])), 1L)
  stopifnot(max(abs(old$pano_x[nn] - g$x_release) + abs(old$pano_y[nn] - g$y_release)) < 2e-3)
  g[, call := old$lynkeus_pred_broad[nn]]; ca <- sort(unique(old$lynkeus_pred_broad))
  stopifnot(identical(as.integer(table(factor(g$call, levels = ca))), as.integer(table(factor(old$lynkeus_pred_broad, levels = ca)))))
  KW <- 16.0; m <- fit_map(ref$x, ref$y, c(0.8, 0.8, W - KW - 0.6, H - 3.4)); ref[, `:=`(x = m$fx(x), y = m$fy(y))]; g[, `:=`(x = m$fx(x), y = m$fy(y))]
  gr <- print_grid(ref, 0.145); BG <- blend_hex(unname(eye_col("direction", "ns")), 0.6); tint <- c(RGC = blend_hex(BR[["RGC"]], 0.40), AC = blend_hex(BR[["AC"]], 0.40))
  gr[, col := fifelse(broad == "RGC", tint[["RGC"]], fifelse(broad == "AC", tint[["AC"]], BG))]
  RGCC <- EYE_EXPR_HEX[5]; g[, col := fifelse(call == "AC", BR[["AC"]], fifelse(call == "RGC", RGCC, "#6E6E6E"))]
  set.seed(3); g <- g[sample.int(.N)]
  NAMES <- c("RGC", "AC", "BC", "MG", "Rod", "Cone", "HC")
  own <- gr[, .(x, y, island = broad)]
  for (k in NAMES) { i <- which(own$island == k); set(own, i = i[!largest_island(own$x[i], own$y[i])], j = "island", value = paste0(k, " (other island)")) }
  lx <- W - KW + 0.6
  pl <- place_labels(data.table(label = NAMES, island = NAMES), own, W, H, boxes = data.table(x0 = c(0, lx - 0.6), y0 = c(H - 4, 0), x1 = c(5.4, W), y1 = c(H, H)), pt = 5, dia = 0.17, pad = 0.5,
                     keep_off = g[, .(x, y)], leader_from = 1.4, max_d = 12, cross_ok = TRUE, clear = TRUE, satellite = " (other island)")
  ky <- H / 2 + 6
  pc <- mm_canvas(W, H) + dots(gr, gr$col, 0.17) + dots(g, g$col, 0.30) + label_layers(pl, colour = "#333333", lead = "#8C8C8C") +
    txt(lx, ky + 4.4, "Author ganglion", hjust = 0) + txt(lx, ky + 2.3, "cells, Lynkeus", hjust = 0) + txt(lx, ky + 0.2, "call:", hjust = 0) +
    annotate("point", x = lx + 0.8, y = ky - 2.6 - (0:2) * 2.4, colour = c(BR[["AC"]], RGCC, "#6E6E6E"), size = pt_mm(0.9), stroke = 0, shape = 16) +
    annotate("text", x = lx + 2.2, y = ky - 2.6 - (0:2) * 2.4, label = c("AC", "RGC", "other / none"), hjust = 0, vjust = 0.5, family = "Arial", size = A5, colour = "#222222")
  cnt <- g[, .N, keyby = call]
  wt(g[, .(query_global_row, library = gsm, experiment, lynkeus_call = call, x_mm = round(x, 3), y_mm = round(y, 3))], "SuppFig15d_author_ganglion_cells.tsv")
  PROV$d <- prov("panel d")
  save_r_panel(pc, paste0(ST, "d"), W, H, OUT, legend_boxes_mm = list(legend_box(lx - 0.4, ky - 2.6 - 2 * 2.4 - 1.4, W - 0.3, ky + 5.6, H)), provenance = PROV$d)
  LOG$d <- list(reference_dots = nrow(gr), ganglion_cells = nrow(g), calls = as.list(setNames(cnt$N, cnt$call)))
})

if ("e" %in% only) panel("e", {
  suppressPackageStartupMessages({ library(ComplexHeatmap); library(circlize) })
  W <- PW[["e"]]; H <- PH[["e"]]
  ct <- fread(file.path(D, "s15d_crosstab_counts.tsv")); rows <- ct$author_group; M <- as.matrix(ct[, ..COLS10]); n <- rowSums(M); Fr <- M / n
  FrD <- Fr; rownames(FrD) <- sprintf("%s (%s)", rows, fmt(n)); colnames(FrD) <- unname(BLAB[COLS10]); gp5 <- function(...) gpar(fontsize = 5, fontfamily = "Arial", ...)
  colf <- circlize::colorRamp2(seq(0, 1, length.out = length(EYE_EXPR_HEX)), EYE_EXPR_HEX)
  cw <- min(3.4, (W - max(text_w(rownames(FrD), 5)) - 12.5) / 10); rh <- min(cw - 0.35, (H - 3.4 - max(text_w(colnames(FrD), 5)) - 6.8) / nrow(FrD)); stopifnot(cw >= 2.4, rh >= 1.9)
  ht <- Heatmap(FrD, name = "Fraction", col = colf, cluster_rows = FALSE, cluster_columns = FALSE, use_raster = FALSE, rect_gp = gpar(col = NA), border = TRUE, border_gp = gpar(col = "#333333", lwd = 0.6),
                row_names_side = "left", row_names_gp = gp5(col = "#222222"), column_names_gp = gp5(col = "#222222"), column_names_rot = 90, column_title = "Lynkeus annotation (adult reference)", column_title_side = "top", column_title_gp = gp5(col = "#111111"),
                width = unit(10 * cw, "mm"), height = unit(nrow(FrD) * rh, "mm"),
                cell_fun = function(j, i, x, y, w, h, fill) if (Fr[i, j] >= 0.10) grid.text(sprintf("%.0f", 100 * Fr[i, j]), x, y, gp = gp5(col = if (Fr[i, j] > 0.55) "#FFFFFF" else "#222222")),
                heatmap_legend_param = list(title = "Fraction", at = c(0, 0.5, 1), labels = c("0", "0.5", "1"), title_gp = gp5(col = "#111111"), labels_gp = gp5(), legend_height = unit(13, "mm"), grid_width = unit(1.6, "mm")))
  wt(data.table(author_group = rows, cells = n, Fr), "SuppFig15e_row_fractions.tsv")
  PROV$e <- prov("panel e")
  save_r_panel(function() ComplexHeatmap::draw(ht, padding = unit(c(0.6, 0.6, 3.4, 0.6), "mm")), paste0(ST, "e"), W, H, OUT, provenance = PROV$e)
  LOG$e <- list(rows = length(rows), cell_mm = c(cw, rh))
})

if ("f" %in% only) panel("f", {
  suppressPackageStartupMessages({ library(ComplexHeatmap); library(circlize) })
  W <- PW[["f"]]; H <- PH[["f"]]
  m <- fread(file.path(D, "s15i_markers.tsv")); genes <- unique(m[order(gene_order), gene]); ng <- length(genes)
  m[, cid := paste(e_i, cond_label)]; conds <- unique(m[, .(cid, cond_label, exp_label, e_i)])
  conds[, `:=`(line = match(substr(cond_label, 1, 1), c("H", "C", "N", "U", "G", "R", "P")), day = as.integer(sub("^[A-Z]", "", cond_label)))]; stopifnot(!anyNA(conds$line), !anyNA(conds$day))
  setorder(conds, e_i, line, day); nc <- nrow(conds); stopifnot(nc == 14, uniqueN(m$cond_label) == 12, ng == 17, nrow(m) == ng * nc, all(conds$exp_label %in% names(SHORT)))
  X <- matrix(NA_real_, ng, nc, dimnames = list(genes, conds$cond_label)); X[cbind(match(m$gene, genes), match(m$cid, conds$cid))] <- m$mean_ln1p_cp10k; stopifnot(!anyNA(X))
  vmax <- ceiling(max(X) * 2) / 2; colf <- circlize::colorRamp2(seq(0, vmax, length.out = length(EYE_EXPR_HEX)), EYE_EXPR_HEX); gp5 <- function(...) gpar(fontsize = 5, fontfamily = "Arial", ...)
  cw <- min(2.9, (W - max(text_w(genes, 5)) - 13.5 - 3 * 1.0) / nc); rh <- min(2.6, (H - 3.4 - 3.2 - max(text_w(conds$cond_label, 5)) - 2.8) / ng); stopifnot(cw >= 2.0, rh >= 1.9)
  ht <- Heatmap(X, name = "expr", col = colf, cluster_rows = FALSE, cluster_columns = FALSE, use_raster = FALSE, rect_gp = gpar(col = "#FFFFFF", lwd = 0.4), border = FALSE,
                column_split = factor(unname(SHORT[conds$exp_label]), levels = unique(unname(SHORT[conds$exp_label]))), column_gap = unit(1.0, "mm"), column_title_gp = gp5(col = "#222222"),
                row_names_side = "left", row_names_gp = gp5(col = "#222222", fontface = "italic"), column_names_gp = gp5(col = "#222222"), column_names_rot = 90, width = unit(nc * cw, "mm"), height = unit(ng * rh, "mm"),
                heatmap_legend_param = list(title = "Mean\nexpression,\nln(1 + CP10K)", at = c(0, vmax / 2, vmax), labels = ticks(c(0, vmax / 2, vmax)), title_gp = gp5(col = "#111111", lineheight = 0.9), labels_gp = gp5(), legend_height = unit(13, "mm"), grid_width = unit(1.6, "mm")))
  wt(merge(m[, .(gene, cid, mean_ln1p_cp10k)], conds[, .(cid, condition = cond_label, experiment = exp_label)], by = "cid")[order(match(cid, conds$cid), match(gene, genes)), .(experiment, condition, gene, mean_ln1p_cp10k)], "SuppFig15f_marker_means.tsv")
  PROV$f <- prov("panel f")
  save_r_panel(function() ComplexHeatmap::draw(ht, padding = unit(c(0.6, 0.6, 3.4, 0.6), "mm")), paste0(ST, "f"), W, H, OUT, provenance = PROV$f)
  LOG$f <- list(genes = ng, conditions = nc, vmax = vmax, cell_mm = c(cw, rh))
})

if ("g" %in% only) panel("g", {
  W <- PW[["g"]]; H <- PH[["g"]]
  fc <- fread(file.path(D, "s15f_contrasts.tsv")); stopifnot(nrow(fc) == 7)
  fc[, y := rev(seq_len(.N)) + c(0, 0, -.4, -.4, -.4, -.8, -1.2)]
  pcol <- c("NR2E3 effect" = ORG[["NR2E3_loss"]], "AAV rescue" = ORG[["AAV_NR2E3"]], "AAV time" = "#7A7A7A", "batch" = "#4D4D4D")
  xr <- range(c(fc$lo, fc$hi, 0)); xr <- xr + c(-.05, .05) * diff(xr)
  pg <- ggplot(fc) + geom_vline(xintercept = 0, linetype = "22", linewidth = .28, colour = "#969696") +
    geom_segment(aes(x = lo, xend = hi, y = y, yend = y, colour = group), linewidth = .6) +
    geom_point(aes(estimate, y, fill = group), shape = 21, size = 1.7, stroke = .35, colour = "#252525") +
    scale_colour_manual(values = pcol, guide = "none") + scale_fill_manual(values = pcol, guide = "none") +
    scale_y_continuous(breaks = fc$y, labels = fc$contrast, expand = expansion(add = .6)) + scale_x_continuous(limits = xr, labels = ticks) +
    labs(x = "Difference in Rod–Cone margin", y = NULL) + base_theme +
    theme(axis.text.y = element_text(size = 5.0, hjust = 1, margin = margin(r = 2)), axis.line.y = element_blank(), axis.ticks.y = element_blank(), plot.margin = margin(3, 3, 0.6, 0.6, "mm"))
  PROV$g <- prov("panel g")
  save_r_panel(pg, paste0(ST, "g"), W, H, OUT, provenance = PROV$g)
  LOG$g <- list(rows = nrow(fc))
})

if ("h" %in% only) panel("h", {
  W <- PW[["h"]]; H <- PH[["h"]]
  s <- fread(file.path(D, "s15g_dpt.tsv")); CL <- c("RPC" = EYE_SCORE_HEX[2], "Transition" = EYE_SCORE_HEX[4], "Rod" = BR[["Rod"]], "Cone" = BR[["Cone"]]); stopifnot(setequal(s$cluster, names(CL)))
  s[, `:=`(pt = pseudotime / max(pseudotime), cluster = factor(cluster, levels = names(CL)))]; setorder(s, cluster); XR <- c(0, 1); YR <- range(s$dpt)
  dens <- function(col, rng) rbindlist(lapply(names(CL), function(cl) { d <- stats::density(s[cluster == cl][[col]], from = rng[1], to = rng[2], n = 160); data.table(cluster = cl, pos = d$x, dens = d$y / max(d$y)) }))
  dt_top <- dens("pt", XR); dt_rt <- dens("dpt", YR); dt_top[, cluster := factor(cluster, names(CL))]; dt_rt[, cluster := factor(cluster, names(CL))]
  p_top <- ggplot(dt_top, aes(pos, dens, colour = cluster)) + geom_line(linewidth = 0.3) + scale_colour_manual(values = CL, guide = "none") +
    scale_x_continuous(limits = XR, expand = c(0.02, 0.02)) + scale_y_continuous(limits = c(0, 1.08), expand = c(0, 0)) + theme_void(base_family = "Arial") + theme(plot.margin = margin(3.0, 0.2, 0, 0.6, "mm"))
  p_rt <- ggplot(dt_rt, aes(pos, dens, colour = cluster)) + geom_line(linewidth = 0.3) + scale_colour_manual(values = CL, guide = "none") +
    scale_x_continuous(limits = YR, expand = c(0.02, 0.02)) + scale_y_continuous(limits = c(0, 1.08), expand = c(0, 0)) + coord_flip() + theme_void(base_family = "Arial") + theme(plot.margin = margin(0.2, 0.6, 2.0, 0, "mm"))
  p_main <- ggplot(s, aes(pt, dpt, colour = cluster)) + geom_point(size = pt_mm(0.22), stroke = 0, shape = 16) +
    scale_colour_manual(values = CL, labels = c("RPC", "Transitional", "Rod", "Cone"), name = NULL, guide = guide_legend(override.aes = list(size = pt_mm(0.95)))) +
    scale_x_continuous(limits = XR, breaks = seq(0, 1, 0.2), labels = ticks, expand = c(0.02, 0.02)) + scale_y_continuous(limits = YR, labels = ticks, expand = c(0.02, 0.02)) +
    labs(x = "Slingshot pseudotime", y = "Diffusion pseudotime (destiny)") + base_theme +
    theme(legend.position = "inside", legend.position.inside = c(0.02, 0.99), legend.justification = c(0, 1), legend.key.size = unit(2.3, "mm"), legend.spacing.y = unit(0, "mm"), legend.margin = margin(0, 0, 0, 0), plot.margin = margin(0.2, 0.2, 0.6, 0.6, "mm"))
  ph <- patchwork::wrap_plots(p_top, patchwork::plot_spacer(), p_main, p_rt, ncol = 2, widths = c(5.6, 0.62), heights = c(0.62, 5.6))
  rc <- stats::cor(s$pt, s$dpt, method = "spearman")
  wt(rbind(cbind(margin = "top (slingshot pseudotime)", dt_top), cbind(margin = "right (diffusion pseudotime)", dt_rt)), "SuppFig15h_margins.tsv")
  PROV$h <- prov("panel h")
  save_r_panel(ph, paste0(ST, "h"), W, H, OUT, provenance = PROV$h)
  LOG$h <- list(cells = nrow(s), spearman = rc)
})

if ("i" %in% only) panel("i", {
  W <- PW[["i"]]; H <- PH[["i"]]
  hp <- fread(file.path(D, "s15h_pseudotime_by_day.tsv"))
  hp[, condition := factor(c(nd_control = "Healthy", iso_control = "Corrected", nr2e3_null = "NR2E3-null")[author_line], levels = c("Healthy", "Corrected", "NR2E3-null"))]; stopifnot(!anyNA(hp$condition))
  cols <- c("Healthy" = blend_hex(ORG[["Control"]], .45), "Corrected" = ORG[["Control"]], "NR2E3-null" = ORG[["NR2E3_loss"]]); pdg <- position_dodge(width = 10)
  pi_ <- ggplot(hp, aes(day, median, colour = condition, group = condition)) + geom_linerange(aes(ymin = q25, ymax = q75), linewidth = .4, position = pdg) + geom_line(linewidth = .5, position = pdg) + geom_point(size = 1.2, position = pdg) +
    scale_colour_manual(values = cols, name = NULL) + scale_x_continuous(breaks = c(40, 80, 120, 160, 260)) + scale_y_continuous(limits = c(0, 1), breaks = c(0, .5, 1), labels = ticks) +
    labs(x = "Culture day", y = "Pseudotime (median, IQR)") + base_theme + theme(legend.position = "inside", legend.position.inside = c(.98, .02), legend.justification = c(1, 0))
  PROV$i <- prov("panel i")
  save_r_panel(pi_, paste0(ST, "i"), W, H, OUT, provenance = PROV$i)
  LOG$i <- list(rows = nrow(hp))
})

if ("j" %in% only) panel("j", {
  W <- PW[["j"]]; H <- PH[["j"]]
  g <- fread(file.path(F8, "SuppFig15_density_grid.tsv.gz")); rec <- jsonlite::read_json(file.path(F8, "Fig8c_record.json")); ref <- fread(file.path(MAPS, "panorama_reference.tsv.gz"))
  lims <- unlist(rec$limits); sb <- rec[["separate batch"]]; stopifnot(nrow(g) == 90000, sb$cells_per_line == 5819)
  KW <- 31; py <- 1.2; mh <- H - 3.8 - py; sc <- mh / (lims[4] - lims[3]); mw <- sc * (lims[2] - lims[1]); gap <- (W - KW - 3 * mw) / 3.5; stopifnot(gap > 1.5); px <- gap / 2 + (0:2) * (mw + gap)
  g[, `:=`(x = (x - lims[1]) * sc, y = (y - lims[3]) * sc)]
  B <- g[, .(x, y, z = reference)]; lev <- rec$silhouette_level_share_of_max * max(B$z); A <- g[, .(x, y, z = null)]; C <- g[, .(x, y, z = corrected)]; R <- g[, .(x, y, r = log2_ratio)]
  mx <- max(A$z, C$z); br <- c(mx * 2^(-8:-1), Inf); rb <- c(-Inf, -1, -0.6, -0.3, -0.12, 0.12, 0.3, 0.6, 1, Inf); rc <- RATIO_COL; rc[5] <- NA          # classes as in Fig. 8c
  mv <- function(d, k) { d <- copy(d); d[, `:=`(x = x + px[k], y = y + py)]; d }
  cls <- function(k, d, breaks, cols, val) { d <- mv(d, k); lapply(which(!is.na(cols)), function(i) geom_contour_filled(data = d, aes(x, y, z = .data[[val]]), breaks = breaks[i + 0:1], fill = cols[i])) }
  sil <- function(k) silhouette_layers(mv(B, k), lev); line <- function(k) geom_contour(data = mv(B, k), aes(x, y, z = z), breaks = lev, colour = "#8A97A6", linewidth = 0.2)
  NM <- c("NR2E3-null", "Corrected", "NR2E3-null against corrected")
  rr <- copy(ref); rr[, `:=`(x = (x - lims[1]) * sc + px[3], y = (y - lims[3]) * sc + py)]; own <- print_grid(rr, 0.3); ob <- own[, .(x, y)]; own <- own[, .(x, y, island = broad)]
  for (k in c("Rod", "Cone")) { i <- which(own$island == k); set(own, i = i[!largest_island(own$x[i], own$y[i], cell = 0.6)], j = "island", value = paste0(k, " (other island)")) }
  kx <- W - KW + 1.2
  pl <- place_labels(data.table(label = c("Rod", "Cone"), island = c("Rod", "Cone")), own, W, H, boxes = data.table(x0 = c(0, 0, kx - 1.2), y0 = c(H - 3.8, 0, 0), x1 = c(W, px[3] - 0.4, W), y1 = c(H, H, H)),
                     dia = 0.9, keep_off = ob, leader_from = 1.2, margin = 0.4, cross_ok = TRUE)
  dd <- rbindlist(lapply(sb$culture_days, as.data.table))
  pj <- mm_canvas(W, H) + sil(1) + cls(1, A, br, DENSITY_RAMP, "z") + line(1) + sil(2) + cls(2, C, br, DENSITY_RAMP, "z") + line(2) + sil(3) + cls(3, R, rb, rc, "r") + line(3) +
    annotate("text", x = px + mw / 2, y = H - 1.9, label = NM, family = "Arial", size = text_pt(5.5), colour = "#111111", vjust = 0.5) + label_layers(pl, colour = "#333F4D") +
    txt(kx, H - 7.0, "Separate differentiation batch", 5, "#111111", hjust = 0) + txt(kx, H - 9.2, sprintf("%s cells per line", fmt(sb$cells_per_line)), 5, "#222222", hjust = 0) +
    bar_h(kx, H - 21.0, 26, 1.4, c(SILHOUETTE, DENSITY_RAMP), c(0.06, 0.94), c("Low", "High"), "Cell density (each step doubles)") +
    bar_h(kx, H - 33.0, 26, 1.4, replace(RATIO_COL, 5, SILHOUETTE), c(1 / 9, 0.5, 8 / 9), c("−1", "0", "1"), "log2 (NR2E3-null / corrected)")
  wt(dd, "SuppFig15j_cells_by_culture_day.tsv")
  PROV$j <- prov("panel j")
  save_r_panel(pj, paste0(ST, "j"), W, H, OUT, legend_boxes_mm = list(legend_box(kx - 0.4, H - 37.0, kx + 26.6, H - 5.6, H)), provenance = PROV$j)
  LOG$j <- list(map_mm = c(mw, mh), gap_mm = gap)
})

lg <- file.path(SRC, sprintf("SuppFig15_log_%s.json", paste(only, collapse = ""))); dir.create(SRC, showWarnings = FALSE, recursive = TRUE); tmp <- paste0(lg, ".tmp", Sys.getpid())
jsonlite::write_json(LOG, tmp, auto_unbox = TRUE, pretty = TRUE, digits = NA, null = "null"); stopifnot(file.rename(tmp, lg))
cat("SUPP 15 DONE:", paste(names(PROV), collapse = " "), "\n")
if (any(grepl("^failed_", names(LOG)))) { cat("FAILED PANELS:", paste(sub("^failed_", "", grep("^failed_", names(LOG), value = TRUE)), collapse = " "), "\n"); quit(status = 1) }
