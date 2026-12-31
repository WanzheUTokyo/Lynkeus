#!/usr/bin/env Rscript
# Supplementary Fig. 3, panels a to e, i and j: additional analyses of perturbation responses.
options(warn = 1)
HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(HERE, "..", "common", "lynkeus_common.R"))
source(file.path(CODE, "supp", "helpers_release.R"))     # place_labels (labels of points), txt_w_mm, panel_mm, line_obs, key_text, key_pt, sym_t, sym_i, symlog
suppressPackageStartupMessages({ library(ggtext); library(ComplexHeatmap); library(circlize) })
ST <- "SuppFig_03"; SRC <- src_path(ST); OUT <- NULL; SCRIPT <- "supp/render_supp03.R"
DIN <- rel_path("analyses/figure_inputs/FigureS3/data"); F3 <- rel_path("analyses/perturbation_figure_inputs")
LET <- c("a", "b", "c", "d", "e", "i", "j"); only <- LET[vapply(LET, want, TRUE)]
SZ <- list(); for (k in LET) SZ[[k]] <- unname(panel_size(paste0(ST, k)))                    # W, H in mm from the page file
PROV <- list(); log <- list()
panel <- function(id, expr) tryCatch(expr, error = function(e) { cat(sprintf("PANEL %s FAILED: %s\n", id, conditionMessage(e))); log[[paste0("failed_", id)]] <<- conditionMessage(e) })
prov <- function(fn) list(script = SCRIPT, panel = fn)
prov2 <- function(fn) list(script = SCRIPT, panel = fn)
wt <- function(d, n) { dir.create(SRC, showWarnings = FALSE, recursive = TRUE); n <- paste0("SuppFig_03", sub("^s3", "", n)); tmp <- file.path(SRC, paste0(".", n, ".tmp")); fwrite(d, tmp, sep = "\t", na = "NA"); stopifnot(file.rename(tmp, file.path(SRC, n))) }
lgl <- function(x) as.logical(as.character(x))
lwp <- function(pt) pt / (0.75 * .pt)
fmt <- function(v) format(v, big.mark = ",", trim = TRUE)
th <- theme_eye() + theme(axis.line = element_line(linewidth = .3), axis.ticks = element_line(linewidth = .25),
                          axis.text = element_text(size = 5.2, colour = "#292929"), axis.title = element_text(size = 5.6),
                          legend.text = element_text(size = 5.0), legend.title = element_text(size = 5.2, face = "plain"), plot.margin = margin(3, .8, .6, .6, "mm"))
DIV <- eye_ramp("ramp_diverging"); EXPR <- eye_ramp("ramp_expression"); SCORE <- eye_ramp("ramp_score"); TERR <- eye_ramp("ramp_terrain")
UPC <- DIV[5]; DNC <- DIV[1]; NS <- "#C8C8C8"; INK <- "#111111"; GREY <- "#4D4D4D"
MODC <- c("1" = SCORE[4], "2" = TERR[4], "3" = SCORE[2], "4" = TERR[7])          # as Figure 3k
hml <- function(title, lh = 12) list(title = title, title_gp = gpar(fontsize = 5.2, fontfamily = "Arial"), labels_gp = gpar(fontsize = 5.0, fontfamily = "Arial"),
                                      legend_height = unit(lh, "mm"), grid_width = unit(1.8, "mm"))
axm <- fromJSON(rel_path("atlas/corpus/axes_manifest_v3.json"), simplifyVector = FALSE)
LABEL_GENES <- unique(unlist(lapply(axm$axes, function(a) unlist(a$core_70$genes))))
stopifnot(length(LABEL_GENES) > 100)
G5 <- if (any(c("c", "d") %in% only)) fread(rel_path("perturbation_library/targeted_experiments/dose_response/g5in/g5in_dose_curves.tsv")) else NULL
PYV <- fromJSON(file.path(DIN, "figS3_py_values.json"), simplifyVector = FALSE)
OPC <- c(zero = SCORE[5], minus2 = SCORE[3], plus2 = EXPR[4])               # the three operations as in Fig. 3a, b
OPL <- c(zero = "Zeroing", minus2 = "−2 bins", plus2 = "+2 bins")

if ("a" %in% only) panel("a", {
  W <- SZ$a[1]; H <- SZ$a[2]
  Hh <- fread(file.path(DIN, "s3a_hist.tsv")); meta <- fromJSON(file.path(DIN, "s3_meta.json"))$a; ex <- fread(file.path(F3, "f3b.tsv"))
  OPS <- c("zero", "minus2", "plus2"); n_all <- sum(unlist(meta$n_edits)); stopifnot(n_all == PYV$a$n_all, all(colSums(Hh[, ..OPS]) == unlist(meta$n_edits)[OPS]))
  mid <- (Hh$log10_left + Hh$log10_right) / 2; width <- Hh$log10_right - Hh$log10_left
  cs <- cumsum(rowSums(Hh[, ..OPS])); cs <- cs / cs[length(cs)]              # x range: 0.5-99.5 % of all edits
  lo <- Hh$log10_left[which(cs >= 0.005)[1]]; hi <- Hh$log10_right[which(cs >= 0.995)[1]]; XL <- c(floor(lo * 4) / 4, ceiling(hi * 4) / 4)
  long <- rbindlist(lapply(OPS, function(o) data.table(op = o, x = mid, y = Hh[[o]] / sum(Hh[[o]]) / width))); long[, opf := factor(OPL[op], unname(OPL[OPS]))]
  med <- vapply(OPS, function(o) stats::median(ex[op == o]$displacement_v2), 0); stopifnot(max(abs(med - unlist(PYV$a$grm6_median)[OPS])) < 1e-12)
  cand <- c(1e-4, 2e-4, 5e-4, 1e-3, 2e-3, 5e-3, 1e-2, 2e-2, 5e-2, 1e-1, 2e-1, 5e-1); xt <- log10(cand); xt <- xt[xt >= XL[1] & xt <= XL[2]]
  CC <- stats::setNames(unname(OPC[OPS]), unname(OPL[OPS])); FF <- stats::setNames(blend_hex(unname(OPC[OPS]), 0.16), unname(OPL[OPS])); md <- data.table(opf = factor(unname(OPL[OPS]), unname(OPL[OPS])), x = log10(med)); md[, yend := vapply(seq_len(.N), function(i) { q <- long[op == OPS[i]]; stats::approx(q$x, q$y, xout = md$x[i], rule = 2)$y }, 0)]
  pa <- ggplot(long[x >= XL[1] & x <= XL[2]], aes(x, y)) + geom_area(aes(fill = opf), position = "identity", colour = NA, show.legend = FALSE) + geom_line(aes(colour = opf), linewidth = lwp(0.8)) +
    geom_segment(data = md, aes(x = x, xend = x, y = 0, yend = yend, colour = opf, linetype = "GRM6 median (Fig. 3b)"), linewidth = lwp(0.4), key_glyph = "vline") +      # up to the curve of its own operation (a line over the whole height crossed the key)
    scale_colour_manual(values = CC, name = NULL) + scale_fill_manual(values = FF, guide = "none") + scale_linetype_manual(values = c("GRM6 median (Fig. 3b)" = "11"), name = NULL, labels = expression(italic("GRM6") ~ "median (Fig. 3b)")) +
    scale_x_continuous(breaks = xt, labels = format(10^xt, drop0trailing = TRUE, trim = TRUE, scientific = FALSE)) + coord_cartesian(xlim = XL, expand = FALSE, ylim = c(0, max(long$y) * 1.04)) +
    labs(x = sprintf("Overall displacement ‖Δz‖ (%.1f million edits)", n_all / 1e6), y = "Density") + th +
    theme(axis.title.x = element_text(size = 5.4), legend.position = "inside", legend.position.inside = c(0.995, 0.99), legend.justification = c(1, 1), legend.key.size = unit(2.3, "mm"), legend.key.width = unit(3.2, "mm"), legend.margin = margin(0, 0, 0, 0),
          legend.spacing.y = unit(0.2, "mm"), legend.background = element_blank(), plot.margin = margin(3.2, 1.6, .6, .6, "mm")) +
    guides(colour = guide_legend(order = 1, override.aes = list(linetype = "solid", linewidth = lwp(0.8))), linetype = guide_legend(order = 2, override.aes = list(colour = "#555555")))
  wt(long[x >= XL[1] & x <= XL[2], .(operation = OPL[op], log10_displacement_bin_centre = x, density = y)], "s3a_curves.tsv")
  PROV$a <- prov2("panel a")
  save_r_panel(pa, "SuppFig_03a", W, H, OUT, provenance = PROV$a)
  log$a <- list(n_all = n_all, grm6_median = med)
})

if ("b" %in% only) panel("b", {
  W <- SZ$b[1]; H <- SZ$b[2]
  d <- fread(file.path(DIN, "s3b_genes.tsv")); meta <- fromJSON(file.path(DIN, "s3_meta.json"))$b; cosv <- meta$cos_within_env
  d[, `:=`(x = identity * 1e5, y = region * 1e5, lab = lgl(is_label_gene), core = lgl(core))]; stopifnot(nrow(d) == PYV$b$n_screened, sum(d$core) == PYV$b$n_core)
  d[, `:=`(tx = sym_t(x), ty = sym_t(y))]; lim <- ceiling(max(abs(c(d$tx, d$ty))) * 10) / 10 + 0.1; LIMS <- c(-lim, lim)
  xs <- seq(-10^(lim - .6 + 1), 10^(lim - .6 + 1), length.out = 4001); ln <- data.table(tx = sym_t(xs), ty = sym_t(cosv * xs))[abs(tx) <= lim & abs(ty) <= lim]       # what a response along the identity direction alone gives on the region direction
  br <- c(-1000, -100, -10, 0, 10, 100, 1000); br <- br[abs(sym_t(br)) <= lim]; bl <- ticks(br)
  co <- d[core == TRUE & lab == FALSE]; co[, res := abs(y - cosv * x)]; L <- co[order(-res)][1:4]
  stopifnot(identical(L$gene, unlist(PYV$b$labelled_off_line)), setequal(d[core == TRUE & lab == TRUE]$gene, unlist(PYV$b$label_genes_core)))
  d[, dc := ifelse(x > 0, UPC, DNC)]
  dens <- function(v) { z <- stats::density(v, from = -lim, to = lim, n = 240); data.table(pos = z$x, dens = z$y / max(z$y)) }
  mar <- function(v, flip) { p <- ggplot(dens(v), aes(pos, dens)) + geom_ribbon(aes(ymin = 0, ymax = dens), fill = "#E3E7EC", colour = NA) + geom_line(colour = "#6B7785", linewidth = 0.3) + scale_x_continuous(limits = LIMS, expand = c(0, 0)) + scale_y_continuous(limits = c(0, 1.08), expand = c(0, 0)) + theme_void(base_family = "Arial")
    if (flip) p + coord_flip() + theme(plot.margin = margin(0.2, 0.6, 0, 0, "mm")) else p + theme(plot.margin = margin(3.2, 0.2, 0, 0.6, "mm")) }
  mk_main <- function(extra = list()) ggplot(d, aes(tx, ty)) + geom_hline(yintercept = 0, colour = "#E6E6E6", linewidth = lwp(0.4)) + geom_vline(xintercept = 0, colour = "#E6E6E6", linewidth = lwp(0.4)) +
    geom_path(data = ln, colour = "#8C8C8C", linewidth = lwp(0.5), linetype = "dashed") +
    geom_point(data = d[core == FALSE & lab == FALSE], colour = NS, size = .5, stroke = 0) + extra[["lead"]] +
    geom_point(data = d[core == FALSE & lab == TRUE], shape = 21, fill = "white", colour = "#9A9A9A", size = .9, stroke = .22) +
    geom_point(data = d[core == TRUE & lab == FALSE], aes(fill = I(dc)), shape = 21, colour = INK, size = 1.35, stroke = .25) +
    geom_point(data = d[core == TRUE & lab == TRUE], aes(colour = I(dc)), shape = 21, fill = "white", size = 1.35, stroke = .5) + extra[["txt"]] + extra[["key"]] +
    scale_x_continuous(limits = LIMS, breaks = sym_t(br), labels = bl, expand = c(0, 0)) + scale_y_continuous(limits = LIMS, breaks = sym_t(br), labels = bl, expand = c(0, 0)) +
    labs(x = "Identity readout after zeroing (×10⁻⁵, symlog)", y = "Region readout after zeroing (×10⁻⁵, symlog)") + th + theme(axis.title = element_text(size = 5.2), plot.margin = margin(0.2, 0.2, 0.6, 0.6, "mm"))
  wrap <- function(pm) patchwork::wrap_plots(mar(d$tx, FALSE), patchwork::plot_spacer(), pm, mar(d$ty, TRUE), patchwork::plot_spacer(), patchwork::plot_spacer(), ncol = 2, widths = c(5.6, 0.5), heights = unit(c(3.0, 1, 9.8), c("mm", "null", "mm")))      # third row: the key (same heights as the final plot, so that the plotting area measured here is the final one)
  g0 <- patchwork::patchworkGrob(wrap(mk_main())); xs_ <- c(0, cumsum(.units_mm(g0$widths, W, TRUE))); ys_ <- c(0, cumsum(.units_mm(g0$heights, H, FALSE))); pl_ <- g0$layout[grepl("^panel", g0$layout$name), ]; pm_ <- pl_[which.max((pl_$r - pl_$l + 1) * (pl_$b - pl_$t + 1)), ]
  pw <- xs_[pm_$r + 1] - xs_[pm_$l]; ph <- ys_[pm_$b + 1] - ys_[pm_$t]; mx <- function(v) (v + lim) / (2 * lim) * pw; my <- function(v) (v + lim) / (2 * lim) * ph; ix <- function(m) -lim + m / pw * 2 * lim; iy <- function(m) -lim + m / ph * 2 * lim
  ents <- c(sprintf("Screened (%s)", fmt(nrow(d))), sprintf("Reproduced (%d)", sum(d$core)), "Label gene of a\nstate sentence", sprintf("Expected from the angle of\nthe two readouts (cos %s)", mns(sprintf("%.2f", cosv))))
  ob <- d[core == TRUE | lab == TRUE]; lnr <- data.frame(x0 = mx(ln$tx) - 0.3, x1 = mx(ln$tx) + 0.3, y0 = my(ln$ty) - 0.3, y1 = my(ln$ty) + 0.3, soft = TRUE)[seq(1, nrow(ln), length.out = 160), ]
  lnr <- rbind(lnr, data.frame(x0 = c(0, mx(0) - 0.2), x1 = c(pw, mx(0) + 0.2), y0 = c(my(0) - 0.2, 0), y1 = c(my(0) + 0.2, ph), soft = TRUE))                    # the two zero lines: no name on them, a leader may cross
  bg <- d[core == FALSE & lab == FALSE]                                                                                            # the screened inputs: no name on them, a leader may pass
  P <- place_point_labels(mx(L$tx), my(L$ty), txt_w_mm(L$gene, 5.0, italic = TRUE) * 1.05 + 0.5, 1.9, rep(0.75, nrow(L)), c(0.4, pw - 0.4), c(0.4, ph - 0.4),
                          circles = rbind(data.frame(x = mx(ob$tx), y = my(ob$ty), r = 0.7, own = match(ob$gene, L$gene, nomatch = 0L), free = FALSE), data.frame(x = mx(bg$tx), y = my(bg$ty), r = 0.22, own = 0L, free = TRUE)),
                          rects = lnr, soft_w = 1.0, cross_w = 1.2, dists = c(0, 0.5, 1.0, 1.6, 2.4, 3.4, 4.6, 6.0, 7.8, 10, 12.5, 15.5, 19))      # cross_w: a named gene inside the dense group has no way out that passes no neighbour; its leader runs under the markers
  if (any(P$hard > 0)) cat("S03b: no free place for", paste(L$gene[P$hard > 0], collapse = ", "), "\n")
  stopifnot(all(P$hard == 0)); ld <- P[P$lead, ]
  c2 <- 2.6 + max(text_w(ents[1:2], 5)) + 3.0; stopifnot(c2 + 2.6 + max(text_w(unlist(strsplit(ents[3:4], "\n", fixed = TRUE)), 5)) <= pw + 5.5); KY <- c(6.5, 2.3)
  kd <- data.frame(x = c(0.9, 0.9, c2 + 0.9, c2 + 0.9), y = KY[c(1, 2, 1, 2)], t = ents)
  p_key <- ggplot() + annotate("point", x = kd$x[1], y = kd$y[1], colour = NS, size = .7, stroke = 0) + annotate("point", x = kd$x[2], y = kd$y[2], shape = 21, fill = UPC, colour = INK, size = 1.35, stroke = .25) +
    annotate("point", x = kd$x[3], y = kd$y[3], shape = 21, fill = "white", colour = "#666666", size = 1.35, stroke = .5) +
    annotate("segment", x = kd$x[4] - 0.8, xend = kd$x[4] + 0.8, y = kd$y[4], yend = kd$y[4], colour = "#8C8C8C", linewidth = lwp(0.5), linetype = "dashed") +
    annotate("text", x = kd$x + 1.7, y = kd$y, label = kd$t, hjust = 0, vjust = 0.5, family = "Arial", size = 5 / .pt, colour = "#222222", lineheight = 0.95) +
    coord_cartesian(xlim = c(0, pw), ylim = c(0, 8.8), expand = FALSE, clip = "off") + theme_void(base_family = "Arial") + theme(plot.margin = margin(0.6, 0.2, 0.4, 0.6, "mm"))
  wrap2k <- function(pm) patchwork::wrap_plots(mar(d$tx, FALSE), patchwork::plot_spacer(), pm, mar(d$ty, TRUE), p_key, patchwork::plot_spacer(), ncol = 2, widths = c(5.6, 0.5), heights = unit(c(3.0, 1, 9.8), c("mm", "null", "mm")))
  pb <- wrap2k(mk_main(list(lead = if (nrow(ld)) geom_segment(data = data.frame(x = ix(ld$lx0), y = iy(ld$ly0), xend = ix(ld$lx1), yend = iy(ld$ly1)), aes(x = x, y = y, xend = xend, yend = yend), colour = "#555555", linewidth = lwp(0.3), inherit.aes = FALSE),
                            txt = geom_text(data = data.frame(x = ix(P$cx), y = iy(P$cy), g = L$gene), aes(x, y, label = g), family = "Arial", fontface = "italic", size = 5 / .pt, colour = INK, inherit.aes = FALSE))))
  wt(d[core == TRUE | lab == TRUE, .(gene, identity_readout_x1e5 = x, region_readout_x1e5 = y, reproduced = core, label_gene = lab, named_in_the_panel = gene %in% L$gene)], "s3b_points.tsv")
  PROV$b <- prov2("panel b")
  save_r_panel(pb, "SuppFig_03b", W, H, OUT, legend_boxes_mm = list(), provenance = PROV$b)
  log$b <- list(named = L$gene, lim = lim)
})

if ("c" %in% only) {
  W <- SZ$c[1]; H <- SZ$c[2]
  g5 <- copy(G5); g5[, dose_usable := lgl(dose_usable)]
  stopifnot(nrow(g5) == 669 * 13, setequal(unique(g5$level), -6:6), all(g5$context == "BC::RB"))
  amp <- g5[level %in% c(-2, 2), .(amp = sum(abs(within))), by = gene]
  genes <- amp[order(-amp)]$gene
  lv <- -6:6
  M <- as.matrix(dcast(g5, gene ~ level, value.var = "within")[match(genes, gene), as.character(lv), with = FALSE]) * 1e4
  U <- as.matrix(dcast(g5, gene ~ level, value.var = "dose_usable")[match(genes, gene), as.character(lv), with = FALSE])
  M[!U] <- NA; rownames(M) <- genes
  n_unusable <- sum(!U)
  v <- round(as.numeric(quantile(abs(M), .99, na.rm = TRUE)), 1)
  ht <- Heatmap(M, name = "Identity", col = colorRamp2(c(-v, 0, v), c(DIV[1], DIV[3], DIV[5])), na_col = "#BDBDBD", cluster_rows = FALSE, cluster_columns = FALSE,
                show_row_names = FALSE, column_labels = mns(ifelse(lv == 0, "0", sprintf("%+d", lv))), column_names_rot = 0, column_names_centered = TRUE,
                column_names_gp = gpar(fontsize = 5.0, fontfamily = "Arial"), row_title = sprintf("%d inputs (RB)", nrow(M)), row_title_gp = gpar(fontsize = 5.4, fontfamily = "Arial"),
                use_raster = FALSE,
                right_annotation = rowAnnotation(mk = anno_mark(at = which(genes == "ABCC8"), labels = "ABCC8", labels_gp = gpar(fontsize = 5.0, fontfamily = "Arial", fontface = "italic"),
                                                                 link_gp = gpar(lwd = .6, col = "#666666"), link_width = unit(1.6, "mm"))),
                heatmap_legend_param = c(hml("Identity\nreadout\n(×10⁻⁴)"), list(at = c(-v, 0, v), labels = c(sprintf("≤ −%.1f", v), "0", sprintf("≥ %.1f", v)))))
  draw_c <- function() { draw(ht, padding = unit(c(5, .6, 3, .6), "mm"), heatmap_legend_side = "right")
    grid.text("Input change (bins)", x = unit(.42, "npc"), y = unit(1.9, "mm"), gp = gpar(fontsize = 5.4, fontfamily = "Arial")) }
  save_r_panel(draw_c, "SuppFig_03c", W, H, OUT, legend_boxes_mm = list(c(W - 11.5, H / 2 - 9, W - .6, H / 2 + 9)),
               provenance = prov("panel c"))
  log$c <- list(n_inputs = nrow(M), n_levels = length(lv), n_cells_nonzero = 669L * 12L, n_unusable = n_unusable, colour_limit_x1e4 = v,
                abcc8_rank = which(genes == "ABCC8"), top10 = head(genes, 10),
                n_monotone_sign = sum(sign(M[, "6"]) == sign(M[, "2"]) & sign(M[, "-6"]) == sign(M[, "-2"]), na.rm = TRUE))
}

if ("d" %in% only) {
  W <- SZ$d[1]; H <- SZ$d[2]
  c6 <- fread(rel_path("analyses/perturbation_derived_statistics/c6_s3_updown_classes.tsv"))
  x <- c6[layer == "fine" & broad_name == "BC" & short_name == "RB"]
  stopifnot(uniqueN(x$unit_code) == 1)
  g5genes <- unique(G5$gene)
  x <- x[gene %in% g5genes & is.finite(minus2_within_binexcess) & is.finite(plus2_within_binexcess)]
  x[, `:=`(xx = minus2_within_binexcess * 1e4, yy = plus2_within_binexcess * 1e4, bid = !lgl(within_same_sign), bid512 = shape_class_raw512 != "same_direction",
           lab = gene %in% LABEL_GENES, amp = abs(minus2_within_binexcess) + abs(plus2_within_binexcess))]
  stopifnot(!anyNA(x$bid))
  agree <- mean(x$bid == x$bid512)
  x[, cls := factor(ifelse(bid, "Opposite sign", "Same sign"), levels = c("Opposite sign", "Same sign"))]
  labs_ <- head(x[bid == TRUE & lab == FALSE][order(-amp)]$gene, 8)
  labs_ <- unique(c(labs_, "ABCC8")); stopifnot("ABCC8" %in% x$gene)
  XLd <- range(x$xx) + c(-1, 1) * .08 * diff(range(x$xx)); YLd <- range(x$yy) + c(-1, 1) * .08 * diff(range(x$yy))
  base_d <- function(lay = list()) ggplot(x, aes(xx, yy)) +
    geom_hline(yintercept = 0, colour = "#C4C4C4", linewidth = .14) + geom_vline(xintercept = 0, colour = "#C4C4C4", linewidth = .14) +
    geom_abline(slope = -1, intercept = 0, colour = "#BDBDBD", linetype = 2, linewidth = .16) +
    geom_point(data = x[bid == FALSE & lab == FALSE & bid512 == FALSE], aes(colour = cls), size = .55, stroke = 0) +
    geom_point(data = x[bid == TRUE & lab == FALSE & bid512 == FALSE], aes(colour = cls), size = .75, stroke = 0) +
    geom_point(data = x[bid512 == TRUE & lab == FALSE], aes(colour = cls, shape = "Opposed (512-d)"), size = 1.4, stroke = 0, show.legend = c(colour = FALSE, shape = TRUE)) +
    geom_point(data = x[lab == TRUE], aes(shape = "Label gene of a state sentence"), colour = "#555555", fill = "white", size = .95, stroke = .3) +
    scale_shape_manual(values = c("Opposed (512-d)" = 17, "Label gene of a state sentence" = 21), breaks = c("Opposed (512-d)", "Label gene of a state sentence"),
                       labels = c("Opposed in 512-d", "Label gene of a\nstate sentence"), name = NULL) +
    lay[["seg"]] +
    geom_point(data = x[gene == "ABCC8"], shape = 23, fill = NA, colour = INK, size = 1.8, stroke = .45) +
    lay[["txt"]] +
    scale_colour_manual(values = c("Opposite sign" = EXPR[4], "Same sign" = "#A8A8A8"), name = NULL) +
    scale_x_continuous(labels = ticks) + scale_y_continuous(labels = ticks) +
    coord_fixed(ratio = 1, xlim = XLd, ylim = YLd, expand = FALSE, clip = "off") +
    labs(x = "Identity response to −2 bins (×10⁻⁴)", y = "Identity response to +2 bins (×10⁻⁴)") + th +
    theme(legend.position = "bottom", legend.direction = "vertical", legend.box = "horizontal", legend.key.size = unit(2.0, "mm"), legend.margin = margin(0, 0, 0, 0),
          legend.box.margin = margin(-1.2, 0, 0, 0, "mm"), legend.spacing.y = unit(0, "mm")) +
    guides(colour = guide_legend(order = 1, override.aes = list(size = 1.2)), shape = guide_legend(order = 2, override.aes = list(size = c(1.4, 1.2), colour = "#555555", fill = c(NA, "white"), stroke = c(0, .4))))
  pm <- panel_mm(base_d(), W, H)
  asp <- diff(YLd) / diff(XLd)                                  # coord_fixed: the panel keeps the data aspect inside the gtable cell
  pm <- if (pm[["h"]] / pm[["w"]] > asp) c(w = pm[["w"]], h = pm[["w"]] * asp) else c(w = pm[["h"]] / asp, h = pm[["h"]])
  tx <- function(v) (v - XLd[1]) / diff(XLd) * pm[["w"]]; ty <- function(v) (v - YLd[1]) / diff(YLd) * pm[["h"]]
  L <- x[gene %in% labs_]
  rad <- ifelse(x$lab, .45, ifelse(x$bid512, .55, ifelse(x$bid, .3, .25))); rad[x$gene == "ABCC8"] <- .7
  ax0 <- line_obs(tx(XLd[1]), ty(0), tx(XLd[2]), ty(0)); ay0 <- line_obs(tx(0), ty(YLd[1]), tx(0), ty(YLd[2]))
  pl <- place_labels(tx(L$xx), ty(L$yy), txt_w_mm(L$gene, 5.0, italic = TRUE) + .3, rep(1.95, nrow(L)), c(tx(x$xx), ax0$x, ay0$x), c(ty(x$yy), ax0$y, ay0$y),
                     c(rad, ax0$r, ay0$r), c(0, pm[["w"]]), c(0, pm[["h"]]), dists = c(0, 1.2, 2.6, 4.4, 6.5, 9, 12), cross_w = .6)
  L[, `:=`(lx = XLd[1] + pl$cx / pm[["w"]] * diff(XLd), ly = YLd[1] + pl$cy / pm[["h"]] * diff(YLd), ld = pl$dist)]
  pd <- base_d(list(seg = geom_segment(data = L[ld > .9], aes(x = xx, y = yy, xend = lx, yend = ly), linewidth = .13, colour = "#555555"),
                    txt = geom_label(data = L, aes(x = lx, y = ly, label = gene), family = "Arial", fontface = "italic", size = 5.0 / .pt, colour = INK,
                                     fill = "white", linewidth = 0, label.r = unit(0, "lines"), label.padding = unit(.1, "mm"))))
  wt(x[, .(gene, xx, yy, bid, bid512, lab)], "s3d_updown.tsv")
  save_r_panel(pd, "SuppFig_03d", W, H, OUT, provenance = prov("panel d"))
  log$d <- list(n_inputs = nrow(x), n_bidirectional_within = sum(x$bid), n_bidirectional_512d = sum(x$bid512), agreement_within_vs_512d = agree,
                shown_classification = "within-axis sign (512-d cosine class agrees in this share of inputs)", labelled = labs_,
                n_label_genes = sum(x$lab), abcc8 = x[gene == "ABCC8", .(xx, yy, bid, bid512)])
}

if ("e" %in% only) {
  W <- SZ$e[1]; H <- SZ$e[2]
  cm <- fread(file.path(DIN, "s3e_corr.tsv"))
  genes <- cm$gene; mod <- cm$module; Mc <- as.matrix(cm[, -(1:2)]); rownames(Mc) <- genes
  stopifnot(identical(colnames(Mc), genes), nrow(Mc) == 120, identical(as.integer(table(mod)), c(8L, 98L, 13L, 1L)))
  nodes <- fread(file.path(F3, "f3k_nodes.tsv")); nodes[, `:=`(hub = lgl(hub), lab = lgl(is_label_gene))]
  hubs <- nodes[hub == TRUE & lab == FALSE]$gene
  ML <- c("1" = "M1 (8): hypoxia\nlabel genes", "2" = "M2 (98)", "3" = "M3 (13)", "4" = "M4 (1)")
  ha <- HeatmapAnnotation(Module = factor(mod, levels = 1:4), col = list(Module = MODC), show_annotation_name = FALSE, height = unit(2.2, "mm"),
                          annotation_legend_param = list(Module = list(title = "Module (genes)", at = 1:4, labels = unname(ML),
                                                                       title_gp = gpar(fontsize = 5.2, fontfamily = "Arial"), labels_gp = gpar(fontsize = 5.0, fontfamily = "Arial"),
                                                                       grid_height = unit(2, "mm"), grid_width = unit(2, "mm"))))
  bot <- HeatmapAnnotation(nodes = anno_mark(at = which(genes %in% hubs), labels = genes[genes %in% hubs], side = "bottom", labels_rot = 90,
                                             labels_gp = gpar(fontsize = 5.0, fontfamily = "Arial", fontface = "italic"), link_height = unit(1.6, "mm"),
                                             link_gp = gpar(lwd = .6, col = "#666666")))
  htc <- Heatmap(Mc, name = "Profile r", col = colorRamp2(seq(-1, 1, length.out = 5), DIV), cluster_rows = FALSE, cluster_columns = FALSE,
                 top_annotation = ha, bottom_annotation = bot, show_row_names = FALSE, show_column_names = FALSE, use_raster = FALSE,
                 heatmap_legend_param = c(hml("Correlation (r)", 12), list(at = c(-1, 0, 1), labels = c("−1", "0", "1"))))
  st_m <- c(1, which(diff(mod) != 0) + 1); en_m <- c(st_m[-1] - 1, length(mod))
  draw_e <- function() {
    draw(htc, padding = unit(c(1, .6, 3.8, 3.2), "mm"), merge_legend = TRUE, heatmap_legend_side = "right")   # 3.8 mm top, 3.2 mm left: room for the page letter
    decorate_heatmap_body("Profile r", { for (k in seq_along(st_m)) { z <- en_m[k] - st_m[k] + 1
      grid.rect(x = (st_m[k] - 1 + z / 2) / length(mod), y = 1 - (st_m[k] - 1 + z / 2) / length(mod), width = z / length(mod), height = z / length(mod),
                gp = gpar(fill = NA, col = "white", lwd = 1.2)) } })
  }
  save_r_panel(draw_e, "SuppFig_03e", W, H, OUT, legend_boxes_mm = list(c(W - 22, H / 2 - 13, W - .6, H / 2 + 13)),
               provenance = prov("panel e"))
  m <- fromJSON(file.path(DIN, "s3_meta.json"))$e
  log$e <- list(module_sizes = as.integer(table(mod)), hubs_marked = hubs, label_gene_hubs_not_marked = nodes[hub == TRUE & lab == TRUE]$gene,
                mean_r_within_module = m$mean_r_within_module, mean_r_all_pairs = m$mean_r_all_pairs)
}

if ("i" %in% only) {
  W <- SZ$i[1]; H <- SZ$i[2]
  ab <- fread(file.path(F3, "f3j.tsv"))
  stopifnot(nrow(ab) == 7L, all(ab$gene == "ABCC8"))
  ab[, dose_usable := lgl(dose_usable)]; ab <- ab[dose_usable == TRUE]
  setnames(ab, c("sem_HYPOXIA_GLYCOLYTIC_ADAPTATION", "sem_HYPOXIA_GLYCOLYTIC_ADAPTATION_ci_low", "sem_HYPOXIA_GLYCOLYTIC_ADAPTATION_ci_high"), c("hyp", "lo", "hi"))
  ab[level == 0, `:=`(hyp = 0, lo = 0, hi = 0)]
  pi_ <- ggplot(ab, aes(level, hyp * 1e4)) +
    geom_hline(yintercept = 0, colour = "#AAAAAA", linetype = 2, linewidth = .14) + geom_vline(xintercept = 0, colour = "#D7D7D7", linewidth = .13) +
    geom_errorbar(aes(ymin = lo * 1e4, ymax = hi * 1e4), width = .45, linewidth = .2, colour = SCORE[4]) +
    geom_line(linewidth = .3, colour = SCORE[4]) + geom_point(data = ab[level != 0], size = 1.3, colour = SCORE[4]) +
    geom_point(data = ab[level == 0], shape = 21, fill = "white", colour = "#666666", size = 1.4, stroke = .35) +
    scale_x_continuous(breaks = c(-6, -4, -2, 0, 2, 4, 6), labels = function(z) ifelse(z > 0, paste0("+", z), sub("-", "−", z))) +
    scale_y_continuous(labels = function(z) sub("-", "−", format(z, trim = TRUE))) +
    labs(x = "Input change (bins)", y = "*ABCC8*, hypoxia state readout (×10⁻⁴)") + th +
    theme(axis.title.y = ggtext::element_markdown(size = 5.6, family = "Arial"))
  save_r_panel(pi_, "SuppFig_03i", W, H, OUT, provenance = prov("panel i"))
  log$i <- list(levels = ab$level, hyp_x1e4 = round(ab$hyp * 1e4, 3), lo_x1e4 = round(ab$lo * 1e4, 3), hi_x1e4 = round(ab$hi * 1e4, 3),
                levels_ci_excluding_0 = ab[level != 0 & (lo > 0 | hi < 0)]$level)
}

if ("j" %in% only) {
  W <- SZ$j[1]; H <- SZ$j[2]
  v0 <- fread(file.path(F3, "f3d_alt_lynBC_06.tsv")); v0[, lab := lgl(is_label_gene)]
  v <- v0[identity_screenable == 1 & is.finite(minus_log10_q_identity)]
  stopifnot(all(v0[identity_robust == 1]$identity_nominee == 1))
  v[, `:=`(x = identity_effect * 1e5, y = minus_log10_q_identity)]
  v[, cls := fifelse(identity_robust == 1, fifelse(x > 0, "rob_pos", "rob_neg"), fifelse(identity_nominee == 1, fifelse(x > 0, "nom_pos", "nom_neg"), "bg"))]
  FILL <- c(rob_pos = UPC, rob_neg = DNC, nom_pos = blend_hex(UPC, .45), nom_neg = blend_hex(DNC, .45), bg = NS)
  pick <- function(d) { pos <- d[x > 0][order(-abs(x))]; neg <- d[x < 0][order(-abs(x))]
    np <- min(4, nrow(pos)); nn <- min(4, nrow(neg)); if (np < 4) nn <- min(8 - np, nrow(neg)); if (nn < 4) np <- min(8 - nn, nrow(pos))
    rbind(pos[seq_len(np)], neg[seq_len(nn)]) }
  labd <- pick(v[identity_robust == 1 & lab == FALSE]); would <- pick(v[identity_robust == 1])
  xm <- max(abs(v$x)); XL <- c(-1, 1) * 10^(ceiling(log10(xm) * 10) / 10) * 1.05; YL <- c(0, max(v$y) * 1.07)
  br <- c(-1000, -100, -10, 0, 10, 100, 1000); br <- br[abs(br) <= max(abs(XL))]
  base_j <- function(lay = list()) ggplot(v, aes(x, y)) + lay[["seg"]] +
    geom_hline(yintercept = -log10(.05), linetype = 2, colour = "#999999", linewidth = .2) + geom_vline(xintercept = 0, colour = "#DDDDDD", linewidth = .2) +
    geom_point(data = v[cls == "bg" & lab == FALSE], colour = NS, size = .5, stroke = 0) +
    geom_point(data = v[cls == "bg" & lab == TRUE], shape = 21, fill = "white", colour = "#9A9A9A", size = .9, stroke = .22) +
    geom_point(data = v[cls %in% c("nom_pos", "nom_neg") & lab == FALSE], aes(fill = cls), shape = 21, colour = "white", size = 1.15, stroke = .2) +
    geom_point(data = v[cls %in% c("rob_pos", "rob_neg") & lab == FALSE], aes(fill = cls), shape = 21, colour = INK, size = 1.35, stroke = .25) +
    geom_point(data = v[cls != "bg" & lab == TRUE], aes(colour = cls), shape = 21, fill = "white", size = 1.35, stroke = .5) +
    lay[["txt"]] +
    scale_fill_manual(values = FILL, guide = "none") + scale_colour_manual(values = FILL, guide = "none") +
    scale_x_continuous(transform = symlog, breaks = br, labels = function(z) sub("-", "−", format(z, trim = TRUE, big.mark = "")), limits = XL, expand = expansion(mult = 0)) +
    scale_y_continuous(limits = YL, expand = expansion(mult = 0)) +
    labs(x = "Identity shift after zeroing\n(×10⁻⁵, symlog)", y = "−log10 q") + th + theme(plot.margin = margin(3, .6, 13.5, .6, "mm"))
  pm <- panel_mm(base_j(), W, H)
  xt <- sym_t(XL)
  v[, `:=`(px = (sym_t(x) - xt[1]) / diff(xt) * pm[["w"]], py = (y - YL[1]) / diff(YL) * pm[["h"]])]
  rad <- fifelse(v$cls == "bg", fifelse(v$lab, .42, .26), fifelse(v$cls %like% "rob", .62, .55))
  hq <- line_obs(0, -log10(.05) / diff(YL) * pm[["h"]], pm[["w"]], -log10(.05) / diff(YL) * pm[["h"]])
  vz <- line_obs((0 - xt[1]) / diff(xt) * pm[["w"]], 0, (0 - xt[1]) / diff(xt) * pm[["w"]], pm[["h"]])
  L <- v[gene %in% labd$gene]
  pl <- place_labels(L$px, L$py, txt_w_mm(L$gene, 5.0, italic = TRUE) + .3, rep(1.95, nrow(L)), c(v$px, hq$x, vz$x), c(v$py, hq$y, vz$y), c(rad, hq$r, vz$r),
                     c(0, pm[["w"]]), c(0, pm[["h"]]), dists = c(0, 1.2, 2.6, 4.4, 6.5, 9, 12, 15), cross_w = .8)
  L[, `:=`(lx_d = sym_i(xt[1] + pl$cx / pm[["w"]] * diff(xt)), ly_d = YL[1] + pl$cy / pm[["h"]] * diff(YL), ld = pl$dist)]
  pj <- base_j(list(seg = geom_segment(data = L[ld > .9], aes(x = x, y = y, xend = lx_d, yend = ly_d), linewidth = .14, colour = "#555555"),
                    txt = geom_label(data = L, aes(x = lx_d, y = ly_d, label = gene), family = "Arial", fontface = "italic", size = 5.0 / .pt, colour = INK,
                                     fill = "white", linewidth = 0, label.r = unit(0, "lines"), label.padding = unit(.12, "mm"))))
  n_nom <- v[identity_nominee == 1, .N]; n_rob <- v[identity_robust == 1, .N]
  draw_key_j <- function() {                       # two-column key under the x-axis title (bottom plot margin 13.5 mm)
    y0 <- 9.6; p <- 2.5; c2 <- W / 2 + .4
    key_pt(1.6, y0, UPC, INK, 1.5, .5); key_text(sprintf("Robust, + (%d)", v[cls == "rob_pos", .N]), 2.8, y0, 5.0)
    key_pt(1.6, y0 - p, DNC, INK, 1.5, .5); key_text(sprintf("Robust, − (%d)", v[cls == "rob_neg", .N]), 2.8, y0 - p, 5.0)
    key_pt(1.3, y0 - 2 * p, blend_hex(UPC, .45), "white", 1.3, .4); key_pt(2.2, y0 - 2 * p, blend_hex(DNC, .45), "white", 1.3, .4)
    key_text(sprintf("Nominee only (%d)", n_nom - n_rob), 3.1, y0 - 2 * p, 5.0)
    key_pt(c2 + .8, y0, NS, NS, 1.0, .3); key_text(sprintf("Screened (%s)", format(nrow(v), big.mark = ",")), c2 + 2.0, y0, 5.0)
    key_pt(c2 + .8, y0 - p, "white", "#666666", 1.5, .7); key_text("Label gene of a", c2 + 2.0, y0 - p, 5.0); key_text("state sentence", c2 + 2.0, y0 - p - 2.0, 5.0)
    grid.lines(unit(c(c2, c2 + 1.6), "mm"), unit(rep(y0 - 2 * p - 2.0, 2), "mm"), gp = gpar(col = "#999999", lwd = .6, lty = 2)); key_text("q = 0.05", c2 + 2.0, y0 - 2 * p - 2.0, 5.0)
  }
  draw_j <- function() { grid.newpage(); print(pj, newpage = FALSE); draw_key_j() }
  save_r_panel(draw_j, "SuppFig_03j", W, H, OUT, legend_boxes_mm = list(c(.4, .6, W - .4, 11.0)),
               provenance = prov("panel j"))
  log$j <- list(n_screened = nrow(v), n_nominees = n_nom, n_robust = n_rob, n_label_among_nominees = v[identity_nominee == 1 & lab == TRUE, .N],
                n_label_among_robust = v[identity_robust == 1 & lab == TRUE, .N], label_robust = v[identity_robust == 1 & lab == TRUE]$gene,
                labelled = labd$gene, label_genes_rule_would_have_labelled = would[lab == TRUE]$gene,
                named_in_plan = v0[lgl(named_in_plan) == TRUE, .(gene, identity_nominee, identity_robust)])
}

lgf <- file.path(SRC, sprintf("SuppFig03_log_%s.json", paste(only, collapse = ""))); dir.create(SRC, showWarnings = FALSE, recursive = TRUE); tmp <- paste0(lgf, ".tmp", Sys.getpid())
jsonlite::write_json(log, tmp, auto_unbox = TRUE, pretty = TRUE, digits = NA, null = "null"); stopifnot(file.rename(tmp, lgf))
cat("SUPP 03 DONE:", paste(only, collapse = " "), "\n")
if (any(grepl("^failed_", names(log)))) { cat("FAILED PANELS:", paste(sub("^failed_", "", grep("^failed_", names(log), value = TRUE)), collapse = " "), "\n"); quit(status = 1) }
