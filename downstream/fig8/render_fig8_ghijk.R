#!/usr/bin/env Rscript
# Figure 8, panels g to k.
#   g  rod-cone margin of rod-labelled cells in the 23 libraries, as a circular heat map
#   h  expression differences of 17 marker genes in rod-labelled cells
#   i  displacement towards the cone side in adult rods after three edits of the input of NR2E3
#   j  agreement of the three edits per donor
#   k  displacement towards the cone side for every gene zeroed in adult rods, ranked

HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(HERE, "..", "common", "lynkeus_common.R"))
suppressPackageStartupMessages({ library(jsonlite); library(grid) })
D <- rel_path("analyses/figure_inputs/Figure8/base/data"); OUT <- NULL
SCRIPT <- "fig8/render_fig8_ghijk.R"
BLOCK <- c(g = "f", h = "g", i = "h", j = "i", k = "j")
only <- unname(BLOCK[vapply(names(BLOCK), want, TRUE)])
SZ <- lapply(c(f = "Fig8g", g = "Fig8h", h = "Fig8i", i = "Fig8j", j = "Fig8k"), function(s) unname(panel_size(s)))
rd <- function(n) fread(file.path(D, n))
wt8 <- function(d, n) { S8 <- src_path("Fig8"); dir.create(S8, showWarnings = FALSE, recursive = TRUE); tmp <- file.path(S8, paste0(".", n, ".tmp")); fwrite(d, tmp, sep = "\t", na = "NA"); stopifnot(file.rename(tmp, file.path(S8, n))) }
prov <- function(fn) list(script = SCRIPT, panel = fn)
ORG <- eye_set("organoid_condition"); BR <- eye_set("broad19")
cols <- c("Healthy" = blend_hex(ORG[["Control"]], .45), "Corrected" = ORG[["Control"]], "NR2E3-null" = ORG[["NR2E3_loss"]],
          "AAV-GFP" = blend_hex(ORG[["NR2E3_loss"]], .5), "AAV-NR2E3" = ORG[["AAV_NR2E3"]])
dirc <- c("Toward cone" = BR[["Cone"]], "Toward rod" = BR[["Rod"]])
mins <- function(z) gsub("-", "−", format(z, trim = TRUE))
base_theme <- theme_eye() +
  theme(axis.line = element_line(linewidth = .3), axis.ticks = element_line(linewidth = .25), axis.text = element_text(size = 5.4, colour = "#202020"),
        axis.title = element_text(size = 5.8), legend.text = element_text(size = 5.2), legend.title = element_text(size = 5.4),
        legend.position = "right", legend.justification = "center", legend.key.size = unit(2.6, "mm"), panel.grid = element_blank())
CK <- list()

if ("f" %in% only) {
suppressPackageStartupMessages({ library(circlize); library(ComplexHeatmap) })
STEM <- "Fig8g"; W <- SZ$f[1]; H <- SZ$f[2]
TSV <- file.path(D, "8f_margin_libraries.tsv")
cm <- fread(TSV)
old_f <- fromJSON(file.path(D, "prep8_checks.json"), simplifyVector = TRUE)$f
lib_old <- as.data.table(old_f$libraries)
stopifnot(nrow(cm) == 23, old_f$n_libraries == 23, nrow(lib_old) == 23)
m <- merge(cm, lib_old, by = c("batch", "author_library"), suffixes = c("", ".old"))   # library names repeat across batches
stopifnot(nrow(m) == 23, all(m$n_scored == m$n_scored.old), all(m$condition == m$condition.old), all(m$day == m$day.old),
          all(abs(m$mean - m$mean.old) <= 5e-5), all(abs(m$q25 - m$q25.old) <= 1e-5), all(abs(m$q75 - m$q75.old) <= 1e-5))
CK$input <- list(table = TSV, sha256 = sub(" .*", "", system2("sha256sum", TSV, stdout = TRUE)), n_libraries = nrow(cm),
                 equal_to_old_prep8_checks_f = TRUE, by_batch = as.list(table(cm$batch)))
cm[condition == "NR2E3-null, untransduced", condition := "NR2E3-null"]
stopifnot(all(cm$condition %in% names(cols)), all(!is.na(cm$day)), cm[batch == "Main time course", .N] == 15, cm[batch == "Separate differentiation", .N] == 4, cm[batch == "AAV (NR2E3-null organoids)", .N] == 4)
SER <- c("Main time course" = "Time course", "Separate differentiation" = "Other batch", "AAV (NR2E3-null organoids)" = "AAV")      # short names: the column of keys is 13 mm wide
SERC <- c("Time course" = "#334155", "Other batch" = "#94A3B8", "AAV" = "#E2E8F0")
cm[, `:=`(series = unname(SER[batch]), id = sprintf("L%02d", seq_len(.N)), lab = sprintf("D%d", day))]
M <- as.matrix(cm[, .(q75, mean, q25)]); rownames(M) <- cm$id                       # columns from the outside inwards
MC <- matrix(as.character(cm$condition), ncol = 1, dimnames = list(cm$id, "Condition")); MS <- matrix(cm$series, ncol = 1, dimnames = list(cm$id, "Series"))
LIM <- ceiling(max(abs(M)) * 10) / 10; stopifnot(LIM <= 1)
colm <- circlize::colorRamp2(c(-LIM, 0, LIM), c(dirc[["Toward cone"]], "#FFFFFF", dirc[["Toward rod"]]))      # orange, towards adult cones; blue, towards adult rods (the colours of panels i-k)
hc <- stats::hclust(stats::dist(M[, c("q25", "mean", "q75")]))
KW <- 13.6; CW <- W - KW; R <- min(CW / 2 - 0.4, (H - 3.4) / 2 - 0.2)             # the circle stands left of the column of keys; R: outer radius of the band of the names in mm
GAP <- 64; ORD <- NULL; RAD <- NULL; HM <- 6.6; HC1 <- 2.0; HS1 <- 2.0; HL <- 6.2; HD <- 3.6       # opening in degrees; thickness in mm of the three rings of the margin together, of the ring of the condition, of the ring of the series, of the band of the names and of the tree
KY0 <- H - 4.6; KEYEND <- KY0 - 3.5 - 8.0 - 2.9 - (2.5 + 2.4 * 4 + 0.9) - 2.2 - (2.5 + 2.4 * 2 + 0.9)       # the column of keys: height of the first line and of the lower end, mm from the bottom of the panel
draw_g <- function() {
  par(mar = c(0, 0, 0, 0), family = "Arial", ps = 6, xpd = NA, xaxs = "i", yaxs = "i")
  cxm <- CW / 2; cym <- (H - 3.0) / 2                                              # centre of the circle in mm from the lower left corner
  circos.clear()
  circos.par(start.degree = 90, gap.after = GAP, cell.padding = c(0, 0, 0, 0), track.margin = c(0.004, 0.004), points.overflow.warning = FALSE,
             canvas.xlim = c(-cxm, W - cxm) / R, canvas.ylim = c(-cym, H - cym) / R)
  circos.heatmap.initialize(M[, c("q25", "mean", "q75")], cluster = TRUE, clustering.method = "complete", distance.method = "euclidean",
                            dend.callback = function(dend, m, si) dendextend::set(dendextend::set(stats::reorder(dend, rowMeans(m)), "branches_lwd", 0.7), "branches_col", "#1F2937"))      # reorder(dend, rowMeans(m)) is the default of circos.heatmap (turns the branches, the tree stays); line 0.5 pt in slate
  LABT <- HL / R                                                                    # room for the names (culture day) outside
  circos.track(ylim = c(0, 1), track.height = LABT, bg.border = NA, panel.fun = function(x, y) {
    o <- CELL_META$row_order; ORD <<- rownames(M)[o]
    circos.text(seq_along(o) - 0.5, rep(1.45 / HL, length(o)), cm$lab[match(rownames(M)[o], cm$id)], facing = "clockwise", niceFacing = TRUE, adj = c(0, 0.5), cex = 5 / 6, col = "#222222") })
  circos.heatmap(M, col = colm, track.height = HM / R, cell.border = "#FFFFFF", cell.lwd = 0.5, cluster = TRUE)
  circos.heatmap(MC, col = cols, track.height = HC1 / R, cell.border = "#FFFFFF", cell.lwd = 0.5)
  circos.heatmap(MS, col = SERC, track.height = HS1 / R, cell.border = "#FFFFFF", cell.lwd = 0.5, dend.side = "inside", dend.track.height = HD / R,
                 dend.callback = function(dend, m, si) dend)
  S1 <- get.all.sector.index()[1]; nt <- get.current.track.index()
  rt <- vapply(seq_len(nt), function(t) get.cell.meta.data("cell.top.radius", sector.index = S1, track.index = t), 0); rb <- vapply(seq_len(nt), function(t) get.cell.meta.data("cell.bottom.radius", sector.index = S1, track.index = t), 0)
  circos.clear()
  # names of the rings in the opening, beside the first library (12 o'clock): horizontal, ending left of the vertical line
  hm <- which(abs((rt - rb) * R - HM) < 0.05)[1]; stopifnot(!is.na(hm)); h3 <- (rt[hm] - rb[hm]) / 3
  ry <- c(rt[hm] - h3 * c(0.5, 1.5, 2.5), (rt[hm + 1] + rb[hm + 1]) / 2, (rt[hm + 2] + rb[hm + 2]) / 2)
  text(-0.9 / R, ry, c("Upper quartile", "Mean", "Lower quartile", "Condition", "Series"), adj = c(1, 0.5), cex = 5 / 6, col = "#222222")
  RAD <<- list(mm_per_unit = R, centre_mm = c(cxm, cym), ring_top = rt, ring_bottom = rb, heat_track = hm)
  # keys at the right, drawn in mm from the lower left corner of the panel
  ux <- function(mm) grconvertX(mm / 25.4, "inches", "user"); uy <- function(mm) grconvertY(mm / 25.4, "inches", "user"); kx <- W - KW + 0.6; ky <- KY0; CX <- 5 / 6
  text(ux(kx), uy(ky - c(0, 1.9)), c("Rod–Cone", "margin"), adj = c(0, 0.5), cex = CX, col = "#111111"); ky <- ky - 1.9 - 1.6
  nb <- 40; yy <- seq(ky - 8.0, ky, length.out = nb + 1); cc <- colm(seq(-LIM, LIM, length.out = nb))
  rect(ux(kx), uy(yy[-(nb + 1)]), ux(kx + 1.8), uy(yy[-1]), col = cc, border = cc, lwd = 0.4); rect(ux(kx), uy(ky - 8.0), ux(kx + 1.8), uy(ky), col = NA, border = "#475569", lwd = 0.4)
  text(ux(kx + 2.6), uy(ky - c(0.3, 4.0, 7.7)), c(sprintf("%g", LIM), "0", mins(sprintf("%g", -LIM))), adj = c(0, 0.5), cex = CX, col = "#222222"); ky <- ky - 8.0 - 2.9
  key <- function(title, cols_, y0) { text(ux(kx), uy(y0), title, adj = c(0, 0.5), cex = CX, col = "#111111"); y <- y0 - 2.5 - 2.4 * (seq_along(cols_) - 1)
    rect(ux(kx), uy(y - 0.9), ux(kx + 1.9), uy(y + 0.9), col = unname(cols_), border = "#94A3B8", lwd = 0.4); text(ux(kx + 2.7), uy(y), names(cols_), adj = c(0, 0.5), cex = CX, col = "#222222"); min(y) - 0.9 }
  ky <- key("Condition", cols, ky) - 2.2; kyend <- key("Series", SERC, ky)
  stopifnot(abs(kyend - KEYEND) < 1e-9, KEYEND > 0.6)
}
PROV_F <- list(script = SCRIPT, panel = "panel g", stem = STEM, size_mm = c(W, H))
save_r_panel(draw_g, STEM, W, H, OUT, pointsize = 6, legend_boxes_mm = list(c(W - KW + 0.3, H - KY0 - 1.2, W - 0.3, H - KEYEND + 0.4)), provenance = PROV_F)      # the box of the keys, mm from the upper left corner
stopifnot(!is.null(ORD), setequal(ORD, cm$id))
cm[, place_clockwise := match(id, ORD)]
wt8(cm[order(place_clockwise), .(place_clockwise, batch, series, author_library, condition = as.character(condition), day, n_scored, q75, mean, q25, name_outside = lab)], "Fig8g_ring.tsv")
wt8(data.table(quantity = c("mm_per_unit", "centre_x_mm", "centre_y_mm", paste0("ring_top_", seq_along(RAD$ring_top)), paste0("ring_bottom_", seq_along(RAD$ring_bottom)), "heat_track", "opening_deg", "colour_limit"),
               value = c(RAD$mm_per_unit, RAD$centre_mm, RAD$ring_top, RAD$ring_bottom, RAD$heat_track, GAP, LIM)), "Fig8g_geometry.tsv")
nd160 <- cm[series == "Time course" & day == 160]; cat("8g main series, D160:", paste(sprintf("%s %.2f", nd160$condition, nd160$mean), collapse = ", "), "| order:", paste(cm[order(place_clockwise)]$lab, collapse = " "), "\n")
CK$f <- list(n_libraries = 23L, colour_limit = LIM, order_clockwise = cm[order(place_clockwise)]$author_library, main_D160_means = as.list(stats::setNames(round(nd160$mean, 4), as.character(nd160$condition))))
}

if ("g" %in% only) {
  gd <- rd("8g_marker_deltas.tsv")
  genes <- unique(gd[order(gene_order)]$gene); stopifnot(length(genes) == 17)
  gd[, gene := factor(gene, levels = rev(genes))]
  gd[, comparison := factor(comparison, levels = c("D160", "D260", "M D160", "M D280", "N − G", "N − U", "G − U"))]
  gd[, group := factor(group, levels = c("NR2E3-null − corrected", "AAV, D160"),
                       labels = c("NR2E3-null −\ncorrected", "AAV, D160"))]
  max_delta <- max(abs(gd$delta))
  pg <- ggplot(gd, aes(x = comparison, y = gene, fill = delta)) + geom_tile(colour = "white", linewidth = .18) +
    facet_grid(. ~ group, scales = "free_x", space = "free_x") +
    scale_fill_gradientn(colours = eye_ramp("ramp_diverging"), limits = c(-max_delta, max_delta), name = "Δ ln(1 +\nCP10K)",
                         labels = mins) +
    labs(x = NULL, y = NULL) + base_theme +
    theme(axis.line = element_blank(), axis.ticks = element_blank(), axis.text.x = element_text(angle = 35, hjust = 1, size = 5.2),
          axis.text.y = element_text(face = "italic", size = 5.0), strip.text = element_text(size = 5.0, lineheight = .9),
          strip.background = element_blank(), panel.spacing.x = unit(.8, "mm"), legend.key.height = unit(4.4, "mm"),
          legend.key.width = unit(2.0, "mm"), legend.title = element_text(size = 5.0, lineheight = .9), legend.text = element_text(size = 5.0))
  save_r_panel(pg, "Fig8h", SZ$g[1], SZ$g[2], OUT,
               provenance = prov("panel h"))
  CK$g <- list(max_abs_delta = max_delta)
}

if ("h" %in% only) {
  suppressPackageStartupMessages(library(ggdist))
  dm <- rd("8h_donor_means.tsv"); levs <- c("zero", "−2", "+2"); W <- SZ$h[1]; H <- SZ$h[2]
  d <- data.table(x = factor(dm$op_label, levels = levs), donor = dm$donor_code, v = dm$v * 1e3)
  stopifnot(uniqueN(dm$donor_code) == 51, !anyNA(d$x), !anyNA(d$v), all(d[, .N, by = x]$N == 51))
  dons <- sort(unique(d$donor)); d[, xi := as.integer(x)]
  d[, xp := xi - 0.26 + (match(donor, dons) - (length(dons) + 1) / 2) * (0.30 / length(dons))]          # the donors keep their order in every column
  d[, dir := ifelse(v > 0, "Toward cone", "Toward rod")]
  sm <- d[, .(v = mean(v)), by = .(x, xi)]
  ct <- d[, .(lab = sprintf("%d/%d", max(sum(v < 0), sum(v > 0)), .N), m = mean(v)), by = .(x, xi)]
  yr <- range(d$v); ct[, y := ifelse(m > 0, yr[2] + 0.07 * diff(yr), yr[1] - 0.07 * diff(yr))]
  wt8(d[order(xi, match(donor, dons)), .(donor_code = donor, edit = as.character(x), column = xi, place_along_the_axis = xp, shift_toward_cone_x1e3 = v, direction = dir)], "Fig8i_donor_values.tsv")
  wt8(ct[order(xi), .(edit = as.character(x), column = xi, mean_shift_x1e3 = m, donors_on_the_side_of_the_mean = lab)], "Fig8i_edits.tsv")
  SLAB <- blend_hex(EYE_EXPR_HEX[3], 0.40)
  ph <- ggplot(d) +
    geom_hline(yintercept = 0, linewidth = .3, linetype = "22", colour = "#777777") +
    geom_line(aes(xp, v, group = donor), colour = "#DCDCDC", linewidth = .2) +
    ggdist::stat_slab(aes(x = xi + 0.03, y = v, group = x), orientation = "vertical", side = "right", normalize = "groups", scale = 0.40, adjust = 0.9,
                      fill = SLAB, slab_colour = INK, slab_linewidth = 0.24) +
    geom_point(aes(xp, v, colour = dir), size = pt_mm(0.55), stroke = 0, shape = 16) +
    geom_segment(data = sm, aes(x = xi - 0.42, xend = xi + 0.02, y = v, yend = v), linewidth = .45, colour = "#202020") +
    geom_text(data = ct, aes(x = xi, y = y, label = lab), size = 5.0 / .pt, colour = "#202020", family = "Arial") +
    scale_x_continuous(breaks = seq_along(levs), labels = levs, expand = expansion(add = c(.55, .5))) +
    scale_colour_manual(values = dirc, labels = c("Toward cone" = "Toward cone", "Toward rod" = "Toward rod"), name = NULL) +
    scale_y_continuous(labels = function(z) mins(ticks(z)), expand = expansion(mult = c(.06, .06))) +
    guides(colour = guide_legend(override.aes = list(size = pt_mm(1.0)), nrow = 1)) +
    labs(x = "NR2E3 input edit", y = "Shift toward cone (×10⁻³)") + base_theme +
    theme(axis.text.x = element_text(size = 5.2), axis.title.x = element_text(size = 5.4), legend.position = "top", legend.justification = "center",
          legend.text = element_text(size = 5.0), legend.key.size = unit(2.0, "mm"), legend.box.spacing = unit(0.4, "mm"), legend.margin = margin(0, 0, 0, 0))
  save_r_panel(ph, "Fig8i", W, H, OUT,
               provenance = list(script = SCRIPT, panel = "panel i", stem = "Fig8i", size_mm = c(W, H)))
  CK$h <- list(counts = as.list(stats::setNames(ct$lab, as.character(ct$x))), means_x1e3 = as.list(stats::setNames(ct$m, as.character(ct$x))))
}
if ("i" %in% only) {
  suppressPackageStartupMessages(library(patchwork))
  w <- rd("8i_donor_wide.tsv"); stopifnot(nrow(w) == 51, !anyNA(w$zero), !anyNA(w$minus2), !anyNA(w$plus2)); W <- SZ$i[1]; H <- SZ$i[2]
  ag <- rbind(data.table(donor = w$donor_code, x = w$zero * 1e3, y = w$minus2 * 1e3, readout = "minus2"),
              data.table(donor = w$donor_code, x = w$zero * 1e3, y = w$plus2 * 1e3, readout = "plus2"))
  pad <- function(v) { r <- range(v); r + c(-1, 1) * .08 * diff(r) }; limx <- pad(ag$x); limy <- pad(ag$y); lim9 <- range(c(limx, limy))
  EC <- c(minus2 = dirc[["Toward cone"]], plus2 = dirc[["Toward rod"]]); EL <- c(minus2 = "−2 edit", plus2 = "+2 edit")
  dens1 <- function(v, key, lim) { dd <- stats::density(v, from = lim[1], to = lim[2], n = 160); data.table(pos = dd$x, d = dd$y, grp = key) }
  dt <- dens1(w$zero * 1e3, "zero", limx); dr <- rbind(dens1(w$minus2 * 1e3, "minus2", limy), dens1(w$plus2 * 1e3, "plus2", limy)); dmax <- max(dt$d, dr$d)
  th <- base_theme + theme(axis.text = element_text(size = 5.0), axis.title = element_text(size = 5.4))
  p_main <- ggplot(ag, aes(x, y)) +
    geom_abline(slope = 1, intercept = 0, linetype = "22", colour = "#9A9A9A", linewidth = .3) +
    geom_hline(yintercept = 0, linewidth = .25, colour = "#C8C8C8") + geom_vline(xintercept = 0, linewidth = .25, colour = "#C8C8C8") +
    geom_point(aes(shape = readout, colour = readout), size = pt_mm(0.9), stroke = .35) +
    scale_shape_manual(values = c(minus2 = 16, plus2 = 1), breaks = names(EL), labels = EL, name = NULL) +
    scale_colour_manual(values = EC, breaks = names(EL), labels = EL, name = NULL) +
    scale_x_continuous(labels = function(z) mins(ticks(z))) + scale_y_continuous(labels = function(z) mins(ticks(z))) +
    coord_cartesian(xlim = limx, ylim = limy, expand = FALSE) +
    labs(x = "Zero edit (×10⁻³)", y = "−2 / +2 edit (×10⁻³)") + th +
    theme(legend.position = "bottom", legend.justification = "center", legend.text = element_text(size = 5.0), legend.key.size = unit(2.0, "mm"),
          legend.box.spacing = unit(0.4, "mm"), legend.margin = margin(0, 0, 0, 0), plot.margin = margin(0, 0, 0.6, 0.6, "mm"))
  p_top <- ggplot(dt, aes(pos, d)) + geom_ribbon(aes(ymin = 0, ymax = d), fill = blend_hex("#8C8C8C", 0.30), colour = NA) + geom_line(colour = "#8C8C8C", linewidth = .35) +
    scale_x_continuous(limits = limx, expand = c(0, 0)) + scale_y_continuous(limits = c(0, dmax * 1.05), expand = c(0, 0)) +
    theme_void(base_family = "Arial") + theme(plot.margin = margin(3.0, 0, 0, 0.6, "mm"))
  p_right <- ggplot(dr, aes(pos, d, group = grp)) + geom_ribbon(aes(ymin = 0, ymax = d, fill = grp), colour = NA) + geom_line(aes(colour = grp), linewidth = .35) +
    scale_fill_manual(values = c(minus2 = blend_hex(EC[["minus2"]], 0.30), plus2 = blend_hex(EC[["plus2"]], 0.30)), guide = "none") + scale_colour_manual(values = EC, guide = "none") +
    scale_x_continuous(limits = limy, expand = c(0, 0)) + scale_y_continuous(limits = c(0, dmax * 1.05), expand = c(0, 0)) + coord_flip() +
    theme_void(base_family = "Arial") + theme(plot.margin = margin(0, 0.6, 0.6, 0, "mm"))
  pj <- p_top + patchwork::plot_spacer() + p_main + p_right + patchwork::plot_layout(ncol = 2, widths = c(1, 0.20), heights = c(0.13, 1))
  save_r_panel(pj, "Fig8j", W, H, OUT,
               provenance = list(script = SCRIPT, panel = "panel j", stem = "Fig8j", size_mm = c(W, H)))
  wt8(data.table(donor_code = w$donor_code, zero_edit_x1e3 = w$zero * 1e3, minus2_edit_x1e3 = w$minus2 * 1e3, plus2_edit_x1e3 = w$plus2 * 1e3), "Fig8j_donor_points.tsv")
  CK$i <- list(n_donors = nrow(w), lim = lim9, axis_x = limx, axis_y = limy, highest_density = dmax)
}
if ("j" %in% only) {
  suppressPackageStartupMessages(library(ggrepel))
  rk <- rd("8j_rank.tsv"); hh <- rd("8j_highlights.tsv"); n <- nrow(rk); W <- SZ$j[1]; H <- SZ$j[2]
  stopifnot(n == 7963, nrow(hh) == 7, !anyNA(rk$m_x1e3), !anyNA(rk$frac_toward_cone), !anyNA(rk$n_donors), all(rk$rank == seq_len(n)), !is.unsorted(-rk$m_x1e3),
            all(rk$frac_toward_cone >= 0 & rk$frac_toward_cone <= 1), !anyDuplicated(rk$gene))
  ck <- merge(hh, rk, by = "gene", suffixes = c("", ".all"))                 # the highlight table repeats rows of the ranking
  stopifnot(nrow(ck) == 7, all(ck$rank == ck$rank.all), max(abs(ck$m_x1e3 - ck$m_x1e3.all)) < 1e-9, all(ck$n_donors == ck$n_donors.all),
            max(abs(ck$frac_toward_cone - ck$frac_toward_cone.all)) < 1e-9)
  NHEAD <- 3L; NTAIL <- 3L                                                   # named by rule: the first three and the last three of the ranking
  rk[, cls := "other"]; rk[rank <= NHEAD, cls := "head"]; rk[rank > n - NTAIL, cls := "tail"]; rk[gene %in% hh$gene, cls := "named"]
  rk[, k_toward := as.integer(round(frac_toward_cone * n_donors))]
  stopifnot(max(abs(rk$k_toward / rk$n_donors - rk$frac_toward_cone)) < 1e-6)       # the share is a count of donors over the donors
  nr <- rk[gene == "NR2E3"]; stopifnot(nrow(nr) == 1)
  rk[, lab := ""]
  rk[cls %in% c("head", "tail"), lab := gene]
  rk[cls == "named", lab := sprintf("%s (%s)", gene, formatC(rank, format = "d", big.mark = ","))]
  ssq <- scales::new_transform("signed_sqrt", transform = function(v) sign(v) * sqrt(abs(v)), inverse = function(v) sign(v) * v^2)
  yr <- range(rk$m_x1e3); YB <- c(-8, -4, -2, -1, -0.25, 0, 0.25, 1, 2, 4, 8); YB <- YB[YB >= yr[1] * 1.02 - 0.3 & YB <= yr[2] * 1.02 + 0.3]
  ty <- function(v) sign(v) * sqrt(abs(v)); tr <- diff(ty(yr))               # the axis in transformed units
  CONE <- dirc[["Toward cone"]]; ROD <- dirc[["Toward rod"]]; MID <- "#D8D8D8"
  SMAX <- max(abs(rk$m_x1e3)); SB <- c(0.5, 1, 2); SB <- SB[SB <= SMAX]
  lab_d <- copy(rk[lab != ""])
  # nudges: head and named genes above zero to the right and up, tail and named genes below zero to the left and down (transformed units on y)
  lab_d[, `:=`(nx = ifelse(m_x1e3 > 0, ifelse(cls == "head", 0.07, 0.11), -0.10) * n,
               ny = ifelse(m_x1e3 > 0, ifelse(cls == "head", 0.00, 0.16), ifelse(cls == "tail", 0.00, -0.10)) * tr,
               hj = ifelse(m_x1e3 > 0, 0, 1), face = ifelse(cls == "named", "bold.italic", "italic"), ink = ifelse(cls == "named", "#1F1F1F", "#6B6B6B"))]
  note <- sprintf("NR2E3: rank %d of %s (top %.1f %%);\ntoward cone in %d of %d donors", nr$rank, format(n, big.mark = ","), 100 * nr$rank / n, nr$k_toward, nr$n_donors)
  pk <- ggplot(rk[order(abs(m_x1e3))], aes(rank, m_x1e3)) +
    geom_hline(yintercept = 0, linetype = "22", colour = "#777777", linewidth = .3) +
    geom_point(aes(colour = frac_toward_cone, size = abs(m_x1e3)), shape = 16, stroke = 0) +
    geom_point(data = rk[cls == "named"], shape = 1, colour = "#1F1F1F", size = pt_mm(1.5), stroke = .3) +
    geom_text_repel(data = lab_d, aes(label = lab), nudge_x = lab_d$nx, nudge_y = lab_d$ny, hjust = lab_d$hj, fontface = lab_d$face, colour = lab_d$ink,
                    family = "Arial", size = 5.0 / .pt, direction = "y", segment.size = 0.15, segment.colour = "#8A8A8A", min.segment.length = 0,
                    box.padding = 0.12, point.padding = 0.25, force = 0.6, max.overlaps = Inf, max.iter = 30000, seed = 1221) +
    annotate("text", x = n, y = yr[2], label = note, hjust = 1, vjust = 1, size = 5.0 / .pt, family = "Arial", colour = "#1F1F1F", lineheight = 0.95) +
    scale_colour_gradient2(low = ROD, mid = MID, high = CONE, midpoint = 0.5, limits = c(0, 1), breaks = c(0, 0.5, 1), labels = c("0", "50", "100"),
                           name = "Donors shifting\ntoward cone (%)") +
    scale_size(range = c(pt_mm(0.22), pt_mm(1.7)), limits = c(0, SMAX), breaks = SB, name = "|Shift| (×10⁻³)") +
    scale_x_continuous(breaks = c(1, 2000, 4000, 6000, n), labels = c("1", "2,000", "4,000", "6,000", format(n, big.mark = ",")), expand = expansion(mult = c(.03, .04))) +
    scale_y_continuous(transform = ssq, breaks = YB, labels = function(v) mins(ticks(v)), expand = expansion(mult = c(.10, .05))) +
    guides(colour = guide_colourbar(order = 1, direction = "horizontal", title.position = "top", barwidth = unit(15, "mm"), barheight = unit(1.4, "mm")),
           size = guide_legend(order = 2, direction = "horizontal", title.position = "top", override.aes = list(colour = "#8A8A8A"))) +
    labs(x = "Gene rank, zeroed one by one in adult Rod cells", y = "Shift toward cone (×10⁻³)") + base_theme +
    theme(axis.text = element_text(size = 5.0), axis.title = element_text(size = 5.4), legend.position = "inside", legend.position.inside = c(0.02, 0.02),
          legend.justification.inside = c(0, 0), legend.box = "vertical", legend.box.just = "left", legend.spacing.y = unit(0.6, "mm"),
          legend.title = element_text(size = 5.0, lineheight = 0.95, face = "plain"), legend.text = element_text(size = 5.0), legend.key.size = unit(2.4, "mm"),
          legend.margin = margin(0.2, 0.4, 0.2, 0.4, "mm"), legend.background = element_blank())
  out <- rk[, .(gene, rank, shift_toward_cone_x1e3 = m_x1e3, donors = n_donors, donors_toward_cone = k_toward, share_toward_cone = frac_toward_cone, named = cls)]
  tmp <- file.path(src_path("Fig8"), ".Fig8k_waterfall_points.tsv.tmp"); fwrite(out, tmp, sep = "\t"); stopifnot(file.rename(tmp, file.path(src_path("Fig8"), "Fig8k_waterfall_points.tsv")))
  save_r_panel(pk, "Fig8k", W, H, OUT,
               provenance = list(script = SCRIPT, panel = "panel k", stem = "Fig8k", size_mm = c(W, H)))
  CK$j <- list(n_genes = n, nr2e3_rank = nr$rank, nr2e3_top_percent = 100 * nr$rank / n, nr2e3_donors_toward_cone = c(nr$k_toward, nr$n_donors), y_breaks = YB,
               head = rk[cls == "head"]$gene, tail = rk[cls == "tail"]$gene, named = hh$gene)
}

lg <- file.path(src_path("Fig8"), sprintf("Fig8_log_%s.json", paste(names(BLOCK)[BLOCK %in% only], collapse = ""))); dir.create(dirname(lg), showWarnings = FALSE, recursive = TRUE)
tf <- paste0(lg, ".tmp", Sys.getpid()); writeLines(toJSON(CK, auto_unbox = TRUE, pretty = TRUE, digits = NA), tf); stopifnot(file.rename(tf, lg))
cat("FIG8 g-k DONE:", paste(names(BLOCK)[BLOCK %in% only], collapse = " "), "\n")
