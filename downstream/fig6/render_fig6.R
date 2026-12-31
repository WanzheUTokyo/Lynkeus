#!/usr/bin/env Rscript
# Figure 6, panels a, b and d to i.
#   a  paired macula-periphery differences of the nine retinal major classes on the region axis, as a half circle of violins
#   b  leave-one-donor-out region readout of the paired donors
#   d  macula-periphery differential expression of bipolar cells, with the members of synapse organization
#   e  expression of the regional genes of bipolar cells along the ordering from periphery to macula
#   f  scaled expression of the gene groups along the same ordering
#   g  sterol synthesis genes of Mueller glia and programme scores in the periphery and the macula of paired donors
#   h  paired differences of synapse organization in the published bipolar types
#   i  macula-periphery differences of cholesterol genes in Mueller glia in every paired donor

HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(HERE, "..", "common", "lynkeus_common.R"))
suppressPackageStartupMessages({ library(patchwork) })
DAT <- rel_path("analyses/figure_inputs/Figure6/data"); OLD <- rel_path("analyses/figure_inputs/Figure6/base")
C8 <- rel_path("analyses/macula_periphery"); F6R <- rel_path("analyses/atlas_first_pass/fig6_region")
SRC <- src_path("Fig6"); dir.create(SRC, showWarnings = FALSE, recursive = TRUE); OUT <- NULL
PG <- c(a = "a", b = "b", c = "d", d = "e", e = "f", f = "g", g = "h", h = "i")
only <- names(PG)[vapply(unname(PG), want, TRUE)]
STEM <- stats::setNames(paste0("Fig6", PG), names(PG))
SCRIPT <- "fig6/render_fig6.R"
MID <- "#9A9A9A"; FS <- 5.2
PW <- list(); PH <- list()
for (k in names(PG)) { s <- panel_size(STEM[[k]]); PW[[k]] <- s[["W"]]; PH[[k]] <- s[["H"]] }
wt <- function(d, n) { tmp <- file.path(SRC, paste0(".", n, ".tmp")); fwrite(d, tmp, sep = "\t", na = "NA"); stopifnot(file.rename(tmp, file.path(SRC, n))) }
txt_w_mm <- function(s, pt, italic = FALSE, bold = FALSE) systemfonts::string_width(s, family = "Arial", italic = italic, weight = if (bold) "bold" else "normal", size = pt, res = 72) / 72 * 25.4
PROV <- list(); LOG <- list()
panel <- function(id, expr) tryCatch(expr, error = function(e) { cat(sprintf("PANEL %s FAILED: %s\n", id, conditionMessage(e))); LOG[[paste0("failed_", id)]] <<- conditionMessage(e) })
prov <- function(fn) list(script = SCRIPT, panel = fn)
mns <- function(s) gsub("-", "−", s, fixed = TRUE)                 # typographic minus
num_lab <- function(v) mns(sprintf("%g", round(v, 6)))
chk <- fromJSON(file.path(DAT, "prep_checks.json"))

ecn <- function(set, keys) stats::setNames(eye_col(set, keys), keys)          # named strict lookup (eye_col returns unnamed)
bln <- function(v, a) stats::setNames(blend_hex(v, a), names(v))                     # blend_hex drops names
rd_old <- function(n) fread(file.path(OLD, "data", n))
if ("a" %in% only) panel("a", {
  suppressPackageStartupMessages(library(ggbeeswarm))
  W <- PW[["a"]]; H <- PH[["a"]]
  classes <- c("Rod", "Cone", "BC", "AC", "HC", "RGC", "MG", "Astrocyte", "Microglia")
  nc <- length(classes)
  h <- rd_old("6a_donor_pairs.tsv"); hs <- rd_old("6a_summary.tsv")
  stopifnot(nrow(h) == 206, nrow(hs) == nc, setequal(h$majorclass, classes), !anyNA(h$effect), all(hs$ci_low <= hs$estimate & hs$estimate <= hs$ci_high))
  ck <- h[, .(n = .N, m = mean(effect)), by = majorclass][match(hs$majorclass, majorclass)]
  stopifnot(all(ck$n == hs$n_paired_donors), max(abs(ck$m - hs$estimate)) < 1e-9)          # the summary is the mean of the donor values drawn
  h[, k := match(majorclass, classes)]; hs[, k := match(majorclass, classes)]; setorder(hs, k)
  hv <- h[majorclass %in% hs[n_paired_donors >= 5]$majorclass]; cat("6a paired donors per class:", paste(hs$majorclass, hs$n_paired_donors, collapse = ", "), "| violins:", uniqueN(hv$majorclass), "\n")
  cols <- ecn("broad19", classes); DARK <- stats::setNames(blend_hex(unname(cols), 0.72, bg = "#111111"), classes)      # names: class colour darkened toward ink, as in panels 1b and 1c
  RL <- c(-2.75, 4.9); stopifnot(min(h$effect) > RL[1] + 0.2, max(h$effect) < RL[2] - 0.9)                 # the number of a class stands between the end of its violin and the outer arc
  XL <- c(0.4, nc + 0.6); th_deg <- -90 + 180 * (seq_len(nc) - XL[1]) / diff(XL)             # direction of each class, degrees clockwise from the top
  ar <- 90 - th_deg; hs[, `:=`(ang = ifelse(th_deg < 0, ar - 180, ar), hj = ifelse(th_deg < 0, 1, 0), tang = -th_deg, lab = unname(eye_labels("broad19")[majorclass]))]
  hs[, num := mns(sprintf("%.2f", estimate))]; hs[, ntop := h[, max(effect), by = k][order(k)]$V1]
  hs[, nr := pmin(ntop + 0.42, RL[2] - 0.28)]                                                # where the number of a class stands along its direction
  for (g in c(2, 4)) hs[abs(nr - g) < 0.27, nr := g + 0.27]                                  # a number does not stand on a grid arc: it moves outward, past the arc
  stopifnot(all(hs$nr <= RL[2] - 0.2), all(hs$nr >= hs$ntop + 0.2), all(vapply(c(2, 4), function(g) all(abs(hs$nr - g) >= 0.27 - 1e-9), TRUE)))
  K1 <- "Paired donor"; K2 <- "Mean, 95% CI"
  key_ci <- function(data, params, size) grid::grobTree(grid::segmentsGrob(0.5, 0.08, 0.5, 0.92, gp = grid::gpar(col = "#202020", lwd = 0.5 * .pt)), ggplot2::draw_key_point(data, params, size))
  pa <- ggplot() +
    geom_hline(yintercept = 0, linewidth = .3, colour = "#727272", linetype = "22") +
    geom_violin(data = hv, aes(x = k, y = effect, group = k, fill = majorclass, colour = majorclass), width = 0.78, scale = "width", linewidth = .3, trim = TRUE) +
    ggbeeswarm::geom_quasirandom(data = h, aes(x = k, y = effect, group = k, shape = K1), width = 0.14, size = pt_mm(0.5), stroke = 0, colour = blend_hex("#333333", .70)) +
    geom_linerange(data = hs, aes(x = k, ymin = ci_low, ymax = ci_high), colour = "#202020", linewidth = .5) +
    geom_point(data = hs, aes(x = k, y = estimate, shape = K2), fill = "#FFFFFF", colour = "#202020", size = pt_mm(1.25), stroke = .35, key_glyph = key_ci) +
    geom_text(data = hs, aes(x = k, y = nr, label = num, angle = tang), family = "Arial", size = 5 / .pt, colour = "#222222") +
    geom_text(data = hs, aes(x = k, y = RL[2] + 0.30, label = lab, angle = ang, hjust = hj), colour = unname(DARK[hs$majorclass]), family = "Arial", fontface = "bold", size = 5.0 / .pt) +
    scale_fill_manual(values = bln(cols, .38), guide = "none") + scale_colour_manual(values = cols, guide = "none") +
    scale_shape_manual(values = stats::setNames(c(16, 21), c(K1, K2)), breaks = c(K1, K2), name = NULL) +
    scale_x_continuous(limits = XL, breaks = NULL, expand = c(0, 0)) +
    scale_y_continuous(limits = RL, breaks = c(-2, 0, 2, 4), labels = num_lab, expand = c(0, 0), oob = scales::oob_keep) +      # the class names stand beyond the outer arc
    coord_radial(start = -pi / 2, end = pi / 2, inner.radius = 0.12, r.axis.inside = TRUE, rotate.angle = FALSE, clip = "off") +
    labs(caption = "Macula − periphery (standardized region readout); number: mean of the paired donors") +
    theme_eye() +
    theme(axis.title = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.text.y = element_text(size = 5.0, colour = "#292929"),
          axis.line = element_line(linewidth = .3, colour = "#333333"), panel.grid.major.y = element_line(linewidth = .25, colour = "#E3E6EA"), panel.grid.major.x = element_blank(),
          legend.position = "inside", legend.position.inside = c(1, 1), legend.justification = c(1, 1), legend.text = element_text(size = 5.0, colour = INK), legend.key.height = unit(2.5, "mm"),
          legend.key.width = unit(2.6, "mm"), legend.key.spacing.y = unit(0.2, "mm"), legend.margin = margin(0, 0, 0, 0, "mm"), legend.background = element_blank(), legend.key = element_blank(),
          plot.caption = element_text(size = 5.2, colour = "#111111", hjust = 0.5, margin = margin(t = 0.6, unit = "mm")), plot.margin = margin(3.0, 0.8, 0.6, 0.8, "mm"))      # coord_radial keeps a rim around the half circle, where the class names stand
  wt(h[order(k, effect), .(class = unname(eye_labels("broad19")[majorclass]), majorclass, donor_code, effect)], "Fig6a_donor_values.tsv")
  wt(hs[, .(class = lab, majorclass, paired_donors = n_paired_donors, estimate, ci_low, ci_high, printed_number = sprintf("%.2f", estimate), number_stands_at = nr, violin = n_paired_donors >= 5)], "Fig6a_rows.tsv")
  PROV$a <- prov("panel a")
  save_r_panel(pa, STEM[["a"]], W, H, OUT, provenance = PROV$a)
  LOG$a <- list(classes = classes, paired_donors = hs$n_paired_donors, radial_limits = RL)
})

if ("b" %in% only) panel("b", {
  W <- PW[["b"]]; H <- PH[["b"]]
  Db <- fread(file.path(DAT, "6b_donors.tsv")); rs <- fromJSON(file.path(F6R, "fig6_region_summary.json"))
  n_above <- sum(Db$macula > Db$periphery)
  stopifnot(nrow(Db) == 28, uniqueN(Db$donor_code) == 28, n_above == chk$b$n_above, n_above == round(rs$frac_lodo_macula_gt_periphery_donor * 28), n_above == 26)
  P_W <- rs$lodo_wilcoxon_p_unique_donor
  MAC <- unname(eye_col("region", "macula")); PER <- unname(eye_col("region", "periphery")); PT <- "#4D4D4D"
  allv <- c(Db$periphery, Db$macula)
  lim <- c(floor((min(allv) - 0.02) * 50) / 50, ceiling((max(allv) + 0.02) * 50) / 50)      # one range for both axes
  brk <- seq(ceiling(lim[1] * 10) / 10, floor(lim[2] * 10) / 10, by = 0.1)
  dens_1d <- function(vv, rng_v) {
    dd <- stats::density(vv, from = rng_v[1], to = rng_v[2], n = 120)
    data.frame(pos = c(rng_v[1], dd$x, rng_v[2]), dens = c(0, dd$y / max(dd$y), 0))
  }
  dt_top <- dens_1d(Db$periphery, lim); dt_rt <- dens_1d(Db$macula, lim)
  p_top <- ggplot(dt_top, aes(x = pos, y = dens)) +
    geom_ribbon(aes(ymin = 0, ymax = dens), fill = blend_hex(PER, 0.30), colour = NA) + geom_line(colour = PER, linewidth = 0.42) +
    scale_x_continuous(limits = lim, expand = c(0.02, 0.02)) + scale_y_continuous(limits = c(0, 1.08), expand = c(0, 0)) +
    theme_void(base_family = "Arial") + theme(plot.margin = margin(3.0, 0.2, 0, 0.6, "mm"))
  p_rt <- ggplot(dt_rt, aes(x = pos, y = dens)) +
    geom_ribbon(aes(ymin = 0, ymax = dens), fill = blend_hex(MAC, 0.30), colour = NA) + geom_line(colour = MAC, linewidth = 0.42) +
    scale_x_continuous(limits = lim, expand = c(0.02, 0.02)) + scale_y_continuous(limits = c(0, 1.08), expand = c(0, 0)) +
    coord_flip() + theme_void(base_family = "Arial") + theme(plot.margin = margin(0.2, 0.6, 2.0, 0, "mm"))
  ANN <- data.frame(x = lim[2], y = lim[1], lab = sprintf("%d of %d donors\nabove the diagonal\nWilcoxon P = %s", n_above, nrow(Db), fmt_sci_q(P_W)))
  p_main <- ggplot(Db, aes(x = periphery, y = macula)) +
    geom_abline(slope = 1, intercept = 0, linetype = "22", colour = MID, linewidth = 0.30) +
    geom_point(shape = 21, fill = PT, colour = "#FFFFFF", size = 1.45, stroke = 0.22) +
    geom_text(data = ANN, aes(x = x, y = y, label = lab), inherit.aes = FALSE, hjust = 1, vjust = 0, family = "Arial", size = 5.0 / .pt,
              colour = INK, lineheight = 0.95) +
    scale_x_continuous(limits = lim, breaks = brk, labels = num_lab, expand = c(0.02, 0.02)) +
    scale_y_continuous(limits = lim, breaks = brk, labels = num_lab, expand = c(0.02, 0.02)) +
    labs(x = "Region readout, periphery", y = "Region readout, macula") +     # pass 2: spelling as panel a ("region readout")
    theme_eye() + theme(axis.text = element_text(size = 5.2), axis.title = element_text(size = 5.6), plot.margin = margin(0.2, 0.2, 0.6, 0.6, "mm"))
  g0 <- patchwork::patchworkGrob(patchwork::wrap_plots(p_top, patchwork::plot_spacer(), p_main, p_rt, ncol = 2, widths = c(5.6, 0.62), heights = c(0.62, 5.6)))
  free_mm <- function(u, total, hor) total - sum(vapply(seq_along(u), function(i) if (identical(grid::unitType(u[i]), "null")) 0 else if (hor) convertWidth(u[i], "mm", valueOnly = TRUE) else convertHeight(u[i], "mm", valueOnly = TRUE), 0))
  SIDE <- floor(min(free_mm(g0$widths, W, TRUE), free_mm(g0$heights, H, FALSE)) * 5.6 / 6.22 * 10) / 10 - 0.2
  pb <- patchwork::wrap_plots(p_top, patchwork::plot_spacer(), p_main, p_rt, ncol = 2, widths = unit(c(SIDE, SIDE * 0.62 / 5.6), "mm"), heights = unit(c(SIDE * 0.62 / 5.6, SIDE), "mm")) &
    theme(plot.background = element_rect(fill = "#FFFFFF", colour = NA))
  below <- Db[macula <= periphery]
  PROV$b <- prov("panel b")
  save_r_panel(pb, STEM[["b"]], W, H, OUT, legend_boxes_mm = list(), provenance = PROV$b)
  LOG$b <- list(n_above = n_above, p = P_W, lim = lim)
})

if ("c" %in% only) panel("c", {
  suppressPackageStartupMessages(library(ggrepel))
  W <- PW[["c"]]; H <- PH[["c"]]
  de <- fread(file.path(OLD, "data/6c_volcano.tsv"))
  tf <- function(v) tolower(as.character(v)) %in% c("true", "1")
  de[, `:=`(sig = tf(display_significant), fgn = tf(foreign), lab = tf(display_label), y = minus_log10_p)]
  n_up <- de[sig == TRUE & logFC > 0, .N]; n_dn <- de[sig == TRUE & logFC < 0, .N]
  stopifnot(nrow(de) == 14916, de[sig == TRUE, .N] == 5740, n_up == 2630, n_dn == 3110, de[lab == TRUE, .N] == 16, !any(de[lab == TRUE]$fgn))
  en <- jsonlite::read_json(file.path(SRC, "Fig6d_enrichment.json")); mm <- fread(file.path(SRC, "Fig6d_synapse_members.tsv")); casc <- fread(file.path(C8, "c8_6d_cascade_genes.tsv"))
  e1 <- en$primary_all_tested_genes; e2 <- en$sensitivity_without_neighbouring_type_genes
  stopifnot(nrow(mm) == e1$set_members_in_the_ranking, all(mm$gene %in% de$gene), sum(!mm$neighbouring_type_enriched) == e2$set_members_in_the_ranking, e1$genes_ranked == nrow(de), e2$genes_ranked == de[fgn == FALSE, .N],
            max(abs(mm$logFC - de$logFC[match(mm$gene, de$gene)])) < 1e-9, identical(mm$neighbouring_type_enriched, de$fgn[match(mm$gene, de$gene)]), nrow(casc) == 900, all(casc$gene %in% de[sig == TRUE]$gene))
  de[, top := gene %in% casc$gene]; cut_fc <- min(abs(de[top == TRUE]$logFC)); mm[, y := de$y[match(gene, de$gene)]]
  stopifnot(de[sig == TRUE & abs(logFC) >= cut_fc, .N] == 900, de[top == TRUE & logFC > 0, .N] == 238, de[top == TRUE & logFC < 0, .N] == 662)      # the 900 are the significant genes at or beyond one |log2 FC|: a box holds them exactly
  stopifnot(max(de[sig == FALSE]$y) < min(de[sig == TRUE]$y)); y_thr <- (max(de[sig == FALSE]$y) + min(de[sig == TRUE]$y)) / 2                        # FDR 0.05 on the P axis
  UPC <- unname(eye_col("direction", "up")); DNC <- unname(eye_col("direction", "down")); NSC <- unname(eye_col("direction", "ns"))
  SETC <- "#E69F00"; SETT <- "#8A5A00"; SET2 <- "#8E8E8E"; SET2T <- "#555555"; THRC <- "#B5483A"
  L <- de[lab == TRUE][order(-y)]; LL <- L[logFC < 0]; LR <- L[logFC >= 0]
  XCL <- min(de$logFC) - 0.25; XCR <- max(de$logFC) + 0.25                   # the two label columns start outside the cloud
  y_top <- max(de$y); ymax <- y_top * 1.17; yb <- 0.26 * ymax                # head room for the names of the boxes and of the regions; a band under y = 0 for the two bar codes
  R1 <- -c(0.035, 0.125) * ymax; R2 <- -c(0.155, 0.245) * ymax               # the two rows of the band
  up <- de[sig == TRUE & logFC > 0]; dn <- de[sig == TRUE & logFC < 0]; tu <- de[top == TRUE & logFC > 0]; td <- de[top == TRUE & logFC < 0]
  BL <- c(sprintf("Synapse organization\n(%d genes)", nrow(mm)), sprintf("Without neighbouring-\ntype genes (%d)", sum(!mm$neighbouring_type_enriched)))
  BR <- c(sprintf("ES %.2f\nP = %s", e1$ES, fmt_sci_q(e1$pval)), sprintf("ES %.2f\nP = %s", e2$ES, fmt_sci_q(e2$pval)))
  TOP_MM <- 3.0; RIGHT_MM <- 0.4
  mk <- function(xl) {
    ggplot() +
      annotate("rect", xmin = min(up$logFC), xmax = max(up$logFC), ymin = y_thr, ymax = y_top, fill = blend_hex(UPC, 0.13)) +
      annotate("rect", xmin = min(dn$logFC), xmax = max(dn$logFC), ymin = y_thr, ymax = y_top, fill = blend_hex(DNC, 0.13)) +
      geom_vline(xintercept = 0, linewidth = 0.25, colour = "#999999", linetype = "13") + geom_hline(yintercept = 0, linewidth = 0.25, colour = "#999999") +
      geom_hline(yintercept = y_thr, linewidth = 0.3, colour = THRC, linetype = "13") +
      geom_point(data = de[sig == FALSE], aes(logFC, y), colour = NSC, size = pt_mm(0.38), stroke = 0, shape = 16) +
      geom_point(data = de[sig == TRUE & fgn == FALSE & logFC > 0], aes(logFC, y), colour = blend_hex(UPC, 0.7), size = pt_mm(0.40), stroke = 0, shape = 16) +
      geom_point(data = de[sig == TRUE & fgn == FALSE & logFC < 0], aes(logFC, y), colour = blend_hex(DNC, 0.7), size = pt_mm(0.40), stroke = 0, shape = 16) +
      geom_point(data = de[sig == TRUE & fgn == TRUE & logFC > 0], aes(logFC, y), colour = blend_hex(UPC, 0.55), shape = 1, size = 0.55, stroke = 0.19) +
      geom_point(data = de[sig == TRUE & fgn == TRUE & logFC < 0], aes(logFC, y), colour = blend_hex(DNC, 0.55), shape = 1, size = 0.55, stroke = 0.19) +
      geom_point(data = mm, aes(logFC, y), shape = 21, fill = SETC, colour = "#4A3200", size = 0.55, stroke = 0.18) +
      geom_point(data = LR, aes(logFC, y), colour = UPC, shape = 1, size = 1.0, stroke = 0.30) +
      geom_point(data = LL, aes(logFC, y), colour = DNC, shape = 1, size = 1.0, stroke = 0.30) +
      annotate("rect", xmin = min(tu$logFC), xmax = max(tu$logFC), ymin = y_thr, ymax = y_top, fill = NA, colour = "#222222", linetype = "13", linewidth = 0.3) +
      annotate("rect", xmin = min(td$logFC), xmax = max(td$logFC), ymin = y_thr, ymax = y_top, fill = NA, colour = "#222222", linetype = "13", linewidth = 0.3) +
      geom_text_repel(data = LL, aes(logFC, y, label = gene), colour = DNC, fontface = "italic", family = "Arial", size = 5.0 / .pt, nudge_x = XCL - LL$logFC, direction = "y",
                      hjust = 1, segment.size = 0.13, segment.colour = "#AAAAAA", min.segment.length = 0, box.padding = 0.10, point.padding = 0.2, force = 0.5,
                      max.overlaps = Inf, max.iter = 20000, seed = 1218, xlim = c(NA, XCL), ylim = c(0.03 * ymax, y_top)) +
      geom_text_repel(data = LR, aes(logFC, y, label = gene), colour = UPC, fontface = "italic", family = "Arial", size = 5.0 / .pt, nudge_x = XCR - LR$logFC, direction = "y",
                      hjust = 0, segment.size = 0.13, segment.colour = "#AAAAAA", min.segment.length = 0, box.padding = 0.10, point.padding = 0.2, force = 0.5,
                      max.overlaps = Inf, max.iter = 20000, seed = 1218, xlim = c(XCR, NA), ylim = c(0.03 * ymax, y_top)) +
      annotate("text", x = (min(dn$logFC) + max(dn$logFC)) / 2, y = y_top + 0.078 * ymax, label = sprintf("Periphery-high (%s)", format(n_dn, big.mark = ",")), family = "Arial", size = 5.2 / .pt, colour = DNC, vjust = 0) +
      annotate("text", x = (min(up$logFC) + max(up$logFC)) / 2, y = y_top + 0.078 * ymax, label = sprintf("Macula-high (%s)", format(n_up, big.mark = ",")), family = "Arial", size = 5.2 / .pt, colour = UPC, vjust = 0) +
      annotate("text", x = (min(td$logFC) + max(td$logFC)) / 2, y = y_top + 0.012 * ymax, label = sprintf("Top 900: %d", nrow(td)), family = "Arial", size = 5.0 / .pt, colour = "#222222", hjust = 0.5, vjust = 0) +      # on the upper edge of its box
      annotate("text", x = (min(tu$logFC) + max(tu$logFC)) / 2, y = y_top + 0.012 * ymax, label = sprintf("Top 900: %d", nrow(tu)), family = "Arial", size = 5.0 / .pt, colour = "#222222", hjust = 0.5, vjust = 0) +
      geom_linerange(data = mm, aes(x = logFC, ymin = R1[2], ymax = R1[1]), colour = SETC, linewidth = 0.13) +
      geom_linerange(data = mm[neighbouring_type_enriched == FALSE], aes(x = logFC, ymin = R2[2], ymax = R2[1]), colour = SET2, linewidth = 0.13) +
      annotate("text", x = xl[1] + 0.012 * diff(xl), y = c(mean(R1), mean(R2)), label = BL, family = "Arial", size = 5.0 / .pt, colour = c(SETT, SET2T), hjust = 0, vjust = 0.5, lineheight = 0.9) +
      annotate("text", x = xl[2] - 0.012 * diff(xl), y = c(mean(R1), mean(R2)), label = BR, family = "Arial", size = 5.0 / .pt, colour = c(SETT, SET2T), hjust = 1, vjust = 0.5, lineheight = 0.9) +
      scale_x_continuous(limits = xl, breaks = seq(-4, 4, 2), labels = function(v) mns(format(v, trim = TRUE)), expand = c(0, 0)) +
      scale_y_continuous(limits = c(-yb, ymax), breaks = seq(0, 15, 5), expand = c(0, 0), sec.axis = dup_axis(breaks = y_thr, labels = "FDR\n0.05", name = NULL)) +
      guides(x = guide_axis(cap = "both")) +                                 # the axis line ends at the outer breaks; the name columns stand beyond them
      labs(x = "log2 FC   periphery ←   →   macula", y = "−log10 P (edgeR QL F)") +
      theme_eye() +
      theme(axis.text = element_text(size = 5.2), axis.title = element_text(size = 5.6), legend.position = "none", axis.line.y.right = element_blank(),
            axis.ticks.y.right = element_line(linewidth = 0.25, colour = THRC), axis.text.y.right = element_text(size = 5.0, colour = THRC, lineheight = 0.9, hjust = 0, margin = margin(l = 0.5, unit = "mm")),
            plot.margin = margin(TOP_MM, RIGHT_MM, 0.6, 0.6, "mm"))
  }
  pm <- facet_mm(mk(c(-6, 6)), W, H)                                         # width and height of the plotting area, mm
  aL <- (max(txt_w_mm(LL$gene, 5.0, italic = TRUE)) + 1.0) / pm[1]; aR <- (max(txt_w_mm(LR$gene, 5.0, italic = TRUE)) + 1.0) / pm[1]
  S <- (XCR - XCL) / (1 - aL - aR); xl <- c(XCL - aL * S, XCR + aR * S); upm <- diff(xl) / pm[1]                                                         # data units per mm
  wl <- max(txt_w_mm(unlist(strsplit(BL, "\n", fixed = TRUE)), 5.0)); wr <- max(txt_w_mm(unlist(strsplit(BR, "\n", fixed = TRUE)), 5.0))
  cat(sprintf("6d: plotting area %.1f x %.1f mm; x from %.2f to %.2f; members' log2 FC from %.2f to %.2f; free for the row names: %.1f mm (needs %.1f), for ES / P: %.1f mm (needs %.1f)\n", pm[1], pm[2], xl[1], xl[2],
              min(mm$logFC), max(mm$logFC), (min(mm$logFC) - xl[1]) / upm, wl + 1.6, (xl[2] - max(mm$logFC)) / upm, wr + 1.6))
  stopifnot((min(mm$logFC) - xl[1]) / upm > wl + 1.6, (xl[2] - max(mm$logFC)) / upm > wr + 1.6)                                                          # the names of the rows and their numbers stand clear of the bar codes
  pc <- mk(xl)
  wt(L[, .(gene, logFC, minus_log10_p, side = ifelse(logFC < 0, "periphery-high", "macula-high"))], "Fig6d_labelled_genes.tsv")
  wt(data.table(row = c("all tested genes", "without the genes enriched in a neighbouring type"), genes_ranked = c(e1$genes_ranked, e2$genes_ranked), set_members = c(e1$set_members_in_the_ranking, e2$set_members_in_the_ranking),
                ES = c(e1$ES, e2$ES), NES = c(e1$NES, e2$NES), P = c(e1$pval, e2$pval), printed_ES = sprintf("%.2f", c(e1$ES, e2$ES)), printed_P = fmt_sci_q(c(e1$pval, e2$pval))), "Fig6d_barcode_rows.tsv")
  PROV$c <- prov("panel d")
  save_r_panel(pc, STEM[["c"]], W, H, OUT, legend_boxes_mm = list(), provenance = PROV$c)
  LOG$c <- list(n_up = n_up, n_dn = n_dn, labels = L$gene, top900 = c(up = nrow(tu), down = nrow(td)), ES = c(e1$ES, e2$ES), P = c(e1$pval, e2$pval))
})

if ("d" %in% only) panel("d", {
  suppressPackageStartupMessages({ library(ComplexHeatmap); library(circlize) })
  W <- PW[["d"]]; H <- PH[["d"]]
  z <- rd_old("6d_cascade.tsv"); ax <- rd_old("6d_bin_axis.tsv")
  setorder(z, display_order)
  smz <- as.matrix(z[, sprintf("z_bin%02d", 1:40), with = FALSE]); rownames(smz) <- z$gene
  dirn <- factor(z$direction, levels = c("macula-high", "periphery-high"))
  at <- which(z$label)
  RCOL <- ecn("region", c("macula", "periphery"))
  cp <- as.matrix(ax[, .(macula = frac_macula, periphery = frac_periphery)])
  stopifnot(nrow(smz) == 900, ncol(smz) == 40)
  wt(data.table(row_from_top = seq_len(nrow(z)), gene = z$gene, direction = z$direction, name_printed = as.logical(z$label), z[, sprintf("z_bin%02d", 1:40), with = FALSE]), "Fig6e_matrix.tsv")
  wt(ax[, .(bin = seq_len(.N), mean_score, cells = n_cells, frac_macula, frac_periphery, dominant_region)], "Fig6e_bins.tsv")
  VIR <- viridisLite::viridis(9)
  ta <- HeatmapAnnotation(`Expression score` = anno_simple(ax$mean_score, col = colorRamp2(range(ax$mean_score), unname(RCOL[c("periphery", "macula")]))),
    Composition = anno_barplot(cp, gp = gpar(fill = RCOL[colnames(cp)], col = NA), height = unit(5, "mm"), bar_width = 1, border = FALSE,
                               axis_param = list(side = "left", at = c(0, .5, 1), labels = c("0", "0.5", "1"), gp = gpar(fontsize = 5))),
    `Dominant region` = ax$dominant_region, col = list(`Dominant region` = RCOL), annotation_name_gp = gpar(fontsize = 5.3), annotation_name_side = "right",
    simple_anno_size = unit(1.8, "mm"), gap = unit(.4, "mm"),
    annotation_legend_param = list(`Dominant region` = list(title_gp = gpar(fontsize = 5.5), labels_gp = gpar(fontsize = 5.2), nrow = 1, at = c("macula", "periphery"), labels = c("Macula", "Periphery"),
                                                            title_position = "lefttop", grid_height = unit(2.4, "mm"), grid_width = unit(2.4, "mm"))))
  ra <- rowAnnotation(g = anno_mark(at = at, labels = rownames(smz)[at], labels_gp = gpar(fontsize = 5.0, fontface = "italic"), link_gp = gpar(lwd = 0.6, col = "#333333"),
                                    link_width = unit(3, "mm"), padding = unit(.4, "mm")))
  ht <- Heatmap(smz, cluster_rows = FALSE, cluster_columns = FALSE, row_split = dirn, row_title = c("Macula-high", "Periphery-high"), show_row_names = FALSE, show_column_names = FALSE,
                top_annotation = ta, right_annotation = ra, col = colorRamp2(seq(-1.5, 2.5, length.out = length(VIR)), VIR),
                name = "Scaled expression", column_title = "Periphery-to-macula ordering of BC cells (40 equal-cell bins)", column_title_side = "bottom",
                column_title_gp = gpar(fontsize = 5.6), row_title_gp = gpar(fontsize = 5.6), use_raster = FALSE,
                heatmap_legend_param = list(at = c(-1.5, 0, 1, 2.5), labels = c("≤−1.5", "0", "1", "≥2.5"), title_gp = gpar(fontsize = 5.5),
                                            labels_gp = gpar(fontsize = 5.2), direction = "horizontal", legend_width = unit(16, "mm"),
                                            grid_height = unit(2.0, "mm"), title_position = "lefttop"))
  try(ht_opt(legend_gap = unit(c(4, 7), "mm")), silent = TRUE)                    # vertical, horizontal gap between the two legends
  draw_d <- function() draw(ht, merge_legend = TRUE, heatmap_legend_side = "bottom", annotation_legend_side = "bottom", padding = unit(c(1, 2, 3.4, 1), "mm"))
  PROV$d <- prov("panel e")
  save_r_panel(draw_d, STEM[["d"]], W, H, OUT, legend_boxes_mm = list(), provenance = PROV$d)
  LOG$d <- list(genes = nrow(smz), labels = length(at))
})

if ("e" %in% only) panel("e", {
  W <- PW[["e"]]; H <- PH[["e"]]
  cu <- fread(file.path(DAT, "6e_curves.tsv"))
  summ <- fromJSON(file.path(C8, "c8_6d_summary.json")); axb <- fread(file.path(C8, "c8_6d_bin_axis_expr.tsv"))
  XB <- min(axb$bin[axb$frac_macula >= 0.5])
  stopifnot(nrow(cu) == 80, XB == summ$orderings$expr$crossover_bin, XB == chk$e$crossover_bin, XB == 7)
  DIRS <- c("macula-high", "periphery-high")
  ng <- cu[, .(n = n_genes[1]), by = direction]; ng <- stats::setNames(ng$n, ng$direction); stopifnot(sum(ng) == 900)
  LAB <- stats::setNames(sprintf(c("Macula-high genes (%d)", "Periphery-high genes (%d)"), ng[DIRS]), DIRS)
  COLS <- stats::setNames(unname(eye_col("region", c("macula", "periphery"))), DIRS)
  TINT <- stats::setNames(blend_hex(COLS, 0.22), DIRS)
  MIXT <- blend_hex(TINT[["macula-high"]], 0.5, bg = TINT[["periphery-high"]])               # where the two bands overlap (premixed)
  qa <- cu[direction == "macula-high"][order(bin)]; qb <- cu[direction == "periphery-high"][order(bin)]
  OV <- data.table(bin = qa$bin, lo = pmax(qa$q25, qb$q25)); OV[, hi := pmax(lo, pmin(qa$q75, qb$q75))]
  cu[, direction := factor(direction, levels = DIRS)]
  yl <- c(min(cu$q25) - 0.12, max(cu$q75) + 0.12)
  ybrk <- seq(ceiling(yl[1]), floor(yl[2]), by = 1)
  XLAB <- sprintf("First bin with ≥ 50 %%\nmacular cells (bin %d)", XB)
  pe <- ggplot(cu, aes(x = bin, y = mean, colour = direction, group = direction)) +
    geom_ribbon(aes(ymin = q25, ymax = q75, fill = direction), colour = NA, show.legend = FALSE) +
    geom_ribbon(data = OV, aes(x = bin, ymin = lo, ymax = hi), inherit.aes = FALSE, fill = MIXT, colour = NA) +
    geom_hline(yintercept = 0, linetype = "22", colour = MID, linewidth = 0.26) +
    geom_vline(data = data.table(x = XB, k = XLAB), aes(xintercept = x, linetype = k), colour = "#6E6E6E", linewidth = 0.30) +
    geom_line(linewidth = 0.55) +
    geom_point(size = 0.7, stroke = 0) +
    scale_colour_manual(values = COLS, labels = LAB, name = "Line, mean; band, interquartile\nrange over genes") +
    scale_fill_manual(values = TINT, guide = "none") +
    scale_linetype_manual(values = stats::setNames("22", XLAB), name = NULL) +
    scale_x_continuous(breaks = c(1, 10, 20, 30, 40), limits = c(0.5, 40.5), expand = c(0, 0)) +
    scale_y_continuous(limits = yl, breaks = ybrk, labels = num_lab, expand = c(0, 0)) +
    labs(x = "Periphery-to-macula ordering of BC cells (40 equal-cell bins)", y = "Scaled expression (z)") +
    guides(colour = guide_legend(order = 1, ncol = 1, override.aes = list(linewidth = 0.55, size = 0.9)), linetype = guide_legend(order = 2)) +
    theme_eye() +
    theme(legend.position = "right", legend.justification = c(0, 0.5), legend.title.position = "top", legend.box.just = "left",
          legend.title = element_text(size = 5.0, face = "plain", colour = INK, lineheight = 0.95), legend.text = element_text(size = 5.0, colour = INK, lineheight = 0.95),
          legend.key.height = unit(2.5, "mm"), legend.key.width = unit(3.2, "mm"), legend.spacing.y = unit(0.8, "mm"),
          legend.margin = margin(0, 0, 0, 0, "mm"), legend.box.spacing = unit(1.4, "mm"), legend.background = element_blank(), legend.key = element_blank(),
          axis.text = element_text(size = 5.2), axis.title = element_text(size = 5.6), plot.margin = margin(3.2, 0.8, 0.6, 0.8, "mm"))
  ce <- chk$e
  PROV$e <- prov("panel f")
  save_r_panel(pe, STEM[["e"]], W, H, OUT, provenance = PROV$e)
  LOG$e <- list(crossover = XB, n_genes = as.list(ng), ylim = yl)
})

f_data <- function() {                                                      # the 16 rows of 6f_rows.tsv: four with donor points (panel g of the page), twelve bipolar types (panel h)
  R6 <- fread(file.path(DAT, "6f_rows.tsv")); P6 <- fread(file.path(DAT, "6f_points_drawn.tsv"))
  stopifnot(nrow(R6) == 16, chk$f$rows == 16, setequal(unique(P6$key), R6[points == TRUE]$key))
  for (k in unique(P6$key)) stopifnot(abs(mean(P6[key == k]$delta) - R6[key == k]$estimate) < 1e-9, sum(P6$key == k) == R6[key == k]$n)
  R6[, sig := p < 0.05]; R6[, ptxt := sprintf("%s = %s", p_kind, fmt_sci_q(p))]
  SUMR <- R6[points == TRUE]; BT <- R6[points == FALSE]
  stopifnot(nrow(SUMR) == 4, all(SUMR$sig), nrow(BT) == 12, all(BT$estimate > 0), all(BT$cls == "BC"), all(BT$p_kind == "q"), sum(BT$sig) == 11)
  list(R6 = R6, P6 = P6, SUMR = SUMR, BT = BT)
}

if ("f" %in% only) panel("f", {
  suppressPackageStartupMessages({ library(ggtext); library(ggsignif) })
  W <- PW[["f"]]; H <- PH[["f"]]
  FD <- f_data(); SUMR <- FD$SUMR; P6 <- FD$P6
  c9 <- fread(rel_path("analyses/bipolar_synapse_scores/c9_donor_region_scores.tsv"), colClasses = list(character = "donor_id"))
  s5 <- fread(file.path(F6R, "fig6f_mg_sterol_and_efflux_paired_trainval.tsv")); e5 <- fread(rel_path("evaluation/external_cohorts/one_shot_evaluation/test3_gse203499_mg_sterol_paired.tsv"), colClasses = list(character = "donor_id"))
  wide9 <- function(g, p) { d <- dcast(c9[group_id == g & program_id == p & region %in% c("macula", "periphery")], donor_id ~ region, value.var = "score"); d[!is.na(macula) & !is.na(periphery), .(donor = donor_id, macula, periphery)] }
  VAL <- list(MG5_atlas = s5[, .(donor = as.character(donor_code), macula = synth5_macula, periphery = synth5_periphery)], MG5_GSE203499 = e5[, .(donor = donor_id, macula = synth5_mac, periphery = synth5_per)],
              MGprog_atlas = wide9("MG", "MG_sterol"), BCprog_atlas = wide9("BC", "BC_synapse"))
  KEYS <- c("MG5_atlas", "MG5_GSE203499", "MGprog_atlas", "BCprog_atlas"); stopifnot(setequal(SUMR$key, KEYS)); SUMR <- SUMR[match(KEYS, key)]
  for (k in KEYS) { v <- VAL[[k]]; r <- SUMR[key == k]; dl <- sort(v$macula - v$periphery); rl <- sort(P6[key == k]$delta)
    stopifnot(nrow(v) == r$n, !anyDuplicated(v$donor), length(dl) == length(rl), max(abs(dl - rl)) < 1e-9, abs(mean(dl) - r$estimate) < 1e-9) }
  pcol <- c(MG = unname(eye_col("broad19", "MG")), BC = unname(eye_col("broad19", "BC"))); GREY <- "#A9AEB5"
  TTL <- c(MG5_atlas = "MG sterol<br>synthesis<br>Atlas", MG5_GSE203499 = "MG sterol<br>synthesis<br>External cohort", MGprog_atlas = "MG sterol<br>metabolism<br>Atlas", BCprog_atlas = "BC synapse<br>organization<br>Atlas")
  YT <- c(MG5_atlas = "Five genes, mean log2(1 + CPM)", MG5_GSE203499 = "", MGprog_atlas = "GO programme, mean log2(1 + CPM)", BCprog_atlas = "")
  NS <- 64                                                                   # strips of the fading ground
  one <- function(k) {
    v <- VAL[[k]]; r <- SUMR[key == k]; col <- pcol[[r$cls]]
    long <- rbind(v[, .(donor, region = "Periphery", value = periphery)], v[, .(donor, region = "Macula", value = macula)]); long[, region := factor(region, levels = c("Periphery", "Macula"))]
    rg <- range(long$value); sp <- diff(rg); yl <- c(rg[1] - 0.16 * sp, rg[2] + 0.30 * sp); ybr <- pretty(rg, n = 4); ybr <- ybr[ybr > yl[1] + 0.02 * diff(yl) & ybr < rg[2] + 0.10 * sp]
    bg <- data.table(i = seq_len(NS)); bg[, `:=`(ymin = yl[1] + (i - 1) / NS * diff(yl), ymax = yl[1] + i / NS * diff(yl), f = grDevices::colorRampPalette(c(blend_hex(col, 0.34), blend_hex(col, 0.12), "#FFFFFF"))(NS))]
    ggplot(long, aes(region, value)) +
      geom_rect(data = bg, aes(xmin = -Inf, xmax = Inf, ymin = ymin, ymax = ymax), fill = bg$f, colour = bg$f, linewidth = 0.1, inherit.aes = FALSE) +
      geom_violin(aes(fill = region), trim = TRUE, colour = NA, width = 0.86, scale = "width") +
      geom_line(aes(group = donor), colour = "#5F6670", linewidth = 0.12) +
      geom_point(colour = "#1F1F1F", size = pt_mm(0.55), stroke = 0, shape = 16) +
      ggsignif::geom_signif(xmin = 1, xmax = 2, y_position = rg[2] + 0.13 * sp, annotations = r$ptxt, tip_length = 0, textsize = 5.0 / .pt, family = "Arial", size = 0.3, vjust = -0.25, colour = "#111111") +
      annotate("text", x = 1.5, y = yl[1] + 0.035 * diff(yl), label = sprintf("%d donors", r$n), family = "Arial", size = 5.0 / .pt, colour = "#333333", vjust = 0) +
      scale_fill_manual(values = c(Periphery = GREY, Macula = col), guide = "none") +
      scale_x_discrete(expand = expansion(add = 0.62)) + scale_y_continuous(limits = yl, breaks = ybr, labels = num_lab, expand = c(0, 0)) +
      labs(title = TTL[[k]], x = NULL, y = if (nzchar(YT[[k]])) YT[[k]] else NULL) +
      theme_eye() +
      theme(plot.title = ggtext::element_textbox_simple(size = 5.2, colour = unname(is_dark_color(col)), halign = 0.5, fill = col, lineheight = 1.0, padding = margin(0.7, 0.5, 0.6, 0.5, "mm"), margin = margin(0, 0, 0.9, 0, "mm"), width = unit(1, "npc")),
            plot.title.position = "panel", axis.text.x = element_text(size = 5.2, angle = 40, hjust = 1, vjust = 1, colour = INK), axis.text.y = element_text(size = 5.0),
            axis.title.y = element_text(size = 5.2, margin = margin(r = 0.5, unit = "mm")), plot.margin = margin(3.4, 0.5, 0.4, 0.4, "mm"))
  }
  pl <- lapply(KEYS, one)
  pf <- patchwork::wrap_plots(pl, nrow = 1) & theme(plot.background = element_rect(fill = "#FFFFFF", colour = NA))
  LONG <- rbindlist(lapply(KEYS, function(k) { v <- VAL[[k]][order(macula - periphery)]; data.table(comparison = k, donor_index = seq_len(nrow(v)), periphery = v$periphery, macula = v$macula, macula_minus_periphery = v$macula - v$periphery) }))
  wt(LONG, "Fig6g_donor_values.tsv")
  wt(SUMR[, .(key, block, label, paired_donors = n, estimate, ci_low, ci_high, p, p_kind, printed = ptxt)], "Fig6g_rows.tsv")
  PROV$f <- prov("panel g")
  save_r_panel(pf, STEM[["f"]], W, H, OUT, provenance = PROV$f)
  LOG$f <- list(rows = SUMR$label, donors = SUMR$n)
})

if ("g" %in% only) panel("g", {
  suppressPackageStartupMessages(library(ggforce))
  W <- PW[["g"]]; H <- PH[["g"]]; HR <- H
  FD <- f_data(); BT <- FD$BT; R6 <- FD$R6
  ORD <- intersect(names(eye_set("bc_type")), BT$label); stopifnot(length(ORD) == 12)
  BT <- BT[match(ORD, label)]; TCOL <- eye_set("bc_type")[ORD]
  VREF <- 0.25; RM <- 11.2; rr <- function(v) RM * sqrt(pmax(v, 0) / VREF)
  NS <- nrow(BT); cx <- W / 2; cy <- 23.0
  BT[, `:=`(a0 = (seq_len(NS) - 1) * 2 * pi / NS, a1 = seq_len(NS) * 2 * pi / NS)]; BT[, am := (a0 + a1) / 2]
  BT[, `:=`(r = rr(estimate), rlo = rr(ci_low), rhi = rr(ci_high), col = unname(TCOL[label]))]
  BT[, `:=`(lx = cx + (rhi + 1.2) * sin(am), ly = cy + (rhi + 1.2) * cos(am), hj = ifelse(sin(am) > 0, 0, 1), vj = 0.5 - 0.5 * cos(am), lab = sprintf("%s (%d)", label, n))]
  BT[, inner := ifelse(sig, unname(is_dark_color(col)), "#252525")]         # the part of the interval that lies on the sector: white on dark fills
  BT[, `:=`(r_in0 = pmin(rlo, r), r_in1 = r, r_out0 = r, r_out1 = pmax(rhi, r), dark = "#252525")]
  stopifnot(min(BT$ly) > 8.9, max(BT$ly) < HR - 6.6)                        # the names keep off the two keys below and the title above
  KX <- 5.0; MX <- W - 14.6; kx <- 5.6; ky <- 1.4                           # title; marker key (lower right corner); apex of the size key (lower left corner)
  KS <- data.table(v = c(0.05, 0.1, 0.2), f = c("#8A9199", "#B7BEC6", "#D9DDE2"), lab = c("0.05", "0.1", "0.2")); KS[, r := rr(v)]; KS[, r0 := c(0, head(r, -1))]      # three bands of one sector
  MK <- data.table(y = c(7.0, 4.5), f = c("#8A9199", "#FFFFFF"), c = c("#FFFFFF", "#8A9199"), lab = c("q < 0.05", "q ≥ 0.05"))
  TX <- function(x, y, lab, pt = 5.0, face = "plain") annotate("text", x = x, y = y, label = lab, family = "Arial", size = pt / .pt, colour = INK, hjust = 0, vjust = 0.5, fontface = face)
  pg <- mm_canvas(W, HR) + scale_fill_identity() + scale_colour_identity() +
    geom_arc_bar(data = BT[sig == TRUE], aes(x0 = cx, y0 = cy, r0 = 0, r = r, start = a0, end = a1, fill = col), colour = "#FFFFFF", linewidth = 0.3) +
    geom_arc_bar(data = BT[sig == FALSE], aes(x0 = cx, y0 = cy, r0 = 0, r = r, start = a0, end = a1, colour = col), fill = "#FFFFFF", linewidth = 0.5) +
    geom_segment(data = BT, aes(x = cx + r_in0 * sin(am), y = cy + r_in0 * cos(am), xend = cx + r_in1 * sin(am), yend = cy + r_in1 * cos(am), colour = inner), linewidth = 0.3) +
    geom_segment(data = BT, aes(x = cx + r_out0 * sin(am), y = cy + r_out0 * cos(am), xend = cx + r_out1 * sin(am), yend = cy + r_out1 * cos(am), colour = dark), linewidth = 0.3) +
    geom_text(data = BT, aes(lx, ly, label = lab, hjust = hj, vjust = vj), family = "Arial", size = 5.0 / .pt, colour = INK) +
    TX(KX, HR - 2.1, "BC synapse organization", 5.2, "bold") + TX(KX, HR - 4.6, "by bipolar type, atlas; (n), paired donors") +
    annotate("text", x = 11.6, y = 3.5, label = "Sector area,\nmacula − periphery", family = "Arial", size = 5.0 / .pt, colour = INK, hjust = 0, vjust = 0.5, lineheight = 0.95) +
    geom_arc_bar(data = KS, aes(x0 = kx, y0 = ky, r0 = r0, r = r, start = 0, end = pi / 6, fill = f), colour = "#FFFFFF", linewidth = 0.25) +
    geom_text(data = KS, aes(kx - 0.9, ky + r, label = lab), family = "Arial", size = 5.0 / .pt, colour = INK, hjust = 1, vjust = 0.5) +
    geom_arc_bar(data = MK, aes(x0 = MX + 1.0, y0 = y - 1.2, r0 = 0, r = 2.4, start = 0, end = pi / 6, fill = f, colour = c), linewidth = 0.4) +
    geom_text(data = MK, aes(MX + 3.6, y, label = lab), family = "Arial", size = 5.0 / .pt, colour = INK, hjust = 0, vjust = 0.5) +
    annotate("segment", x = MX, xend = MX + 2.6, y = 2.0, yend = 2.0, colour = "#252525", linewidth = 0.3) + TX(MX + 3.6, 2.0, "95% CI")
  wt(BT[, .(bc_type = label, paired_donors = n, estimate, ci_low, ci_high, q = p, filled = sig, sector_radius_mm = round(r, 3), interval_from_mm = round(rlo, 3), interval_to_mm = round(rhi, 3))], "Fig6h_bc_type_rose.tsv")
  ns_rows <- BT[sig == FALSE]
  PROV$g <- prov("panel h")
  save_r_panel(pg, STEM[["g"]], W, H, OUT, legend_boxes_mm = list(c(1.0, H - 12.0, 27.6, H - 0.8), c(MX - 0.4, H - 8.6, W - 0.6, H - 0.8)), provenance = PROV$g)
  LOG$g <- list(rose = BT$label)
})

if ("h" %in% only) panel("h", {
  suppressPackageStartupMessages({ library(ComplexHeatmap); library(circlize) })
  W <- PW[["h"]]; H <- PH[["h"]]
  L <- fread(file.path(DAT, "6g_matrix_long.tsv")); h6 <- fread(file.path(OLD, "data/6h_members.tsv"))
  GENES <- c("HMGCS1", "HMGCR", "FDFT1", "SQLE", "MSMO1", "DHCR7", "DHCR24", "SREBF2", "LDLR", "ABCA1", "ABCG1", "APOE")
  GRP <- c(rep("Synthesis", 7), rep("Uptake and control", 2), rep("Efflux", 3))
  stopifnot(identical(unique(L$gene), GENES), identical(h6[source == "Atlas"]$gene, GENES), identical(h6[source == "Atlas"]$group, GRP))
  COH <- c("Atlas", "External cohort"); SRC6H <- c(Atlas = "Atlas", `External cohort` = "GSE203499")
  cols <- unique(L[, .(cohort, donor, col_order)])[order(match(cohort, COH), col_order)]
  stopifnot(nrow(cols) == 36, sum(cols$cohort == "Atlas") == 26, sum(cols$cohort == "External cohort") == 10)
  M <- matrix(NA_real_, 12, 36, dimnames = list(GENES, cols$donor))
  for (i in seq_len(nrow(L))) M[L$gene[i], L$donor[i]] <- L$diff[i]
  conc <- matrix(NA_real_, 12, 2, dimnames = list(GENES, COH)); csgn <- matrix(NA_character_, 12, 2, dimnames = list(GENES, COH))
  DIV <- eye_ramp("ramp_diverging"); POSC <- DIV[5]; NEGC <- DIV[1]
  for (co in COH) for (g in GENES) {
    v <- M[g, cols$cohort == co]; ref <- h6[source == SRC6H[[co]] & gene == g]
    stopifnot(nrow(ref) == 1)
    if (tolower(as.character(ref$measured)) %in% c("true", "1")) {
      stopifnot(all(is.finite(v)), length(v) == ref$n_donors, abs(mean(v) - ref$mean_delta) < 1e-9,
                sum(v > 0) == ref$n_positive_donors, sum(v < 0) == ref$n_negative_donors)
      conc[g, co] <- (if (mean(v) >= 0) sum(v > 0) else sum(v < 0)) / length(v)
      stopifnot(abs(conc[g, co] - ref$concord) < 1e-9)
      csgn[g, co] <- if (mean(v) >= 0) POSC else NEGC
    } else stopifnot(all(is.na(v)))
  }
  stopifnot(all(M["ABCG1", ] < 0), sum(is.na(M)) == 10, all(is.na(M["APOE", cols$cohort == "External cohort"])))
  LOWCUT <- 20; a6 <- h6[source == "Atlas"]; x6 <- h6[source == "GSE203499" & tolower(as.character(measured)) %in% c("true", "1")]
  stopifnot(identical(a6$gene, GENES), all(is.finite(a6$median_raw_count_per_unit)), nrow(x6) == 11, all(x6$frac_donors_ge20 == 1))
  med6 <- setNames(a6$median_raw_count_per_unit, a6$gene)
  low_genes <- GENES[med6[GENES] < LOWCUT]
  stopifnot(identical(low_genes, c("DHCR7", "DHCR24", "ABCA1")), identical(unique(h6[low_count_flag == 1]$gene), "ABCA1"), identical(h6[low_count_flag == 1]$source, "Atlas"))
  LIM <- 2.5                         # pass 2: +-2 clipped 69 of 422 cells (16 %), +-2.5 clips 30 (7 %)
  Mc <- pmin(pmax(M, -LIM), LIM)
  col_fun <- circlize::colorRamp2(seq(-LIM, LIM, length.out = 5), DIV)
  NAC <- unname(eye_col("direction", "ns"))
  rlab <- ifelse(GENES %in% low_genes, paste0(GENES, "†"), GENES)
  gp5 <- gpar(fontsize = 5.0, fontfamily = "Arial", col = INK)
  bar <- function(co) anno_barplot(ifelse(is.na(conc[, co]), 0, conc[, co]), baseline = 0, ylim = c(0, 1), bar_width = 0.72, border = FALSE,
                                   gp = gpar(fill = ifelse(is.na(csgn[, co]), "#FFFFFF", csgn[, co]), col = NA), width = unit(7.0, "mm"),
                                   axis_param = list(side = "bottom", at = c(0, 0.5, 1), labels = c("0", "0.5", "1"), labels_rot = 0, gp = gp5))
  ra <- rowAnnotation(Atlas = bar("Atlas"), External = bar("External cohort"), gap = unit(1.6, "mm"),
                      annotation_name_side = "top", annotation_name_rot = 0, annotation_name_gp = gp5)
  gp_t <- gpar(fontsize = FS, fontfamily = "Arial", col = INK)
  ht <- Heatmap(Mc, name = "mp", col = col_fun, na_col = NAC,
                row_split = factor(GRP, levels = c("Synthesis", "Uptake and control", "Efflux")),
                row_title = c("Synthesis", "Uptake and\ncontrol", "Efflux"), row_title_rot = 0, row_title_side = "left", row_title_gp = gp_t,
                column_split = factor(cols$cohort, levels = COH),
                column_title = c(sprintf("Atlas\n%d donors", sum(cols$cohort == "Atlas")), sprintf("External cohort\n%d donors", sum(cols$cohort == "External cohort"))),
                column_title_gp = gp_t, cluster_rows = FALSE, cluster_columns = FALSE, show_column_names = FALSE,
                row_labels = rlab, row_names_side = "left", row_names_gp = gpar(fontsize = FS, fontfamily = "Arial", fontface = "italic", col = INK),
                row_gap = unit(1.0, "mm"), column_gap = unit(1.6, "mm"), rect_gp = gpar(col = "#FFFFFF", lwd = 0.5),
                use_raster = FALSE, border = FALSE, right_annotation = ra,
                heatmap_legend_param = list(title = "Macula − periphery, log2(1 + CPM)", at = c(-2.5, -1, 0, 1, 2.5),
                                            labels = c("≤−2.5", "−1", "0", "1", "≥2.5"), direction = "horizontal", title_position = "topleft",
                                            legend_width = unit(20, "mm"), grid_height = unit(2.0, "mm"),
                                            title_gp = gpar(fontsize = 5.0, fontfamily = "Arial", fontface = "plain"), labels_gp = gp5))
  # pass 2: legends in one row (first render: the bar-colour legend stood two entries high and its title hit the bar axis)
  lg_na <- Legend(labels = "Not evaluated", legend_gp = gpar(fill = NAC), labels_gp = gp5, grid_height = unit(2.0, "mm"), grid_width = unit(2.0, "mm"))
  lg_dag <- Legend(labels = "Low raw counts (atlas)", type = "points", pch = "†", size = unit(2.0, "mm"), legend_gp = gpar(col = INK, fontsize = 6),
                   background = "#FFFFFF", labels_gp = gp5, grid_height = unit(2.0, "mm"), grid_width = unit(2.0, "mm"))
  lg_bar <- Legend(title = "Bars: share of donors with the sign of the mean", labels = c("Macula higher", "Periphery higher"), legend_gp = gpar(fill = c(POSC, NEGC)),
                   title_gp = gpar(fontsize = 5.0, fontfamily = "Arial", fontface = "plain"), labels_gp = gp5, grid_height = unit(2.0, "mm"), grid_width = unit(2.0, "mm"),
                   title_position = "topleft", nrow = 1)
  wt(data.table(gene = rep(GENES, times = ncol(M)), group = rep(GRP, times = ncol(M)), cohort = rep(cols$cohort, each = nrow(M)), donor = rep(cols$donor, each = nrow(M)),
                column_from_left = rep(seq_len(ncol(M)), each = nrow(M)), row_from_top = rep(seq_len(nrow(M)), times = ncol(M)),
                macula_minus_periphery = as.vector(M), drawn_value = as.vector(Mc)), "Fig6i_matrix.tsv")
  wt(rbindlist(lapply(COH, function(co) data.table(gene = GENES, cohort = co, measured = !is.na(conc[, co]), share_of_donors_with_the_sign_of_the_mean = unname(conc[, co]),
                                                    sign_of_the_mean = ifelse(is.na(csgn[, co]), NA_character_, ifelse(csgn[, co] == POSC, "macula higher", "periphery higher")),
                                                    median_raw_count_per_donor_and_region = if (co == "Atlas") unname(med6[GENES]) else NA_real_,
                                                    low_raw_counts = GENES %in% low_genes & co == "Atlas"))), "Fig6i_bars.tsv")
  lg_pk <- packLegend(lg_na, lg_dag, direction = "vertical", gap = unit(0.8, "mm"))
  ht_opt(HEATMAP_LEGEND_PADDING = unit(4.5, "mm"), ANNOTATION_LEGEND_PADDING = unit(4.5, "mm"))      # room for the bar axis above the legend row
  draw_g <- function() draw(ht, annotation_legend_list = list(lg_pk, lg_bar), merge_legend = TRUE, heatmap_legend_side = "bottom",
                            annotation_legend_side = "bottom", legend_gap = unit(7.0, "mm"), padding = unit(c(0.6, 0.6, 3.0, 0.6), "mm"))
  S <- fread(file.path(DAT, "6g_gene_summary.tsv"))
  numbers <- c(sprintf("%s %s: mean %+.2f, %d of %d donors macula higher, %d periphery higher (share with the sign of the mean %.2f)",
                       S[measured == TRUE]$cohort, S[measured == TRUE]$gene, S[measured == TRUE]$mean, S[measured == TRUE]$n_pos, S[measured == TRUE]$n_donors,
                       S[measured == TRUE]$n_neg, S[measured == TRUE]$concord),
               "ABCG1 lower in the macula (higher in the periphery) in every paired donor: atlas 26 of 26, external cohort 10 of 10",
               sprintf("dagger = median raw count per atlas MG unit (donor x region, 52 units) below %g: %s; every other gene of the panel is at %g or above",
                       LOWCUT, paste(sprintf("%s %g", low_genes, med6[low_genes]), collapse = ", "), min(med6[setdiff(GENES, low_genes)])),
               sprintf("cells beyond +-%g (colour clipped): %d; not evaluated: APOE in the external cohort (10 cells; APOE was not among the genes prespecified for the external test)", LIM, sum(abs(M) > LIM, na.rm = TRUE)),
               sprintf("external cohort phenotypes (legend fact): %s", paste(names(chk$g$external_phenotype), unlist(chk$g$external_phenotype), sep = " ", collapse = ", ")))
  PROV$h <- prov("panel i")
  save_r_panel(draw_g, STEM[["h"]], W, H, OUT, legend_boxes_mm = list(), provenance = PROV$h)
  LOG$h <- list(clipped = sum(abs(M) > LIM, na.rm = TRUE), conc = conc)
})

cat("FIG6 R PANELS DONE:", paste(names(PROV), collapse = " "), "\n")
if (any(grepl("^failed_", names(LOG)))) { cat("FAILED PANELS:", paste(sub("^failed_", "", grep("^failed_", names(LOG), value = TRUE)), collapse = " "), "\n"); quit(status = 1) }
