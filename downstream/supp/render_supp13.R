#!/usr/bin/env Rscript
# Supplementary Fig. 13: additional results of the age analysis.
options(warn = 1)
HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(HERE, "..", "common", "lynkeus_common.R"))
ST <- "SuppFig_13"; SRC <- src_path(ST); OUT <- NULL; SCRIPT <- "supp/render_supp13.R"
AG <- rel_path("analyses/ageing"); C6 <- rel_path("analyses/perturbation_derived_statistics"); F5B <- rel_path("analyses/figure_inputs/Figure5/base/data"); DREL <- rel_path("analyses/figure_inputs/FigureS13/data")
LET <- letters[1:7]; only <- LET[vapply(LET, want, TRUE)]
for (k in LET) { s <- panel_size(paste0(ST, k)); do.call(Sys.setenv, stats::setNames(list(s[["W"]], s[["H"]]), sprintf("FIGS13_%s_%s", toupper(k), c("W", "H")))) }
prov <- function(fn) list(script = SCRIPT, panel = fn)
prov2 <- function(fn) list(script = SCRIPT, panel = fn)
wt <- function(d, n) { dir.create(SRC, showWarnings = FALSE, recursive = TRUE); n <- paste0("SuppFig_13", sub("^S13", "", n)); tmp <- file.path(SRC, paste0(".", n, ".tmp")); fwrite(d, tmp, sep = "\t"); stopifnot(file.rename(tmp, file.path(SRC, n))) }
panel <- function(id, expr) tryCatch(expr, error = function(e) { cat(sprintf("PANEL %s FAILED: %s\n", id, conditionMessage(e))); log[[paste0("failed_", id)]] <<- conditionMessage(e) })
lwp <- function(pt) pt / (0.75 * .pt)
fmt <- function(v) format(v, big.mark = ",", trim = TRUE)
th <- theme_eye() + theme(axis.line = element_line(linewidth = .3), axis.ticks = element_line(linewidth = .25),
                          axis.text = element_text(size = 5.3, colour = "#292929"), axis.title = element_text(size = 5.8),
                          legend.text = element_text(size = 5.1), legend.title = element_text(size = 5.4), plot.margin = margin(9, 3, 2, 2))
DIV <- eye_ramp("ramp_diverging")
RET <- c("Rod", "Cone", "BC", "AC", "HC", "RGC", "MG", "Astrocyte", "Microglia")
ANT <- c("CB_NPCE", "CB_PCE", "Ciliary_Muscle", "Endothelium", "Fibroblast", "Immune Cell", "Melanocyte", "Pericyte", "Schwann Cell")
CLS <- c(RET, ANT); CLAB <- EYE_BROAD19_LABEL[CLS]; stopifnot(!anyNA(CLAB))
TR_COL <- eye_ramp("ramp_expression")[4]; OX_COL <- eye_ramp("ramp_score")[3]
log <- list()

if (any(c("c", "d") %in% only)) {
  t5 <- fread(file.path(C6, "c6_5e_member_excess.tsv")); VAL <- "mean_zero_excess_over_RGC_types"; SCALE <- 1e3
  stopifnot(setequal(t5$group, c("age_declining_member", "other_encoded_gene"))); t5 <- t5[is.finite(get(VAL))]
  rk <- fread(file.path(F5B, "5cd_member_ranking.tsv")); labg <- rk[rank <= 2]$gene; REFJ <- fromJSON(file.path(F5B, "fig5_log_ef_raw.json"))
  dec <- t5[group == "age_declining_member"]; oth <- t5[group == "other_encoded_gene"]; va <- dec[[VAL]] * SCALE; vb <- oth[[VAL]] * SCALE; allv <- t5[[VAL]]
  wx <- stats::wilcox.test(va, vb, exact = FALSE, correct = TRUE); auc <- unname(wx$statistic) / (length(va) * length(vb)); pv <- wx$p.value
  ql <- stats::quantile(c(va, vb), c(.005, .95), names = FALSE); lo <- floor(min(ql[1], min(va) - 0.2) * 2) / 2; hi <- ceiling(max(ql[2], max(va) + 0.3) * 2) / 2
  gmv <- stats::setNames(t5[[VAL]], t5$gene); prg <- stats::setNames(dec$programme, dec$gene); pct <- vapply(labg, function(g) mean(allv < gmv[[g]]), 0); n_units <- max(t5$n_units, na.rm = TRUE)
  cat(sprintf("members %d, other genes %d, W %.1f, AUC %.12f (released %.12f), P %.6g (released %.6g), range %g to %g\n", length(va), length(vb), unname(wx$statistic), auc, REFJ$auc, pv, REFJ$mannwhitney_p_two_sided, lo, hi))
  stopifnot(length(va) == REFJ$n_members, length(vb) == REFJ$n_other, abs(auc - REFJ$auc) < 1e-5, abs(pv - REFJ$mannwhitney_p_two_sided) < 1e-3 * REFJ$mannwhitney_p_two_sided,
            lo == REFJ$display_range[1], hi == REFJ$display_range[2],
            all(labg %in% dec$gene), setequal(labg, REFJ$labels), n_units == REFJ$n_rgc_units)
  col_of <- function(g) ifelse(startsWith(tolower(as.character(prg[g])), "trans"), TR_COL, OX_COL)
  DECL_FILL <- blend_hex(TR_COL, .28); OTHER_FILL <- blend_hex("#8D949A", .30); OTHER_EDGE <- "#8D949A"
  mant <- strsplit(sprintf("%.1e", pv), "e", fixed = TRUE)[[1]]; SUPS <- c("-" = "⁻", "0" = "⁰", "1" = "¹", "2" = "²", "3" = "³", "4" = "⁴", "5" = "⁵", "6" = "⁶", "7" = "⁷", "8" = "⁸", "9" = "⁹")
  p_txt <- if (pv >= 0.01) sprintf("P = %.2f", pv) else paste0("P = ", mant[1], " × 10", paste(SUPS[strsplit(as.character(as.integer(mant[2])), "")[[1]]], collapse = ""))
  log$cd <- list(n_members = length(va), n_other = length(vb), auc = auc, p = pv, median_members = stats::median(va), median_other = stats::median(vb), display_range = c(lo, hi), labels = labg)
}
if ("c" %in% only) panel("c", {
  suppressPackageStartupMessages(library(ggdist))
  W <- as.numeric(Sys.getenv("FIGS13_C_W")); H <- as.numeric(Sys.getenv("FIGS13_C_H"))
  G <- c("Other encoded genes", "Age-declining members"); PCOL <- c("Cytoplasmic translation" = TR_COL, "Oxidative phosphorylation" = OX_COL)
  dd <- rbind(data.table(grp = G[1], gene = oth$gene, v = vb), data.table(grp = G[2], gene = dec$gene, v = va)); dd[, grp := factor(grp, G)]
  n_beyond <- sum(vb > hi); stopifnot(n_beyond == REFJ$n_other_beyond_range, all(va >= lo), all(va <= hi))
  mem <- dd[grp == G[2]]; mem[, `:=`(prog = factor(ifelse(col_of(gene) == TR_COL, names(PCOL)[1], names(PCOL)[2]), names(PCOL)), named = gene %in% labg)]
  bx <- dd[, { b <- grDevices::boxplot.stats(v)$stats; .(n = .N, whisker_low = b[1], q1 = b[2], median = b[3], q3 = b[4], whisker_high = b[5]) }, by = .(row = as.character(grp))]
  # the four named members: a column of names at the right of the member row.  Order of the lines (from the top: 1st, 3rd, 4th, 2nd member by value) = the order in which no two leaders cross
  L <- mem[named == TRUE][order(v)]; stopifnot(nrow(L) == 4); YS <- 0.19; X0 <- max(L$v) + 0.55
  L[, `:=`(ly = 2 + c(1.5, -1.5, 0.5, -0.5) * YS, lab = sprintf("italic('%s')~~'%s percentile'", gene, scales::ordinal(round(100 * pct[gene]))))]
  FILL <- stats::setNames(c(OTHER_FILL, DECL_FILL), G)
  ylab <- stats::setNames(c(sprintf("Other encoded genes\n(n = %s)", fmt(length(vb))), sprintf("Age-declining members\n(n = %d)", length(va))), G)
  pcv <- ggplot(dd, aes(x = v, y = grp)) +
    geom_vline(xintercept = 0, colour = "#8A8A8A", linewidth = lwp(0.5), linetype = "22") +
    ggdist::stat_halfeye(aes(fill = grp), adjust = 0.8, height = 0.62, .width = 0, justification = -0.24, point_colour = NA, slab_colour = INK, slab_linewidth = 0.22, normalize = "groups", show.legend = FALSE) +
    geom_boxplot(width = 0.17, outlier.shape = NA, colour = INK, linewidth = 0.25, fill = "#FFFFFF") +
    geom_segment(data = L, aes(x = v, xend = X0 - 0.07, y = 2, yend = ly), colour = "#8A8A8A", linewidth = 0.2, inherit.aes = FALSE) +
    geom_point(data = mem[named == FALSE], aes(colour = prog), position = position_jitter(width = 0, height = 0.055, seed = 20261008), size = 0.65, stroke = 0, show.legend = TRUE) +      # show.legend = TRUE: a key for both programmes (the two members of the second programme are both among the named ones, so this layer holds none of them)
    geom_point(data = L, aes(x = v, y = 2, fill = I(unname(PCOL[as.character(prog)]))), shape = 21, colour = "#111111", size = 1.5, stroke = 0.42, inherit.aes = FALSE) +
    geom_text(data = L, aes(x = X0, y = ly, label = lab), parse = TRUE, hjust = 0, vjust = 0.5, size = 5 / .pt, family = "Arial", colour = "#111111", inherit.aes = FALSE) +
    annotate("text", x = hi - 0.06, y = 0.74, label = sprintf("%s genes > %s", fmt(n_beyond), format(hi)), hjust = 1, vjust = 0.5, family = "Arial", size = 5 / .pt, colour = "#6A6A6A") +
    scale_fill_manual(values = FILL, guide = "none") + scale_colour_manual(values = PCOL, name = NULL, drop = FALSE) +
    scale_x_continuous(breaks = seq(ceiling(lo), floor(hi), by = 1), labels = ticks) + scale_y_discrete(labels = ylab) +
    coord_cartesian(xlim = c(lo, hi), ylim = c(0.5, 2.86), expand = FALSE, clip = "on") +
    labs(x = sprintf("Excess displacement after zeroing (×10⁻³; mean over %d RGC types)", n_units), y = NULL) + th +
    theme(axis.text.y = element_text(size = 5.3, lineheight = 0.95), axis.text.x = element_text(size = 5.2), axis.title = element_text(size = 5.4), legend.position = "inside", legend.position.inside = c(0.995, 0.99),
          legend.justification = c(1, 1), legend.key.size = unit(2.3, "mm"), legend.background = element_blank(), legend.margin = margin(0, 0, 0, 0), legend.text = element_text(size = 5.0), plot.margin = margin(3.2, 2.2, .6, .6, "mm")) +
    guides(colour = guide_legend(override.aes = list(size = 1.5)), size = "none")                 # size: the interval width of ggdist (not drawn) would otherwise get a key
  wt(mem[, .(gene, programme = as.character(prog), excess_x1e3 = v, named)], "S13c_members.tsv"); wt(bx, "S13c_boxes.tsv")
  save_r_panel(pcv, "SuppFig_13c", W, H, OUT, provenance = prov2("panel c"))
})
if ("d" %in% only) panel("d", {
  W <- as.numeric(Sys.getenv("FIGS13_D_W")); H <- as.numeric(Sys.getenv("FIGS13_D_H"))
  KL <- c("Members", "Other genes"); dd <- rbind(data.table(who = KL[2], x = vb), data.table(who = KL[1], x = va)); dd[, who := factor(who, rev(KL))]      # short names: the panel is 40 mm wide (the long names stand at the rows of panel c)
  span <- hi - lo; kx0 <- 0.50; ky <- c(0.50, 0.405)
  at <- function(v, x) stats::approx(sort(v), seq_along(v) / length(v), xout = x, yleft = 0, yright = 1, ties = "ordered")$y
  xg <- seq(lo + (kx0 - 0.04) * span, hi, length.out = 120); for (v in list(va, vb)) stopifnot(!any(at(v, xg) > min(ky) - 0.07 & at(v, xg) < max(ky) + 0.07))
  pdv <- ggplot(dd, aes(x, colour = who)) + geom_vline(xintercept = 0, colour = "#8A8A8A", linewidth = lwp(0.5), linetype = "22") +
    stat_ecdf(geom = "step", linewidth = lwp(0.9), pad = TRUE) +
    scale_colour_manual(values = stats::setNames(c(TR_COL, "#8D949A"), KL), guide = "none") +
    annotate("segment", x = lo + kx0 * span, xend = lo + (kx0 + 0.05) * span, y = ky * 1.02, yend = ky * 1.02, colour = c(TR_COL, "#8D949A"), linewidth = lwp(0.9)) +
    annotate("text", x = lo + (kx0 + 0.07) * span, y = ky * 1.02, label = KL, hjust = 0, family = "Arial", size = 5 / .pt, colour = "#222222") +
    annotate("text", x = lo + 0.97 * span, y = 0.06 * 1.02, label = sprintf("AUC = %.2f\n%s", auc, p_txt), hjust = 1, vjust = 0, family = "Arial", size = 5.2 / .pt, colour = "#222222", lineheight = 1.0) +
    scale_x_continuous(breaks = seq(ceiling(lo), floor(hi), by = 2), labels = ticks) + coord_cartesian(xlim = c(lo, hi), ylim = c(0, 1.02), expand = FALSE) +
    labs(x = "Excess displacement (×10⁻³)", y = "Cumulative fraction") + th + theme(axis.text = element_text(size = 5.2), axis.title = element_text(size = 5.4), plot.margin = margin(3.2, 2.2, .6, .6, "mm"))
  ec <- function(v, who) { xs <- sort(v); data.table(group = who, excess_x1e3 = xs, cumulative_fraction = seq_along(xs) / length(xs)) }
  wt(rbind(ec(vb, KL[2]), ec(va, KL[1])), "S13d_curves.tsv")
  save_r_panel(pdv, "SuppFig_13d", W, H, OUT, provenance = prov2("panel d"))
})

# ---------------------------------------------------------------- a
if ("a" %in% only) {
  suppressPackageStartupMessages({library(ComplexHeatmap); library(circlize)})
  nodes <- fread(file.path(F5B, "5a_nodes.tsv")); setorder(nodes, display_order)
  go <- fread(file.path(AG, "c7_GO_BP_age_all.tsv"))[pathway %in% nodes$name & majorclass %in% CLS]
  stopifnot(nrow(nodes) == 12, all(go$evaluation == "evaluated"))
  M <- as.matrix(dcast(go, pathway ~ majorclass, value.var = "NES")[match(nodes$name, pathway), CLS, with = FALSE])
  Q <- as.matrix(dcast(go, pathway ~ majorclass, value.var = "q_family")[match(nodes$name, pathway), CLS, with = FALSE])
  wrap2 <- function(s) if (nchar(s) <= 26) s else { sp <- gregexpr(" ", s)[[1]]; k <- sp[which.min(abs(sp - nchar(s) / 2))]; paste0(substr(s, 1, k - 1), "\n", substr(s, k + 1, nchar(s))) }
  rownames(M) <- vapply(nodes$term, wrap2, ""); colnames(M) <- unname(CLAB)       # long pathway names on two lines
  wt(go[, .(pathway, term, majorclass, family, NES, q_family, size)], "S13a_nes.tsv")
  LIM <- 4; stopifnot(max(abs(M), na.rm = TRUE) <= LIM)
  colf <- colorRamp2(seq(-LIM, LIM, length.out = length(DIV)), DIV)
  cw <- 4.05; rh <- 3.85
  ht <- Heatmap(M, name = "Age NES", col = colf, na_col = "#E4E4E4", cluster_rows = FALSE, cluster_columns = FALSE, use_raster = FALSE,
                column_split = factor(rep(c("Retina", "Anterior segment"), c(length(RET), length(ANT))), levels = c("Retina", "Anterior segment")),
                column_title_gp = gpar(fontsize = 5.4, fontfamily = "Arial"), column_gap = unit(1.1, "mm"),
                row_names_side = "left", row_names_gp = gpar(fontsize = 5.0, fontfamily = "Arial", lineheight = .82),
                column_names_gp = gpar(fontsize = 5.1, fontfamily = "Arial"), column_names_rot = 50,
                rect_gp = gpar(col = "white", lwd = .35), border = FALSE,
                width = unit(cw * ncol(M), "mm"), height = unit(rh * nrow(M), "mm"),
                cell_fun = function(j, i, x, y, w, h, fill) if (isTRUE(Q[i, j] < .05)) grid.points(x, y, pch = 16, size = unit(.62, "mm"), gp = gpar(col = "#111111")),
                heatmap_legend_param = list(title = "Age NES", title_gp = gpar(fontsize = 5.4, fontfamily = "Arial", fontface = "plain"), labels_gp = gpar(fontsize = 5.0, fontfamily = "Arial"),
                                            at = c(-4, -2, 0, 2, 4), labels = c("−4", "−2", "0", "2", "4"), legend_height = unit(16, "mm"), grid_width = unit(1.9, "mm")))
  lg <- Legend(labels = "q < 0.05", type = "points", pch = 16, size = unit(.62, "mm"), background = "white", legend_gp = gpar(col = "#111111"),
               labels_gp = gpar(fontsize = 5.0, fontfamily = "Arial"), grid_height = unit(2.3, "mm"), grid_width = unit(2.3, "mm"))
  A_W <- as.numeric(Sys.getenv("FIGS13_A_W", "112")); A_H <- as.numeric(Sys.getenv("FIGS13_A_H", "64"))
  save_r_panel(function() draw(ht, padding = unit(c(1, 1, 3.4, 1), "mm"), annotation_legend_list = list(lg), merge_legend = TRUE, legend_gap = unit(2, "mm")),
               "SuppFig_13a", A_W, A_H, OUT, provenance = prov("panel a"))
  log$a <- list(n_cells = length(M), n_q05 = sum(Q < .05), n_negative = sum(M < 0), by_segment_q05 = list(retina = sum(Q[, 1:9] < .05), anterior = sum(Q[, 10:18] < .05)))
}

# ---------------------------------------------------------------- b
if ("b" %in% only) {
  ps <- fread(file.path(AG, "c7_probe_sensitivity.tsv"))
  stopifnot(nrow(ps) == 36, setequal(ps$majorclass, CLS))
  lg <- melt(ps, id.vars = c("majorclass", "programme"), measure.vars = list(NES = c("NES_main", "NES_probes5_with_MT", "NES_probes4_no_MT"), q = c("q_main", "q_probes5_with_MT", "q_probes4_no_MT")),
             variable.name = "model")
  MOD <- c("Main model", "+ technical covariates", "+ covariates, no mitochondrial share")
  lg[, `:=`(model = factor(MOD[as.integer(model)], levels = MOD), sig = q < .05,
            cls = factor(unname(CLAB[majorclass]), levels = rev(unname(CLAB))),
            prog = factor(ifelse(programme == "translation", "Cytoplasmic translation", "Oxidative phosphorylation"), levels = c("Cytoplasmic translation", "Oxidative phosphorylation")))]
  rng <- lg[, .(lo = min(NES), hi = max(NES)), by = .(cls, prog)]
  MCOL <- setNames(c("#333333", TR_COL, OX_COL), MOD); MSH <- setNames(c(21, 24, 22), MOD)
  wt(lg[, .(majorclass, programme, model, NES, q)], "S13b_sensitivity_long.tsv")
  pb <- ggplot(lg, aes(NES, cls)) +
    geom_vline(xintercept = 0, colour = "#B5B5B5", linewidth = .25) +
    geom_hline(yintercept = 9.5, colour = "#D0D0D0", linewidth = .25, linetype = "22") +
    geom_segment(data = rng, aes(x = lo, xend = hi, y = cls, yend = cls), colour = "#BDBDBD", linewidth = .5) +
    geom_point(data = lg[sig == FALSE], aes(shape = model, colour = model), fill = "white", size = 1.25, stroke = .4) +
    geom_point(data = lg[sig == TRUE], aes(shape = model, colour = model, fill = model), size = 1.25, stroke = .4) +
    facet_wrap(~prog, nrow = 1) +
    scale_shape_manual(values = MSH, name = NULL) + scale_colour_manual(values = MCOL, name = NULL) + scale_fill_manual(values = MCOL, name = NULL, guide = "none") +
    scale_x_continuous(labels = ticks) + labs(x = "Age NES", y = NULL) + th +
    theme(strip.background = element_blank(), strip.text = element_text(size = 5.4, margin = margin(0, 0, 1, 0)), panel.spacing.x = unit(1.6, "mm"),
          legend.position = "bottom", legend.direction = "vertical", legend.key.size = unit(2.3, "mm"), legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(.6, "mm"),
          legend.key.spacing.y = unit(0, "mm"), panel.grid.major.y = element_line(colour = "#F1F1F1", linewidth = .25)) +
    guides(shape = guide_legend(override.aes = list(fill = c("#333333", TR_COL, OX_COL))))
  B_W <- as.numeric(Sys.getenv("FIGS13_B_W", "66")); B_H <- as.numeric(Sys.getenv("FIGS13_B_H", "64"))
  save_r_panel(pb, "SuppFig_13b", B_W, B_H, OUT, provenance = prov("panel b"))
  log$b <- list(sig_counts = as.list(lg[, .(n = sum(sig)), by = .(prog, model)][, setNames(n, paste(prog, model, sep = " | "))]))
}

# ---------------------------------------------------------------- e
if ("e" %in% only) {
  bins <- fread(file.path(C6, "c6_5e_prevalence_bins.tsv"))
  gm <- fread(file.path(C6, "c6_5e_member_matched_percentile.tsv"))[group == "age_declining_member"]
  stopifnot(uniqueN(bins$short_name) == 11, nrow(gm) == 48)
  pooled <- bins[, .(tf = median(median_token_fraction), ex = median(median_excess)), by = tf_bin][order(tf_bin)]
  gm[, prog := ifelse(programme == "translation", "Cytoplasmic translation", "Oxidative phosphorylation")]
  wt(pooled, "S13e_pooled_bins.tsv")
  pe <- ggplot() +
    geom_hline(yintercept = 0, colour = "#B5B5B5", linewidth = .25) +
    geom_line(data = bins, aes(median_token_fraction, median_excess * 1e3, group = short_name), colour = "#C9CDD1", linewidth = .3) +
    geom_line(data = pooled, aes(tf, ex * 1e3), colour = "#333333", linewidth = .6) +
    geom_point(data = gm, aes(mean_token_fraction, mean_zero_excess_over_RGC_types * 1e3, fill = prog), shape = 21, colour = "white", stroke = .215, size = 1.25) +
    scale_x_log10(breaks = c(.01, .03, .1, .3, 1), labels = c("1", "3", "10", "30", "100")) +
    scale_fill_manual(values = c("Cytoplasmic translation" = TR_COL, "Oxidative phosphorylation" = OX_COL), name = "Age-declining member") +
    labs(x = "Cells with the gene in their model input (%)", y = "Excess displacement (×10⁻³)") + th +
    theme(legend.position = "inside", legend.position.inside = c(.99, .99), legend.justification = c(1, 1), legend.key.size = unit(2.4, "mm"),
          legend.background = element_blank(), legend.margin = margin(0, 0, 0, 0)) +
    guides(fill = guide_legend(override.aes = list(size = 1.8)))
  E_W <- as.numeric(Sys.getenv("FIGS13_E_W", "88")); E_H <- as.numeric(Sys.getenv("FIGS13_E_H", "40"))
  save_r_panel(pe, "SuppFig_13e", E_W, E_H, OUT, provenance = prov("panel e"))
  log$e <- list(pooled_first_bin = as.list(pooled[1]), pooled_last_bin = as.list(pooled[.N]), members_above_pooled_line = sum(gm$mean_zero_excess_over_RGC_types > approx(log10(pooled$tf), pooled$ex, log10(gm$mean_token_fraction), rule = 2)$y))
}

# ---------------------------------------------------------------- f
if ("f" %in% only) {
  au <- fread(file.path(C6, "c6_5e_per_unit_auc.tsv"))
  stopifnot(nrow(au) == 11)
  RGC_LAB <- c(HRGC3 = "HRGC3", HRGC4 = "HRGC4", HRGC5 = "HRGC5", HRGC9 = "HRGC9", HRGC10 = "HRGC10", HRGC11 = "HRGC11", MG_OFF = "Midget OFF", MG_ON = "Midget ON",
               PG_OFF = "Parasol OFF", PG_ON = "Parasol ON", ipRGC = "ipRGC")
  stopifnot(setequal(au$short_name, names(RGC_LAB)))
  lf <- rbind(au[, .(type = RGC_LAB[short_name], cmp = "With all genes of the type", auc = auc_unmatched, lo = auc_unmatched_lo, hi = auc_unmatched_hi, p = p_unmatched)],
              au[, .(type = RGC_LAB[short_name], cmp = "With genes of similar prevalence", auc = auc_matched, lo = auc_matched_lo, hi = auc_matched_hi, p = p_matched)])
  ord <- au[order(auc_matched), RGC_LAB[short_name]]
  lf[, `:=`(type = factor(type, levels = ord), cmp = factor(cmp, levels = c("With all genes of the type", "With genes of similar prevalence")), sig = p < .05)]
  FCOL <- c("With all genes of the type" = "#8D949A", "With genes of similar prevalence" = TR_COL)
  dg <- position_dodge(width = .55)
  pf <- ggplot(lf, aes(auc, type, colour = cmp, group = cmp)) +
    geom_vline(xintercept = .5, colour = "#888888", linewidth = .3, linetype = "22") +
    geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = .4, position = dg) +
    geom_point(data = lf[sig == FALSE], shape = 21, fill = "white", size = 1.35, stroke = .45, position = dg) +
    geom_point(data = lf[sig == TRUE], aes(fill = cmp), shape = 21, size = 1.35, stroke = .45, position = dg) +
    scale_colour_manual(values = FCOL, name = NULL) + scale_fill_manual(values = FCOL, guide = "none") +
    scale_x_continuous(limits = c(.25, .85), breaks = c(.3, .5, .7)) +
    labs(x = "AUC, age-declining members against other genes", y = NULL) + th +
    theme(legend.position = "bottom", legend.direction = "vertical", legend.box.spacing = unit(.6, "mm"), legend.key.size = unit(2.3, "mm"), legend.margin = margin(0, 0, 0, 0),
          legend.background = element_blank(), legend.key.spacing.y = unit(0, "mm")) +
    guides(colour = guide_legend(override.aes = list(fill = unname(FCOL), linewidth = .4)))
  F_W <- as.numeric(Sys.getenv("FIGS13_F_W", "88")); F_H <- as.numeric(Sys.getenv("FIGS13_F_H", "40"))
  save_r_panel(pf, "SuppFig_13f", F_W, F_H, OUT, provenance = prov("panel f"))
  log$f <- list(matched_above_half = sum(au$auc_matched > .5), matched_sig_above = sum(au$auc_matched > .5 & au$p_matched < .05), unmatched_sig_above = sum(au$auc_unmatched > .5 & au$p_unmatched < .05),
                unmatched_sig_below = sum(au$auc_unmatched < .5 & au$p_unmatched < .05))
}

# ---------------------------------------------------------------- g
if ("g" %in% only) {
  suppressPackageStartupMessages(library(fgsea))
  man <- fromJSON(rel_path("atlas/corpus/axes_manifest_v3.json"), simplifyVector = FALSE)
  ax <- setNames(man$axes, vapply(man$axes, function(a) a$name, ""))
  PR <- c("Glucocorticoid response" = "TM_DEX_GLUCOCORTICOID_OUTFLOW_RESPONSE", "Contractile tone" = "ACTOMYOSIN_CONTRACTILE_TONE", "Matrix remodelling" = "TM_EXTRACELLULAR_MATRIX_REMODELING")
  sets <- lapply(PR, function(n) unique(c(unlist(ax[[n]]$core_70$genes), unlist(ax[[n]]$heldout_30$genes))))
  dexpub <- fread(rel_path("atlas/corpus/axis_reliability/s01_tm_dex_concordant_genes.tsv"))$gene
  sets[["Dexamethasone-induced, cultured TM"]] <- setdiff(dexpub, sets[["Glucocorticoid response"]])
  lic <- lapply(PR, function(n) unlist(ax[[n]]$licensed_3level_broad_classes))
  ACL <- c("Fibroblast", "Pericyte", "Ciliary_Muscle", "CB_NPCE")
  MOD <- c("Main model", "+ technical covariates", "+ covariates (no mito)")       # short strip titles (the long form is in the key of panel b)
  slug <- function(cl) gsub(" ", "_", cl)
  rd <- function(cl, mod) {
    d <- if (mod == MOD[1]) fread(file.path(AG, "c7_DE_age_all_classes.tsv"))[majorclass == cl]
         else fread(file.path(AG, "probe_sensitivity", slug(cl), if (mod == MOD[2]) "DE_age_with_MT.tsv" else "DE_age_no_MT.tsv"))
    stopifnot(nrow(d) > 5000); st <- sort(setNames(d$t, d$gene), decreasing = TRUE); st[!duplicated(names(st))] }
  res <- rbindlist(lapply(MOD, function(mod) rbindlist(lapply(ACL, function(cl) {
    st <- rd(cl, mod)
    use <- sets[vapply(names(sets), function(s) if (s %in% names(lic)) cl %in% lic[[s]] else cl %in% lic[["Glucocorticoid response"]], logical(1))]
    use <- lapply(use, intersect, names(st))
    set.seed(20261205)
    fg <- as.data.table(fgseaMultilevel(pathways = use, stats = st, minSize = 3, maxSize = 500, eps = 0, nproc = 1))
    fg[, `:=`(majorclass = cl, model = mod, leadingEdge = vapply(leadingEdge, paste, "", collapse = ","))]; fg }), fill = TRUE)), fill = TRUE)
  res[, q_BH := p.adjust(pval, "BH"), by = model]                       # BH inside each model over the 11 class x set tests
  wt(res, "S13g_outflow_programmes_age.tsv")
  rel13 <- fread(file.path(DREL, "S13g_outflow_programmes_age.tsv")); chk <- merge(res[, .(model, majorclass, pathway, ES, NES, size)], rel13[, .(model, majorclass, pathway, ES0 = ES, NES0 = NES, size0 = size)], by = c("model", "majorclass", "pathway"))
  stopifnot(nrow(chk) == nrow(rel13), nrow(chk) == nrow(res), all(chk$size == chk$size0), max(abs(chk$ES - chk$ES0)) < 1e-9); log$g_check <- list(rows = nrow(chk), largest_difference_of_NES_from_the_released_table = max(abs(chk$NES - chk$NES0)))
  stopifnot(log$g_check$largest_difference_of_NES_from_the_released_table < 0.05)
  res[, `:=`(cls = factor(unname(CLAB[majorclass]), levels = unname(CLAB[ACL])), set = factor(pathway, levels = rev(names(sets))), sig = q_BH < .05, model = factor(model, levels = MOD))]
  lim <- ceiling(max(abs(res$NES), na.rm = TRUE) * 2) / 2
  suppressPackageStartupMessages({ library(ComplexHeatmap); library(circlize) })
  SETS <- names(sets); key <- paste(rep(MOD, each = length(ACL)), rep(ACL, times = length(MOD)), sep = "|")
  cellv <- function(col) { m <- matrix(NA_real_, length(SETS), length(key), dimnames = list(SETS, key)); for (k in seq_len(nrow(res))) m[as.character(res$pathway[k]), paste(as.character(res$model[k]), res$majorclass[k], sep = "|")] <- res[[col]][k]; m }
  Mg <- cellv("NES"); Qg <- cellv("q_BH"); Ng <- cellv("size"); stopifnot(sum(!is.na(Mg)) == nrow(res), nrow(res) == 33)
  colnames(Mg) <- rep(unname(CLAB[ACL]), times = length(MOD)); colf <- colorRamp2(seq(-lim, lim, length.out = length(DIV)), DIV)
  lum <- function(hex) { v <- grDevices::col2rgb(hex) / 255; 0.2126 * v[1, ] + 0.7152 * v[2, ] + 0.0722 * v[3, ] }
  G_W <- as.numeric(Sys.getenv("FIGS13_G_W", "117.5")); G_H <- as.numeric(Sys.getenv("FIGS13_G_H", "38")); cwg <- 6.1; rhg <- 4.6
  htg <- Heatmap(Mg, name = "Age NES", col = colf, na_col = "#E6E8EB", cluster_rows = FALSE, cluster_columns = FALSE, use_raster = FALSE,
                 column_split = factor(rep(MOD, each = length(ACL)), levels = MOD), column_title_gp = gpar(fontsize = 5.2, fontfamily = "Arial"), column_gap = unit(1.3, "mm"),
                 row_names_side = "left", row_labels = sub("induced, ", "induced,\n", SETS), row_names_gp = gpar(fontsize = 5.1, fontfamily = "Arial", lineheight = 0.85), column_names_gp = gpar(fontsize = 5.1, fontfamily = "Arial"), column_names_rot = 35,
                 rect_gp = gpar(col = "white", lwd = 0.6), border = FALSE, width = unit(cwg * ncol(Mg), "mm"), height = unit(rhg * nrow(Mg), "mm"),
                 cell_fun = function(j, i, x, y, w, h, fill) { if (is.na(Mg[i, j])) return(invisible(NULL))
                   grid.text(mns(sprintf("%+.2f", Mg[i, j])), x, y, gp = gpar(fontsize = 5.0, fontfamily = "Arial", col = if (lum(fill) < 0.45) "#FFFFFF" else "#1A1A1A"))
                   if (isTRUE(Qg[i, j] < .05)) grid.rect(x, y, w - unit(0.55, "mm"), h - unit(0.55, "mm"), gp = gpar(col = "#111111", fill = NA, lwd = 0.9)) },
                 heatmap_legend_param = list(title = "Age NES", title_gp = gpar(fontsize = 5.4, fontfamily = "Arial", fontface = "plain"), labels_gp = gpar(fontsize = 5.0, fontfamily = "Arial"),
                                             at = c(-lim, 0, lim), labels = mns(format(c(-lim, 0, lim), trim = TRUE)), legend_height = unit(11, "mm"), grid_width = unit(1.9, "mm")))
  lgg <- list(Legend(labels = "q < 0.05", type = "grid", legend_gp = gpar(fill = "#FFFFFF"), border = "#111111", labels_gp = gpar(fontsize = 5.0, fontfamily = "Arial"), grid_height = unit(2.4, "mm"), grid_width = unit(3.0, "mm")),
              Legend(labels = "Not defined", type = "grid", legend_gp = gpar(fill = "#E6E8EB"), labels_gp = gpar(fontsize = 5.0, fontfamily = "Arial"), grid_height = unit(2.4, "mm"), grid_width = unit(3.0, "mm")))
  wt(data.table(gene_set = rep(SETS, times = length(key)), model = rep(sub("\\|.*$", "", key), each = length(SETS)), majorclass = rep(sub("^.*\\|", "", key), each = length(SETS)),
                NES = as.vector(Mg), q_BH = as.vector(Qg), genes_tested = as.vector(Ng), framed = as.vector(!is.na(Qg) & Qg < .05), printed = ifelse(is.na(as.vector(Mg)), "", sprintf("%+.2f", as.vector(Mg)))), "S13g_cells.tsv")
  save_r_panel(function() ComplexHeatmap::draw(htg, padding = unit(c(1, 1, 3.4, 1), "mm"), annotation_legend_list = lgg, merge_legend = TRUE, legend_gap = unit(2, "mm")), "SuppFig_13g", G_W, G_H, OUT,
               provenance = prov2("panel g"))
  log$g <- list(rows = res[, .(model, majorclass, pathway, size, NES, pval, q_BH)], framed = sum(Qg < .05, na.rm = TRUE))
}

lgf <- file.path(SRC, sprintf("SuppFig13_log_%s.json", paste(only, collapse = ""))); dir.create(SRC, showWarnings = FALSE, recursive = TRUE); tmp <- paste0(lgf, ".tmp", Sys.getpid())
jsonlite::write_json(log, tmp, auto_unbox = TRUE, pretty = TRUE, digits = NA, null = "null"); stopifnot(file.rename(tmp, lgf))
cat("SUPP 13 DONE:", paste(only, collapse = " "), "\n")
if (any(grepl("^failed_", names(log)))) { cat("FAILED PANELS:", paste(sub("^failed_", "", grep("^failed_", names(log), value = TRUE)), collapse = " "), "\n"); quit(status = 1) }
