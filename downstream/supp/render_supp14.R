#!/usr/bin/env Rscript
# Supplementary Fig. 14: full results for macula-periphery differences and cell-cell communication.
options(warn = 1)
HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(HERE, "..", "common", "lynkeus_common.R"))
ST <- "SuppFig_14"; SRC <- src_path(ST); OUT <- NULL; SCRIPT <- "supp/render_supp14.R"
D0 <- rel_path("analyses/figure_inputs/FigureS14/data"); D <- rel_path("analyses/figure_inputs/FigureS14/revision/data"); N8D <- rel_path("analyses/cell_communication/common_cell_types/data")
N3D <- rel_path("analyses/cell_communication/cellchat_per_donor/data")
LET <- letters[1:8]; want_l <- LET[vapply(LET, want, TRUE)]
PW <- list(); PH <- list(); for (k in LET) { s <- panel_size(paste0(ST, k)); PW[[k]] <- s[["W"]]; PH[[k]] <- s[["H"]] }
PROV <- list(); LOG <- list()
panel <- function(id, expr) tryCatch(expr, error = function(e) { cat(sprintf("PANEL %s FAILED: %s\n", id, conditionMessage(e))); LOG[[paste0("failed_", id)]] <<- conditionMessage(e) })
prov2 <- function(fn) list(script = SCRIPT, panel = fn)
wt <- function(d, n) { dir.create(SRC, showWarnings = FALSE, recursive = TRUE); tmp <- file.path(SRC, paste0(".", n, ".tmp")); fwrite(d, tmp, sep = "\t", na = "NA"); stopifnot(file.rename(tmp, file.path(SRC, n))) }
lwp <- function(pt) pt / (0.75 * .pt)
fmt <- function(v) format(v, big.mark = ",", trim = TRUE)
lum <- function(h) { v <- grDevices::col2rgb(h)[, 1] / 255; v <- ifelse(v <= 0.03928, v / 12.92, ((v + 0.055) / 1.055)^2.4); sum(c(0.2126, 0.7152, 0.0722) * v) }
legible <- function(h) { o <- h; for (a in seq(1, 0.30, by = -0.05)) { o <- blend_hex(h, a, bg = "#111111"); if (lum(o) <= 0.13) break }; o }
BR <- EYE_BROAD19_COL; TYPEC <- EYE_BC_TYPE_COL; REG <- EYE_REGION_COL; MAC <- REG[["macula"]]; PER <- REG[["periphery"]]; DIV <- eye_ramp("ramp_diverging")
CK0 <- fromJSON(file.path(D0, "panel_checks.json"), simplifyVector = FALSE); CKR <- fromJSON(file.path(D, "panel_checks.json"), simplifyVector = FALSE)
NODE_ORDER <- c("Rod", "Cone", "HC", "rod bipolar cell", "diffuse bipolar 4 cell", "invaginating midget bipolar cell", "giant bipolar cell", "diffuse bipolar 1 cell", "diffuse bipolar 2 cell",
                "diffuse bipolar 3a cell", "diffuse bipolar 3b cell", "flat midget bipolar cell", "AC", "MG", "Astrocyte")                                    # the 15 evaluable cell types, order of Fig. 7d
GRP15 <- c("Rod", "Cone", "HC", "RB", "DB4", "IMB", "GB", "DB1", "DB2", "DB3a", "DB3b", "FMB", "AC", "MG", "Astrocyte")                                      # the same 15 as they are named in the CellChat objects (code/fig7/render_fig7.R)
BC_KEY <- c(RB = "RB", DB4 = "DB4a", IMB = "IMB", GB = "GB", DB1 = "DB1", DB2 = "DB2", DB3a = "DB3a", DB3b = "DB3b", FMB = "FMB")
GCOL <- stats::setNames(vapply(GRP15, function(g) if (g %in% names(BC_KEY)) eye_col("bc_type", BC_KEY[[g]]) else eye_col("broad19", g), ""), GRP15)        # colours of main Fig. 7
th14 <- theme_eye() + theme(axis.line = element_line(linewidth = .3), axis.ticks = element_line(linewidth = .25), axis.text = element_text(size = 5.0, colour = "#202020"), axis.title = element_text(size = 5.4),
                            legend.text = element_text(size = 5.0), legend.title = element_text(size = 5.0), legend.key.size = unit(2.4, "mm"), panel.grid = element_blank())

if ("a" %in% want_l) panel("a", {
  suppressPackageStartupMessages(library(ggbeeswarm))
  W <- PW[["a"]]; H <- PH[["a"]]
  f <- fread(file.path(D0, "s14a_family16.tsv")); dd <- fread(file.path(D0, "s14a_deltas.tsv")); rows <- f$group_id; stopifnot(nrow(f) == 16, identical(rows, unlist(CK0$a_rows)), all(dd$group_id %in% rows))
  typ <- sub("^BC:", "", rows); labs <- ifelse(rows == "BC", "All bipolar cells", ifelse(rows == "MG", "MG (sterol programme)", typ))
  col <- unname(ifelse(rows == "BC", BR[["BC"]], ifelse(rows == "MG", BR[["MG"]], TYPEC[typ]))); stopifnot(!anyNA(col), !anyDuplicated(labs)); ev <- f$status == "EVALUABLE"
  fq <- function(q) ifelse(!is.finite(q), "–", ifelse(q < 0.001, "<0.001", ifelse(q < 0.1, sprintf("%.3f", q), sprintf("%.2f", q))))
  lev <- rev(labs); f[, `:=`(lab = factor(labs, lev), col = col, ev = ev)]; dd[, lab := factor(labs[match(group_id, rows)], lev)]
  nd <- dd[, .N, by = lab]; f[, drawn := nd$N[match(lab, nd$lab)]]; f[is.na(drawn), drawn := 0L]; stopifnot(all(f[ev == TRUE]$drawn == f[ev == TRUE]$n_donor))      # every tested row shows all its donors
  for (g in rows[ev]) stopifnot(abs(mean(dd[group_id == g]$delta) - f[group_id == g]$estimate) < 1e-5)                                                     # the mean of the points is the estimate of the table
  f[, `:=`(ylab = sprintf("%s (%d)", as.character(lab), n_donor), qtxt = ifelse(ev, fq(q_BH), "n < 3"))]; setorder(f, lab)
  XL <- range(c(dd$delta, f$ci_low, f$ci_high), na.rm = TRUE) + c(-0.03, 0.03); n <- nrow(f)
  pc <- stats::setNames(blend_hex(f$col, 0.80), as.character(f$lab)); tc <- ifelse(as.character(f$lab) %in% c("All bipolar cells", "MG (sterol programme)"), "#202020", vapply(f$col, legible, ""))
  CWq <- text_w("<0.001", 5); RM <- 1.8 + CWq + 0.6
  base_a <- ggplot(dd, aes(x = delta, y = lab)) +
    geom_vline(xintercept = 0, colour = "#8C8C8C", linewidth = lwp(0.4), linetype = "22") +
    (if (identical(as.character(f$lab)[1], "MG (sterol programme)")) geom_hline(yintercept = 1.5, colour = "#D0D0D0", linewidth = lwp(0.3))) +      # under it: the one row of the family that is not a bipolar type
    ggbeeswarm::geom_quasirandom(aes(colour = lab), orientation = "y", width = 0.30, size = 0.55, stroke = 0) +
    geom_linerange(data = f[ev == TRUE], aes(xmin = ci_low, xmax = ci_high, y = lab), colour = "#202020", linewidth = 0.45, inherit.aes = FALSE) +
    geom_point(data = f[ev == TRUE], aes(x = estimate, y = lab), shape = 23, fill = "#FFFFFF", colour = "#111111", size = 1.25, stroke = 0.4, inherit.aes = FALSE) +
    scale_colour_manual(values = pc, guide = "none") + scale_x_continuous(labels = ticks) +
    scale_y_discrete(limits = levels(f$lab), labels = stats::setNames(f$ylab, as.character(f$lab)), expand = expansion(add = 0.65)) +
    labs(x = "Macula − periphery, per donor", y = NULL) + coord_cartesian(xlim = XL, clip = "off") +
    th14 + theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(), axis.text.y = element_text(size = 5.2, colour = tc), plot.margin = margin(3.0 + 2.6, RM, 0.6, 0.8, "mm"))
  pm <- facet_mm(base_a, W, H); ux <- diff(XL) / pm[1]; xq <- XL[2] + (1.8 + CWq / 2) * ux; hy <- n + 0.65 + 1.8 * (n + 0.3) / pm[2]
  pa <- base_a + annotate("text", x = xq, y = seq_len(n), label = f$qtxt, hjust = 0.5, vjust = 0.5, family = "Arial", size = 5.0 / .pt, colour = ifelse(f$ev, "#111111", "#8C8C8C")) +
    annotate("text", x = xq, y = hy, label = "q", hjust = 0.5, vjust = 0.5, family = "Arial", size = 5.0 / .pt, colour = "#111111") +
    annotate("text", x = XL[1] - 1.0 * ux, y = hy, label = "(n), donors", hjust = 1, vjust = 0.5, family = "Arial", size = 5.0 / .pt, colour = "#555555")
  wt(f[order(-as.integer(lab)), .(row = as.character(lab), row_from_bottom = as.integer(lab), donors = n_donor, mean_difference = estimate, ci_low, ci_high, q = q_BH, tested = ev, q_as_printed = qtxt)], "SuppFig_14a_tests.tsv")
  wt(dd[, .(row = as.character(lab), donor_id, difference = delta)], "SuppFig_14a_donors.tsv")
  PROV$a <- prov2("panel a")
  save_r_panel(pa, "SuppFig_14a", W, H, OUT, provenance = PROV$a)
})

if ("b" %in% want_l) panel("b", {
  suppressPackageStartupMessages({ library(ComplexHeatmap); library(circlize) })
  W <- PW[["b"]]; H <- PH[["b"]]
  s <- fread(file.path(D0, "s14b_subgroups.tsv"), colClasses = list(character = "number")); setorderv(s, "order"); d <- fread(file.path(D0, "s14b_deltas.tsv")); stopifnot(nrow(s) == 28, !anyDuplicated(d[, .(donor_id, lynBC_id)]), all(d$lynBC_id %in% s$lynBC_id))
  don <- sort(unique(d$donor_id)); M <- matrix(NA_real_, length(don), 28, dimnames = list(don, s$lynBC_id)); M[cbind(match(d$donor_id, don), match(d$lynBC_id, s$lynBC_id))] <- d$delta
  dmn <- rowMeans(M, na.rm = TRUE); o <- order(-dmn); M <- M[o, , drop = FALSE]; dmn <- dmn[o]; nd <- nrow(M)
  v <- stats::quantile(abs(M), 0.98, na.rm = TRUE, names = FALSE); ev <- s$status == "EVALUABLE"; sig <- ev & !is.na(s$q_BH) & s$q_BH < 0.05
  stopifnot(abs(v - CK0$b_vmax) < 1e-9, nd == CK0$b_n_donors, sum(sig) == CK0[["b_q_lt_0.05"]], sum(ev & s$ci_low > 0, na.rm = TRUE) == CK0$b_ci_above_0)
  SGC <- eye_subgroup_colours(stats::setNames(s$type, s$lynBC_id), s$lynBC_id)
  colf <- circlize::colorRamp2(seq(-v, v, length.out = length(DIV)), DIV); gp5 <- function(...) gpar(fontsize = 5, fontfamily = "Arial", ...)
  yl <- range(c(0, s$ci_low, s$ci_high), na.rm = TRUE) + c(-0.02, 0.02); ytk <- c(0, floor(max(s$ci_high, na.rm = TRUE) * 10) / 10); xl <- range(c(0, dmn)) + c(-0.02, 0.02)
  est <- s$estimate; lo <- s$ci_low; hi <- s$ci_high; pcol <- ifelse(sig, MAC, "#9E9E9E")
  top_fun <- AnnotationFunction(fun = function(index, k, n) {
    pushViewport(viewport(xscale = c(0.5, length(index) + 0.5), yscale = yl)); x <- seq_along(index); e <- ev[index]
    grid.segments(unit(0.5, "native"), unit(0, "native"), unit(length(index) + 0.5, "native"), unit(0, "native"), gp = gpar(col = "#8C8C8C", lwd = 0.7, lty = "32"))
    if (any(e)) { grid.segments(unit(x[e], "native"), unit(lo[index][e], "native"), unit(x[e], "native"), unit(hi[index][e], "native"), gp = gpar(col = "#202020", lwd = 0.9))
      grid.points(unit(x[e], "native"), unit(est[index][e], "native"), pch = 16, size = unit(1.05, "mm"), gp = gpar(col = pcol[index][e])) }
    if (any(!e)) grid.points(unit(x[!e], "native"), unit(rep(0, sum(!e)), "native"), pch = 4, size = unit(0.9, "mm"), gp = gpar(col = "#9E9E9E", lwd = 0.7))
    if (k == 1) grid.yaxis(at = ytk, label = ticks(ytk), gp = gp5(col = "#292929", lwd = 0.6))
    popViewport() }, var_import = list(yl = yl, ev = ev, lo = lo, hi = hi, est = est, pcol = pcol, ytk = ytk, gp5 = gp5, ticks = ticks), n = 28, subsettable = TRUE, which = "column", height = unit(8, "mm"))
  right_fun <- AnnotationFunction(fun = function(index, k, n) {                                                                        # donor mean over the subgroups
    pushViewport(viewport(xscale = xl, yscale = c(0.5, length(index) + 0.5))); y <- rev(seq_along(index))
    grid.segments(unit(0, "native"), unit(0.5, "native"), unit(0, "native"), unit(length(index) + 0.5, "native"), gp = gpar(col = "#8C8C8C", lwd = 0.7, lty = "32"))
    grid.points(unit(dmn[index], "native"), unit(y, "native"), pch = 16, size = unit(0.95, "mm"), gp = gpar(col = "#3A3A3A"))
    if (k == n) grid.xaxis(at = 0, label = "0", gp = gp5(col = "#292929", lwd = 0.6))
    popViewport() }, var_import = list(xl = xl, dmn = dmn, gp5 = gp5), n = nd, subsettable = TRUE, which = "row", width = unit(5, "mm"))
  cw <- 2.5; rh <- (H - 3.4 - 8 - 1.0 - max(text_w(s$label, 5)) - 3.4) / nd; stopifnot(rh >= 1.1)
  MM <- M; colnames(MM) <- s$label; rownames(MM) <- NULL
  ht <- Heatmap(MM, name = "Δ score", col = colf, na_col = "#F0F0F0", cluster_rows = FALSE, cluster_columns = FALSE, use_raster = FALSE, rect_gp = gpar(col = NA), border = FALSE,
                top_annotation = HeatmapAnnotation("Mean,\n95% CI" = top_fun, annotation_name_side = "left", annotation_name_gp = gp5(col = "#555555", lineheight = 0.9), annotation_name_offset = unit(5.2, "mm"), annotation_name_rot = 0),
                right_annotation = rowAnnotation("Donor\nmean" = right_fun, annotation_name_side = "top", annotation_name_gp = gp5(col = "#555555", lineheight = 0.9), annotation_name_rot = 0),
                show_row_names = FALSE, row_title = sprintf("%d donors (ordered by mean)", nd), row_title_gp = gp5(), column_names_gp = gpar(fontsize = 5, fontfamily = "Arial", col = vapply(unname(SGC[s$lynBC_id]), legible, "")),
                column_names_rot = 90, width = unit(28 * cw, "mm"), height = unit(nd * rh, "mm"),
                heatmap_legend_param = list(title = "Δ score", at = c(-v, 0, v), labels = c(mns(sprintf("%.2f", -v)), "0", sprintf("%.2f", v)), title_gp = gp5(), labels_gp = gp5(), legend_height = unit(14, "mm"), grid_width = unit(1.8, "mm")))
  lg <- list(Legend(labels = c("q < 0.05", "q ≥ 0.05"), type = "points", pch = 16, size = unit(1.05, "mm"), legend_gp = gpar(col = c(MAC, "#9E9E9E")), labels_gp = gp5(), grid_height = unit(2.3, "mm"), grid_width = unit(2.3, "mm"), background = "#FFFFFF"))
  if (any(!ev)) lg <- c(lg, list(Legend(labels = "Not tested", type = "points", pch = 4, size = unit(0.9, "mm"), legend_gp = gpar(col = "#9E9E9E"), labels_gp = gp5(), grid_height = unit(2.3, "mm"), grid_width = unit(2.3, "mm"), background = "#FFFFFF")))
  if (anyNA(M)) lg <- c(lg, list(Legend(labels = "No pair", type = "grid", legend_gp = gpar(fill = "#F0F0F0"), labels_gp = gp5(), grid_height = unit(2.3, "mm"), grid_width = unit(2.3, "mm"))))
  wt(data.table(donor = rep(rownames(M), 28), donor_row_from_top = rep(seq_len(nd), 28), subgroup = rep(s$label, each = nd), difference = as.vector(M)), "SuppFig_14b_cells.tsv")
  wt(s[, .(subgroup = label, donors = n_donor, mean_difference = estimate, ci_low, ci_high, q = q_BH, tested = status == "EVALUABLE")], "SuppFig_14b_subgroups.tsv"); wt(data.table(donor = rownames(M), row_from_top = seq_len(nd), donor_mean = dmn), "SuppFig_14b_donor_means.tsv")
  PROV$b <- prov2("panel b")
  save_r_panel(function() ComplexHeatmap::draw(ht, padding = unit(c(0.8, 0.8, 3.4, 0.8), "mm"), annotation_legend_list = lg, merge_legend = TRUE, legend_gap = unit(2, "mm")), "SuppFig_14b", W, H, OUT, provenance = PROV$b)
})

if ("c" %in% want_l) panel("c", {
  suppressPackageStartupMessages(library(ggrepel))
  W <- PW[["c"]]; H <- PH[["c"]]
  de <- fread(file.path(D0, "s14c_edger.tsv")); de[, `:=`(sig = as.logical(as.character(display_significant)), fo = as.logical(as.character(foreign)), row = seq_len(.N))]
  pick <- function(sgn) { q <- de[sig == TRUE & fo == FALSE & sign(logFC) == sgn][order(FDR, row)][1:6]; q[order(-logFC)] }
  lm <- pick(1); lp <- pick(-1); stopifnot(identical(c(lm$gene, lp$gene), unlist(CK0$c_labels)))
  n_up <- de[sig == TRUE & logFC > 0, .N]; n_dn <- de[sig == TRUE & logFC < 0, .N]; stopifnot(n_up == CK0$c_n_up, n_dn == CK0$c_n_dn, nrow(de) == 14916)
  KEYS <- c(sprintf("Macula-high (%s)", fmt(n_up)), sprintf("Periphery-high (%s)", fmt(n_dn)), "Neighbouring-type enriched", "FDR ≥ 0.05")
  de[, key := factor(ifelse(!sig, KEYS[4], ifelse(logFC > 0, KEYS[1], KEYS[2])), KEYS)]; L <- rbind(lm, lp); L[, key := factor(ifelse(logFC > 0, KEYS[1], KEYS[2]), KEYS)]
  XL <- c(min(de$logCPM) - 0.3, max(de$logCPM) + 0.3); yr <- range(c(de$logFC, 0)); YL <- yr + c(-1, 1) * 0.05 * diff(yr)
  gw <- max(systemfonts::string_width(L$gene, family = "Arial", italic = TRUE, size = 5, res = 2540) / 100); PWm <- W - 9.5 - gw - 3.4; XR <- XL[2] + diff(XL) * (gw + 3.0) / PWm    # room at the right for the column of names
  KC <- stats::setNames(c(blend_hex(MAC, 0.7), blend_hex(PER, 0.7), "#7F7F7F", "#C8C8C8"), KEYS)
  pcv <- ggplot(de, aes(logCPM, logFC)) +
    geom_point(data = de[sig == FALSE], aes(colour = key), size = 0.28, stroke = 0, shape = 16, show.legend = TRUE) +                 # show.legend: the key also carries the entry of the open rings, which no layer maps
    geom_point(data = de[sig == TRUE & fo == FALSE], aes(colour = key), size = 0.42, stroke = 0, shape = 16) +
    geom_point(data = de[sig == TRUE & fo == TRUE], aes(colour = I(blend_hex(ifelse(logFC > 0, MAC, PER), 0.55))), shape = 21, fill = NA, size = 0.42, stroke = 0.18, show.legend = FALSE) +
    geom_hline(yintercept = 0, colour = "#999999", linewidth = lwp(0.4), linetype = "11") +
    ggrepel::geom_text_repel(data = L, aes(label = gene, colour = I(ifelse(logFC > 0, MAC, PER))), fontface = "italic", size = 5 / .pt, family = "Arial", nudge_x = XL[2] + 0.04 * diff(XL) - L$logCPM, direction = "y", hjust = 0,
                             segment.size = 0.2, segment.colour = "#AAAAAA", min.segment.length = 0, box.padding = 0.10, point.padding = 0.1, force = 0.6, max.overlaps = Inf, seed = 14, xlim = c(XL[2], NA), ylim = YL, show.legend = FALSE) +
    geom_point(data = L, aes(fill = I(blend_hex(ifelse(logFC > 0, MAC, PER), 0.7))), shape = 21, colour = "#202020", size = 0.9, stroke = 0.28, show.legend = FALSE) +
    scale_colour_manual(values = KC, limits = KEYS, name = NULL) + scale_x_continuous(breaks = function(l) { b <- scales::breaks_extended(5)(XL); b[b >= XL[1] & b <= XL[2]] }, labels = ticks) + scale_y_continuous(labels = ticks) +
    coord_cartesian(xlim = c(XL[1], XR), ylim = YL, expand = FALSE, clip = "off") + labs(x = "Mean expression (log CPM)", y = "Macula − periphery\n(log2 fold change)") +
    th14 + theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(0.6, "mm"), legend.key.spacing.y = unit(0, "mm"), legend.key.spacing.x = unit(1.2, "mm"), axis.title.x = element_text(hjust = 0.3)) +
    guides(colour = guide_legend(nrow = 2, byrow = TRUE, override.aes = list(shape = c(16, 16, 21, 16), size = c(1.3, 1.3, 1.0, 1.3), stroke = c(0, 0, 0.3, 0))))
  wt(de[sig == TRUE, .(gene, mean_expression_log_cpm = logCPM, log2_fold_change = logFC, FDR, neighbouring_type_enriched = fo, named_in_the_panel = gene %in% L$gene)], "SuppFig_14c_significant_genes.tsv")
  PROV$c <- prov2("panel c")
  save_r_panel(pcv, "SuppFig_14c", W, H, OUT, provenance = PROV$c)
})

if ("d" %in% want_l) panel("d", {
  suppressPackageStartupMessages({ library(CellChat); library(ComplexHeatmap) }); source(file.path(CODE, "supp", "helpers_cellchat.R"))
  W <- PW[["d"]]; H <- PH[["d"]]
  merged <- readRDS(file.path(N3D, "cellchat_merged_common.rds")); grp <- levels(merged@idents$joint); stopifnot(identical(grp, GRP15), identical(names(merged@net), c("Periphery", "Macula")))
  ed <- fread(file.path(D, "s14f_edges.tsv")); nodes <- fread(file.path(D, "s14_nodes.tsv")); short <- stats::setNames(nodes$short, nodes$node)
  stopifnot(setequal(NODE_ORDER, nodes$node), identical(unname(short[NODE_ORDER]), GRP15), all(ed$source %in% NODE_ORDER), all(ed$target %in% NODE_ORDER), all(ed$n_donors >= 5))
  t8 <- fread(file.path(N8D, "network_paired_edges_common.tsv")); m8 <- t8[ed, on = c("source", "target")]; dchk <- max(abs(ed$diff - (m8$macula_mean - m8$periphery_mean))); stopifnot(dchk < 1e-12)
  DM <- merged@net[[2]]$weight - merged@net[[1]]$weight; stopifnot(identical(rownames(DM), GRP15), identical(colnames(DM), GRP15))
  TAB <- matrix(0, 15, 15, dimnames = list(GRP15, GRP15)); TAB[cbind(match(short[ed$source], GRP15), match(short[ed$target], GRP15))] <- ed$diff; fchk <- max(abs(DM - TAB)); stopifnot(fchk < 1e-9)      # the function draws the table
  v <- max(abs(ed$diff)); stopifnot(abs(v - CKR$f_vmax) < 1e-12, nrow(ed) == CKR$f_n_edges, sum(ed$diff > 0) == CKR$f_macula_higher)
  at <- c(ceiling(min(DM) * 100) / 100, 0, floor(max(DM) * 100) / 100); cm <- min(2.3, (W - 33.5) / 15, (H - 27.5) / 15)
  ht <- suppressMessages(netVisual_heatmap_eye(merged, comparison = c(1, 2), measure = "weight", color.use = unname(GCOL[GRP15]), color.heatmap = c(PER, MAC), title.name = "Targets (receiver)", font.size = 5, font.size.title = 5.4,
                                               row.title = "Sources (sender)", legend.name.use = "Δ flow", cell.mm = cm, bar.mm = 4, legend.at = at, legend.labels = mns(format(at, trim = TRUE))))
  wt(ed[, .(sender = short[source], receiver = short[target], donors = n_donors, macula_mean, periphery_mean, difference = diff)], "SuppFig_14d_cells.tsv")
  wt(data.table(cell_type = GRP15, sum_of_absolute_differences_as_sender = rowSums(abs(DM)), sum_of_absolute_differences_as_receiver = colSums(abs(DM))), "SuppFig_14d_bars.tsv")
  PROV$d <- prov2("panel d")
  save_r_panel(function() ComplexHeatmap::draw(ht, padding = unit(c(0.6, 0.6, 3.4, 0.6), "mm")), "SuppFig_14d", W, H, OUT, provenance = PROV$d)
})

SCRIPT <- "supp/render_supp14.R"
Sys.setenv(S14_R_ONLY = paste(c(c(f = "d", e = "e")[intersect(c("e", "f"), want_l)], "none"), collapse = "+"), S14_D_W = PW[["f"]], S14_E_W = PW[["e"]])
vchk <- function(a, b) max(abs(as.numeric(a) - as.numeric(b)), na.rm = TRUE)
stopifnot_na <- function(a, b) stopifnot(identical(is.na(as.numeric(a)), is.na(as.numeric(b))))
rd <- function(n) fread(file.path(D, n))
prov <- function(fn) list(script = SCRIPT, panel = fn)
REG <- eye_set("region"); BR <- eye_set("broad19"); TYPEC <- eye_set("bc_type")
regcol <- c(macula = REG[["macula"]], periphery = REG[["periphery"]])
mins <- function(z) gsub("-", "−", format(z, trim = TRUE))
base_theme <- theme_eye() +
  theme(axis.line = element_line(linewidth = .3), axis.ticks = element_line(linewidth = .25), axis.text = element_text(size = 5.0, colour = "#202020"),
        axis.title = element_text(size = 5.4), legend.text = element_text(size = 5.0), legend.title = element_text(size = 5.0),
        legend.key.size = unit(2.4, "mm"), panel.grid = element_blank())
only <- strsplit(Sys.getenv("S14_R_ONLY", "d+e+g"), "[,+]")[[1]]
CK <- list()
safe <- function(expr) tryCatch(expr, error = function(e) { cat("PANEL FAIL:", conditionMessage(e), "\n"); quit(status = 2) })
H3 <- PH[["f"]]
pw <- rd("s14d_pathways.tsv")
s8 <- fread(file.path(N8D, "pathway_paired_summary_common.tsv")); s8 <- s8[match(pw$feature, s8$feature)]
CK$value_check_f <- max(vapply(c("macula_mean", "periphery_mean", "effect", "ci95_lo", "ci95_hi", "q_BH", "n_donors"),
                               function(cl) vchk(pw[[cl]], s8[[cl]]), 0))
stopifnot(nrow(pw) == 31, !anyNA(s8$feature), CK$value_check_f < 1e-12)
pw[, spans := ci_spans_0 %in% c(TRUE, "True")]
pw[, call := fifelse(is.finite(q_BH) & q_BH < .05, fifelse(effect > 0, "macula", "periphery"), "ns")]
pw <- pw[order(rel_effect, feature)]
PW_ORDER <- pw$feature                                                       # shared row order of d and g

if ("d" %in% only) safe({
  lim <- 2.15
  pw[, y := seq_len(.N)]
  pw[, lo := pmax(rel_lo, -lim)]; pw[, hi := pmin(rel_hi, lim)]
  fills <- c(macula = REG[["macula"]], periphery = REG[["periphery"]], ns = "#BDBDBD")
  lines <- c(macula = REG[["macula"]], periphery = REG[["periphery"]], ns = "#9E9E9E")
  pD <- ggplot(pw, aes(y = y)) +
    geom_vline(xintercept = 0, linetype = "22", linewidth = .3, colour = "#8C8C8C") +
    geom_linerange(aes(xmin = lo, xmax = hi, colour = call), linewidth = .45) +
    geom_point(aes(x = rel_effect, fill = call, shape = spans), size = 1.25, stroke = .3, colour = "#252525") +
    scale_fill_manual(values = fills, breaks = c("macula", "periphery", "ns"), labels = c("q < 0.05, macula", "q < 0.05, periphery", "q ≥ 0.05"), name = NULL) +
    scale_shape_manual(values = c(`FALSE` = 21, `TRUE` = 23), breaks = c("FALSE", "TRUE"), labels = c("Interval excludes 0", "Interval spans 0"), name = NULL) +
    scale_colour_manual(values = lines, guide = "none") +
    scale_y_continuous(breaks = pw$y, labels = pw$feature, expand = expansion(add = .6),
                       sec.axis = sec_axis(~ ., breaks = pw$y, labels = pw$n_donors, name = "n")) +
    scale_x_continuous(limits = c(-lim, lim), breaks = c(-2, -1, 0, 1, 2), labels = mins, oob = scales::squish) +
    labs(x = "Macula − periphery, relative to mean flow", y = NULL) + base_theme +
    theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(), axis.title.y.right = element_text(size = 5.0, angle = 0, vjust = 1),
          legend.position = "bottom", legend.box = "vertical", legend.spacing.y = unit(0, "mm"), legend.margin = margin(0, 0, 0, 0),
          legend.box.margin = margin(-1, 0, 0, -8)) +
    guides(fill = guide_legend(order = 1, nrow = 1, override.aes = list(shape = 21, size = 1.4)),
           shape = guide_legend(order = 2, nrow = 1, override.aes = list(fill = "#FFFFFF", size = 1.4)))
  save_r_panel(pD, "SuppFig_14f", as.numeric(Sys.getenv("S14_D_W", "60")), H3, OUT,
               provenance = prov("panel f"))
  CK$d <- list(spans_and_q05 = pw[spans & call != "ns", feature], q05 = pw[call != "ns", feature], clipped = pw[rel_lo < -lim | rel_hi > lim, feature],
               outside_bh_family = pw[n_nonzero_differences < 10, feature])
  stopifnot(setequal(pw[call != "ns", feature], c("FGF", "EGF", "HGF", "SLIT", "GDF", "NT", "IGF", "PTPR", "PTN")))
})

H3 <- PH[["e"]]                                                             # height of the ranked pairs
if ("e" %in% only) safe({
  lr <- rd("s14e_pairs.tsv")
  l8 <- fread(file.path(N8D, "lr_paired_summary_common.tsv")); l8 <- l8[match(lr$feature, l8$feature)]
  CK$value_check_g <- max(vapply(c("fraction_macula", "effect", "q_BH", "n_donors"), function(cl) vchk(lr[[cl]], l8[[cl]]), 0))
  stopifnot(nrow(lr) == 146, !anyNA(l8$feature), CK$value_check_g < 1e-12, sum(lr$q_BH < .05, na.rm = TRUE) == 23)
  e_ <- new.env(); utils::data("CellChatDB.human", package = "CellChat", envir = e_)
  dbi <- e_$CellChatDB.human$interaction
  lr[, pathway := unname(setNames(dbi$pathway_name, dbi$interaction_name)[feature])]
  lr <- lr[order(-fraction_macula, feature)]; lr[, rank := seq_len(.N)]; n <- nrow(lr)
  lr[, sig := is.finite(q_BH) & q_BH < .05]
  lr[, dir := fifelse(fraction_macula > .5, "macula", "periphery")]
  lr[, label := vapply(strsplit(feature, "_"), function(z) paste0(z[1], "–", paste(z[-1], collapse = "/")), "")]
  hm <- lr[sig & dir == "macula"][order(rank)]; hp <- lr[sig & dir == "periphery"][order(rank)]
  W_E <- as.numeric(Sys.getenv("S14_E_W", "54"))
  a_ <- (nrow(hm) - 1) * 2.05 / (H3 - 14); b_ <- 1.3 / (H3 - 14)          # room above 1 so the lowest macula label clears 0.5
  ytop <- max(1.06, (0.52 + 0.06 * (a_ + b_)) / (1 - a_ - b_) + 0.005)
  upm <- (ytop + 0.06) / (H3 - 14)                                          # data units per mm (plot ~ H3 - 14 mm tall)
  rpm <- n * 1.04 / (W_E - 13)                                              # ranks per mm (plot ~ W - 13 mm wide)
  step <- 2.05 * upm
  wr <- function(s) nchar(s) * 1.25 * rpm                                   # label width in ranks (1.25 mm per character)
  ylab_m <- ytop - 0.02 - step * (seq_len(nrow(hm)) - 1)
  stopifnot(min(ylab_m) - 1.1 * upm > 0.5)                                  # clear of the dashed 0.5 line
  xc <- max(max(hm$rank) + 0.04 * n, n * 1.02 - max(wr(hm$label)))
  while (any(lr$fraction_macula[lr$rank >= xc] > min(ylab_m) - 1.2 * upm)) xc <- xc + 1
  hm[, `:=`(lx = xc, ly = ylab_m, hj = 0)]
  # periphery pairs: one right-aligned column in the empty lower left, from the bottom up in reverse rank order
  ylab_p <- -0.04 + step * (seq_len(nrow(hp)) - 1)
  xp <- min(min(hp$rank) - 0.04 * n, 1 - 0.02 * n + max(wr(hp$label)))
  while (any(lr$fraction_macula[lr$rank <= xp] < max(ylab_p) + 1.2 * upm)) xp <- xp - 1
  hp <- hp[order(-rank)]; hp[, `:=`(lx = xp, ly = ylab_p, hj = 1)]
  xmax <- max(n * 1.02, xc + max(wr(hm$label)) + 1); xmin <- min(1 - 0.02 * n, xp - max(wr(hp$label)) - 1)
  hh <- rbind(hm, hp)
  pE <- ggplot(lr, aes(rank, fraction_macula)) +
    geom_hline(yintercept = .5, linetype = "22", colour = "#8C8C8C", linewidth = .3) +
    geom_segment(data = hh, aes(x = rank, y = fraction_macula, xend = lx + ifelse(hj == 0, -0.012, 0.012) * n, yend = ly), colour = "#AAAAAA", linewidth = .2) +
    geom_point(data = lr[!(sig)], colour = "#BDBDBD", size = .5, stroke = 0) +
    geom_point(data = hh, aes(colour = dir), size = .9, stroke = 0, show.legend = FALSE) +
    geom_text(data = hh, aes(lx, ly, label = label, hjust = hj, colour = dir), size = 5.0 / .pt, family = "Arial", show.legend = FALSE) +
    scale_colour_manual(values = regcol) +
    scale_x_continuous(breaks = c(1, 50, 100, n), limits = c(xmin, xmax), expand = expansion(0)) +
    scale_y_continuous(limits = c(-0.06, ytop), breaks = c(0, .25, .5, .75, 1), labels = c("0", "0.25", "0.5", "0.75", "1")) +
    labs(x = "Ligand–receptor pair, ranked by macula share", y = "Macula share of paired flow") + base_theme
  save_r_panel(pE, "SuppFig_14e", as.numeric(Sys.getenv("S14_E_W", "54")), H3, OUT,
               provenance = prov("panel e"))
  CK$e <- list(n = n, q05_macula = hm$label, q05_periphery = hp$label, unmapped_pathway = sum(is.na(lr$pathway)), label_x = c(xc, xp), xlim = c(xmin, xmax))
  wt(lr[, .(feature, label, pathway, rank, fraction_macula, effect, ci95_lo, ci95_hi, q_BH, sig)], "SuppFig_14e_pairs_ranked.tsv")
})

if ("g" %in% want_l) panel("g", {
  W <- PW[["g"]]; H <- PH[["g"]]
  h <- fread(file.path(D, "s14h_donor_flows.tsv")); pw0 <- fread(file.path(D, "s14d_pathways.tsv")); feats <- c("NT", "FGF", "PTPR", "SLIT")
  f8 <- fread(file.path(N8D, "feature_paired_values_common.tsv"))[family == "pathway"]; m8 <- f8[h, on = c("feature", "donor_id")]; vchk1 <- max(abs(h$macula - m8$macula), abs(h$periphery - m8$periphery))
  s8g <- fread(file.path(N8D, "pathway_paired_summary_common.tsv")); a <- pw0[match(feats, feature)]; b <- s8g[match(feats, feature)]; cchk <- max(abs(a$ci95_lo - b$ci95_lo), abs(a$ci95_hi - b$ci95_hi), abs(a$q_BH - b$q_BH)); stopifnot(vchk1 < 1e-12, cchk < 1e-12, all(a$q_BH < 0.05))
  SUP <- c("-1" = "⁻¹", "-2" = "⁻²", "-3" = "⁻³"); out <- list(); long <- list()
  for (ft in feats) { g <- h[feature == ft]; sc <- 10^floor(log10(max(g$macula, g$periphery))); ex <- as.integer(round(log10(sc))); stopifnot(ex %in% c(-1, -2, -3))
    nm <- sum(g$effect > 0); r <- pw0[feature == ft]; sp <- as.logical(as.character(r$ci_spans_0)); stopifnot(nrow(g) == CKR$h[[ft]]$n, nm == CKR$h[[ft]]$macula_higher, abs(sc - CKR$h[[ft]]$scale) < 1e-12)
    strip <- sprintf("%s (×10%s)", ft, SUP[[as.character(ex)]])
    long[[ft]] <- rbind(data.table(pathway = ft, strip = strip, donor_id = g$donor_id, region = "P", v = g$periphery / sc), data.table(pathway = ft, strip = strip, donor_id = g$donor_id, region = "M", v = g$macula / sc))
    out[[ft]] <- list(donors = nrow(g), higher_in_the_macula = nm, scale = sc, interval = c(r$ci95_lo, r$ci95_hi), q = r$q_BH, interval_spans_0 = sp) }
  long <- rbindlist(long); long[, `:=`(region = factor(region, c("P", "M")), strip = factor(strip, unique(strip)))]
  pg <- ggplot(long, aes(region, v)) +
    geom_boxplot(aes(fill = region), outlier.shape = NA, linewidth = 0.25, width = 0.52, colour = "#444444") +
    geom_line(aes(group = donor_id), colour = "#9AA3AB", linewidth = 0.18) +
    geom_point(aes(colour = region), size = 0.75, stroke = 0) +
    facet_wrap(~ strip, nrow = 1, scales = "free_y") +
    scale_fill_manual(values = c(P = blend_hex(PER, 0.35), M = blend_hex(MAC, 0.35)), guide = "none") + scale_colour_manual(values = c(P = PER, M = MAC), guide = "none") +
    scale_y_continuous(labels = ticks, expand = expansion(mult = c(0.06, 0.08))) +                                              # x: P = periphery, M = macula (the facets are 10 mm wide)
    labs(x = NULL, y = "Relative signalling flow") +
    th14 + theme(strip.background = element_blank(), strip.text = element_text(size = 5.0, colour = "#111111", margin = margin(0, 0, 0.8, 0, "mm")), strip.clip = "off", panel.spacing.x = unit(1.2, "mm"), axis.text.x = element_text(size = 5.2, colour = c(PER, MAC), face = "bold"), plot.margin = margin(3.2, 0.8, 0.6, 0.6, "mm"))
  wt(h[feature %in% feats, .(pathway = feature, donor_id, macula, periphery, difference = effect)], "SuppFig_14g_donors.tsv")
  wt(long[, .(pathway, donor_id, region = ifelse(region == "M", "macula", "periphery"), value_as_drawn = v)], "SuppFig_14g_drawn.tsv")
  PROV$g <- prov2("panel g")
  save_r_panel(pg, "SuppFig_14g", W, H, OUT, provenance = PROV$g)
})

if ("h" %in% want_l) panel("h", {
  suppressPackageStartupMessages({ library(CellChat); library(ComplexHeatmap); library(circlize) }); source(file.path(CODE, "supp", "helpers_cellchat.R"))
  W <- PW[["h"]]; H <- PH[["h"]]
  objl <- readRDS(file.path(N3D, "cellchat_objectlist_common.rds")); stopifnot(identical(names(objl), c("Periphery", "Macula")), identical(levels(objl$Macula@idents), GRP15), identical(levels(objl$Periphery@idents), GRP15))
  nodes <- fread(file.path(D, "s14_nodes.tsv")); long_of <- stats::setNames(nodes$node, nodes$short); stopifnot(identical(unname(long_of[GRP15]), NODE_ORDER))
  p8 <- fread(file.path(N8D, "pathway_node_roles_paired_common.tsv")); ROWS <- rev(PW_ORDER); stopifnot(length(ROWS) == 31)
  chk <- 0; n_cmp <- 0L; n_extra <- 0L; cells <- list()
  for (reg in c("Macula", "Periphery")) { ce <- objl[[reg]]@netP$centr; stopifnot(all(ROWS %in% names(ce)))
    for (p in ROWS) for (dirn in c("outgoing", "incoming")) { val <- as.numeric(ce[[p]][[if (dirn == "outgoing") "outdeg" else "indeg"]]); stopifnot(length(val) == 15)
      t <- p8[pathway == p & direction == dirn]; k <- match(NODE_ORDER, t$node); tv <- t[[paste0(tolower(reg), "_mean")]][k]; ok <- is.finite(tv) & !is.na(k) & t$n_donors[k] >= 5
      if (any(ok)) chk <- max(chk, abs(val[ok] - tv[ok])); n_cmp <- n_cmp + sum(ok); n_extra <- n_extra + sum(!ok & val > 0)
      cells[[length(cells) + 1]] <- data.table(pathway = p, cell_type = GRP15, region = tolower(reg), role = if (dirn == "outgoing") "sending" else "receiving", strength = val, donors = t$n_donors[k], in_the_table = ok) } }
  cat(sprintf("S14h: %d values compared with the table, largest difference %.3g; %d values above 0 in the objects that the table does not carry (fewer than 5 donors)\n", n_cmp, chk, n_extra))
  stopifnot(chk < 1e-9, n_extra == 0)
  ramp <- circlize::colorRamp2(seq(0, 1, length.out = 5), eye_ramp("ramp_score")); cw <- min(2.25, (W - 11 - 14 - 4 * 9.6) / 60); rh <- min(2.15, (H - 3.4 - 3.4 - 6 - 2 - 10.5 - 1.2) / 31); stopifnot(cw >= 1.9, rh >= 1.8)
  mk <- function(reg, pattern, first) { ht <- signalingRole_heatmap_eye(objl[[reg]], signaling = ROWS, pattern = pattern, slot.name = "netP", color.use = GCOL[GRP15], title = paste0(if (pattern == "outgoing") "Sending, " else "Receiving, ", tolower(reg)),
                                                                           width = 15 * cw / 10, height = 31 * rh / 10, font.size = 5, font.size.title = 5.2, col_fun = ramp, show_column_names = TRUE)
    if (!first) ht@row_names_param$show <- FALSE; ht }                                                                        # the pathway names stand once, at the left of the first heat map
  hts <- mk("Macula", "outgoing", TRUE) + mk("Periphery", "outgoing", FALSE) + mk("Macula", "incoming", FALSE) + mk("Periphery", "incoming", FALSE)
  lgd <- ComplexHeatmap::Legend(col_fun = ramp, title = "Relative strength", at = c(0, 0.5, 1), labels = c("0", "0.5", "1"), title_position = "leftcenter-rot", legend_height = unit(30, "mm"), grid_width = unit(2, "mm"),
                                title_gp = gpar(fontsize = 5, fontface = "plain", fontfamily = "Arial"), labels_gp = gpar(fontsize = 5, fontfamily = "Arial"), border = NA)
  draw_h <- function() { ComplexHeatmap::draw(hts, ht_gap = unit(1.6, "mm"), padding = unit(c(0.6, 0.6, 3.4, 12.5), "mm"))
    ComplexHeatmap::draw(lgd, x = unit(1, "npc") - unit(0.8, "mm"), y = unit(0.5, "npc"), just = c("right", "center")) }
  wt(rbindlist(cells), "SuppFig_14h_roles.tsv")
  PROV$h <- prov2("panel h")
  save_r_panel(draw_h, "SuppFig_14h", W, H, OUT, legend_boxes_mm = list(c(W - 10.5, H / 2 - 17, W - 0.5, H / 2 + 17)), provenance = PROV$h)
})

if ("d" %in% only) wt(pw[, .(pathway = feature, donors = n_donors, relative_difference = rel_effect, rel_lo, rel_hi, q = q_BH, interval_spans_0 = spans, call)], "SuppFig_14f_pathways.tsv")
lgf <- file.path(SRC, sprintf("SuppFig14_log_%s.json", paste(want_l, collapse = ""))); dir.create(SRC, showWarnings = FALSE, recursive = TRUE); tmp <- paste0(lgf, ".tmp", Sys.getpid())
jsonlite::write_json(list(panels = LOG, blocks = CK), tmp, auto_unbox = TRUE, pretty = TRUE, digits = NA, null = "null"); stopifnot(file.rename(tmp, lgf))
cat("SUPP 14 DONE:", paste(want_l, collapse = " "), "\n")
if (any(grepl("^failed_", names(LOG)))) { cat("FAILED PANELS:", paste(sub("^failed_", "", grep("^failed_", names(LOG), value = TRUE)), collapse = " "), "\n"); quit(status = 1) }
