#!/usr/bin/env Rscript
# Supplementary Fig. 4: additional evidence for the bipolar cell subgroups.
options(warn = 1)
HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(HERE, "..", "common", "lynkeus_common.R"))
suppressPackageStartupMessages({ library(ggalluvial) })
D <- rel_path("analyses/figure_inputs/FigureS4/data"); ST <- "SuppFig_04"; SRC <- src_path(ST); OUT <- NULL; SCRIPT <- "supp/render_supp04.R"
LET <- letters[1:8]; only <- LET[vapply(LET, want, TRUE)]
PW <- list(); PH <- list(); for (k in LET) { s <- panel_size(paste0(ST, k)); PW[[k]] <- s[["W"]]; PH[[k]] <- s[["H"]] }
PROV <- list(); LOG <- list()
panel <- function(id, expr) tryCatch(expr, error = function(e) { cat(sprintf("PANEL %s FAILED: %s\n", id, conditionMessage(e))); LOG[[paste0("failed_", id)]] <<- conditionMessage(e) })
prov <- function(fn) list(script = SCRIPT, panel = fn)
wt <- function(d, n) { dir.create(SRC, showWarnings = FALSE, recursive = TRUE); tmp <- file.path(SRC, paste0(".", n, ".tmp")); fwrite(d, tmp, sep = "\t", na = "NA"); stopifnot(file.rename(tmp, file.path(SRC, n))) }
rd <- function(n) fread(file.path(D, n))
lwp <- function(pt) pt / (0.75 * .pt)
txt <- function(x, y, label, pt = 5, colour = "#222222", hjust = 0.5, vjust = 0.5, angle = 0, face = "plain", lineheight = 0.97) annotate("text", x = x, y = y, label = label, family = "Arial", size = pt / .pt, colour = colour, hjust = hjust, vjust = vjust, angle = angle, fontface = face, lineheight = lineheight)
seg <- function(x, y, xend, yend, pt = 0.3, colour = "#333333", lty = "solid") annotate("segment", x = x, y = y, xend = xend, yend = yend, linewidth = lwp(pt), colour = colour, linetype = lty)
ramp_of <- function(stops) { cr <- grDevices::colorRamp(stops); function(t) { q <- cr(pmin(pmax(t, 0), 1)); grDevices::rgb(q[, 1], q[, 2], q[, 3], maxColorValue = 255) } }
lum <- function(h) { v <- grDevices::col2rgb(h)[, 1] / 255; v <- ifelse(v <= 0.03928, v / 12.92, ((v + 0.055) / 1.055)^2.4); sum(c(0.2126, 0.7152, 0.0722) * v) }
legible <- function(h) { o <- h; for (a in seq(1, 0.30, by = -0.05)) { o <- blend_hex(h, a, bg = "#111111"); if (lum(o) <= 0.13) break }; o }
mins <- function(z) gsub("-", "−", format(z, trim = TRUE))
SG <- fread(rel_path("analyses/figure_inputs/Figure2/base/data/fig2_subgroups.tsv"), colClasses = list(character = "number")); stopifnot(nrow(SG) == 28)
ORDER <- SG$lynBC_id; LAB <- stats::setNames(SG$label, ORDER); TYP <- stats::setNames(SG$type, ORDER)
TYPEC <- EYE_BC_TYPE_COL; PATHC <- EYE_BC_PATH_COL; DIRC <- EYE_DIRECTION_COL
PCOL <- stats::setNames(unname(PATHC[EYE_BC_TYPE_PATH[TYP]]), ORDER); PTXT <- stats::setNames(vapply(PCOL, legible, ""), ORDER)                 # pathway colour of each subgroup; the same for its name
CK <- fromJSON(file.path(D, "panel_checks.json"), simplifyVector = FALSE)
STUDY_LABEL <- c(Chen_a = "Chen a", Chen_ancestry = "Chen ancestry", Chen_b_GSE226108 = "Chen b (GSE226108)", Chen_c_GSE247157 = "Chen c (GSE247157)", Chen_rgc = "Chen RGC",
                 Shekhar_GSE237204 = "Shekhar (GSE237204)", sanes_GSE199013 = "van Zyl (GSE199013)", chen_tm_cb = "Jian (TM and ciliary body)")
base_theme <- theme_eye() +
  theme(axis.line = element_line(linewidth = .3), axis.ticks = element_line(linewidth = .25), axis.text = element_text(size = 5.0, colour = "#202020"),
        axis.title = element_text(size = 5.4), legend.text = element_text(size = 5.0), legend.title = element_text(size = 5.0),
        legend.key.size = unit(2.4, "mm"), panel.grid = element_blank())
EXPR <- eye_ramp("ramp_expression"); SCOREH <- eye_ramp("ramp_score"); FE <- ramp_of(EXPR[-1]); FS <- ramp_of(SCOREH)
row_names <- function(x, ys) geom_text(data = data.table(x = x, y = ys, t = unname(LAB[ORDER])), aes(x, y, label = t), hjust = 1, vjust = 0.5, family = "Arial", size = A5, colour = unname(PTXT[ORDER]))
gp5 <- function(...) grid::gpar(fontsize = 5, fontfamily = "Arial", ...)

if ("a" %in% only) panel("a", {
  suppressPackageStartupMessages({ library(ComplexHeatmap); library(circlize) })
  W <- PW[["a"]]; H <- PH[["a"]]
  M0 <- rd("s4a_rss_matrix.tsv"); rg <- rd("s4a_regulons.tsv"); stopifnot(identical(rg$regulon, names(M0)[-1]), setequal(M0$lynBC_id, ORDER))
  M <- as.matrix(M0[match(ORDER, lynBC_id), -1]); n <- nrow(rg); stopifnot(n == CK$a_n_regulons)
  vmin <- floor(min(M) * 20) / 20; vmax <- ceiling(max(M) * 20) / 20; stopifnot(abs(vmin - CK$a_vlim[[1]]) < 1e-9, abs(vmax - CK$a_vlim[[2]]) < 1e-9)
  rownames(M) <- unname(LAB[ORDER]); colnames(M) <- rg$regulon; tops <- which(as.logical(as.character(rg$is_top_of_any))); mid <- round((vmin + vmax) / 2, 2)
  colf <- circlize::colorRamp2(seq(vmin, vmax, length.out = length(SCOREH)), SCOREH); RUN <- c("5 of 5 runs" = "#4D4D4D", "4 of 5 runs" = "#BDBDBD"); runs <- ifelse(rg$n_runs == 5, names(RUN)[1], names(RUN)[2])
  lab_h <- max(systemfonts::string_width(rg$regulon[tops], family = "Arial", italic = TRUE, size = 5, res = 2540) / 100)
  cw <- (W - max(text_w(rownames(M), 5)) - 2.2 - 16.5) / n; rh <- min(2.05, (H - 3.4 - 1.6 - 3.6 - lab_h - 1.6) / 28); stopifnot(cw >= 0.6, rh >= 1.8)
  ta <- HeatmapAnnotation(Runs = runs, col = list(Runs = RUN), simple_anno_size = unit(1.0, "mm"), show_annotation_name = FALSE,
                          annotation_legend_param = list(Runs = list(title = NULL, at = names(RUN), labels_gp = gp5(), grid_height = unit(2.2, "mm"), grid_width = unit(2.2, "mm"))))
  ba <- HeatmapAnnotation(g = anno_mark(at = tops, labels = rg$regulon[tops], which = "column", side = "bottom", labels_gp = gp5(fontface = "italic", col = "#222222"), labels_rot = 90, link_gp = gpar(lwd = 0.6, col = "#777777"),
                                        link_height = unit(3, "mm"), padding = unit(0.4, "mm")))
  ht <- Heatmap(M, name = "score", col = colf, cluster_rows = FALSE, cluster_columns = FALSE, use_raster = FALSE, show_column_names = FALSE, row_names_side = "left", row_names_gp = gpar(fontsize = 5, fontfamily = "Arial", col = unname(PTXT[ORDER])),
                top_annotation = ta, bottom_annotation = ba, width = unit(n * cw, "mm"), height = unit(28 * rh, "mm"),
                heatmap_legend_param = list(title = "Specificity\nscore", at = c(vmin, mid, vmax), labels = sprintf("%.2f", c(vmin, mid, vmax)), title_gp = gp5(lineheight = 0.9, col = "#111111"), labels_gp = gp5(), legend_height = unit(14, "mm"), grid_width = unit(1.6, "mm")))
  wt(data.table(subgroup = rep(unname(LAB[ORDER]), n), regulon = rep(rg$regulon, each = 28), runs_with_the_regulon = rep(rg$n_runs, each = 28), named_in_the_panel = rep(seq_len(n) %in% tops, each = 28), mean_specificity_score = as.vector(M)), "SuppFig_04a_scores.tsv")
  PROV$a <- prov("panel a")
  save_r_panel(function() ComplexHeatmap::draw(ht, merge_legend = TRUE, padding = unit(c(0.6, 0.6, 3.4, 0.6), "mm"), legend_gap = unit(3, "mm")), "SuppFig_04a", W, H, OUT, provenance = PROV$a)
})

if ("b" %in% only) panel("b", {
  suppressPackageStartupMessages({ library(ComplexHeatmap); library(circlize) })
  W <- PW[["b"]]; H <- PH[["b"]]
  dp <- rd("s4b_dotplot.tsv"); genes <- unique(dp[order(gene_order)]$gene); ng <- length(genes); stopifnot(ng == CK$b_n_genes, setequal(dp$BC_id, ORDER), nrow(dp) == 28 * ng)
  vmax <- ceiling(max(dp$mean_log1p_cp10k)); ij <- cbind(match(dp$BC_id, ORDER), match(dp$gene, genes))
  X <- matrix(NA_real_, 28, ng, dimnames = list(unname(LAB[ORDER]), genes)); Pm <- X; X[ij] <- dp$mean_log1p_cp10k; Pm[ij] <- dp$pct_expr; stopifnot(!anyNA(X), !anyNA(Pm))
  dmm <- function(p) 2 * sqrt((0.4 + 3.0 * pmin(p, 100) / 100)^2 / pi) / 72 * 25.4
  colf <- circlize::colorRamp2(seq(0, vmax, length.out = length(EXPR) - 1), EXPR[-1])
  gh <- max(systemfonts::string_width(genes, family = "Arial", italic = TRUE, size = 5, res = 2540) / 100); cw <- min(2.4, (W - max(text_w(rownames(X), 5)) - 2.0 - 13.5) / ng); rh <- min(2.05, (H - 3.4 - gh - 2.6) / 28); stopifnot(cw >= 1.9, rh >= 1.8, cw - dmm(100) >= 0.3)
  ht <- Heatmap(X, name = "expr", col = colf, rect_gp = gpar(type = "none"), cluster_rows = FALSE, cluster_columns = FALSE, use_raster = FALSE, border = FALSE,
                cell_fun = function(j, i, x, y, w, h, fill) grid.circle(x, y, r = unit(dmm(Pm[i, j]) / 2, "mm"), gp = gpar(fill = colf(X[i, j]), col = NA)),
                row_names_side = "left", row_names_gp = gpar(fontsize = 5, fontfamily = "Arial", col = unname(PTXT[ORDER])), column_names_rot = 90, column_names_gp = gp5(fontface = "italic", col = "#222222"),
                width = unit(ng * cw, "mm"), height = unit(28 * rh, "mm"),
                heatmap_legend_param = list(title = "ln(1 +\nCP10K)", at = c(0, vmax / 2, vmax), labels = ticks(c(0, vmax / 2, vmax)), title_gp = gp5(lineheight = 0.9, col = "#111111"), labels_gp = gp5(), legend_height = unit(12, "mm"), grid_width = unit(1.6, "mm")))
  lg <- Legend(title = "Detected", labels = c("25%", "50%", "100%"), type = "points", pch = 16, size = unit(dmm(c(25, 50, 100)), "mm"), legend_gp = gpar(col = "#7F7F7F"), title_gp = gp5(col = "#111111"), labels_gp = gp5(),
               grid_height = unit(2.5, "mm"), grid_width = unit(2.5, "mm"), background = "#FFFFFF")
  wt(dp[, .(subgroup = unname(LAB[BC_id]), gene, detected_percent = pct_expr, mean_ln1p_cp10k = mean_log1p_cp10k, circle_diameter_mm = round(dmm(pct_expr), 4))], "SuppFig_04b_dots.tsv")
  PROV$b <- prov("panel b")
  save_r_panel(function() ComplexHeatmap::draw(ht, annotation_legend_list = list(lg), merge_legend = TRUE, padding = unit(c(0.6, 0.6, 3.4, 0.6), "mm"), legend_gap = unit(3, "mm")), "SuppFig_04b", W, H, OUT, provenance = PROV$b)
})

if ("c" %in% only) panel("c", {
  W <- PW[["c"]]; H <- PH[["c"]]
  ct <- rd("s4c_crosstab.tsv")
  ct[, frac := n / sum(n), by = lynBC_id]                                     # each subgroup = one equal stratum (composition)
  ct[, sub := factor(lynBC_id, levels = SG$lynBC_id, labels = SG$number)]
  tl <- c(intersect(names(TYPEC), unique(ct$published_bc_type)), setdiff(sort(unique(ct$published_bc_type)), names(TYPEC)))
  ct[, ptype := factor(published_bc_type, levels = tl)]
  fillc <- stats::setNames(ifelse(tl %in% names(TYPEC), blend_hex(unname(TYPEC[tl]), .6), "#D9D9D9"), tl)
  pC <- ggplot(ct, aes(axis1 = sub, axis2 = ptype, y = frac)) +
    geom_alluvium(aes(fill = ptype), width = 1/5, alpha = 1, colour = NA, knot.pos = .35) +
    geom_stratum(width = 1/5, fill = "#F2F2F2", colour = NA) +                       # borderless: labels sit on a flat fill
    geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = 5.0 / .pt, family = "Arial") +
    scale_fill_manual(values = fillc, guide = "none") +
    scale_x_discrete(limits = c("Subgroup", "Published type"), expand = c(.12, .12)) +
    labs(x = NULL, y = NULL) + base_theme +
    theme(axis.line = element_blank(), axis.ticks = element_blank(), axis.text.y = element_blank(), axis.text.x = element_text(size = 5.0))
  wt(ct[, .(subgroup = as.character(sub), published_type = published_bc_type, cells = n, share_of_the_subgroup = round(frac, 5))], "SuppFig_04c_flows.tsv")
  PROV$c <- prov("panel c")
  save_r_panel(pC, "SuppFig_04c", W, H, OUT, provenance = PROV$c)
})

if ("d" %in% only) panel("d", {
  W <- PW[["d"]]; H <- PH[["d"]]
  au <- rd("s4eg_audit.tsv"); au[, kept := as.logical(as.character(retained_reproducible))]; r <- au[kept == TRUE]; stopifnot(nrow(r) == 28, setequal(r$lynBC_id, ORDER), nrow(au) == 31)
  xmin <- floor((min(r$published_type_purity) - 0.005) * 100) / 100; ymin <- floor(min(r$loso_cross_study_recall) * 20) / 20 - 0.02; XL <- c(xmin, 1.003); YL <- c(ymin, 1.01)
  r[, `:=`(lab = unname(LAB[lynBC_id]), col = unname(PCOL[lynBC_id]))]; nm <- r[published_type_purity < 0.97 | loso_cross_study_recall < 0.90]
  mk <- function(extra = list()) ggplot(r, aes(published_type_purity, loso_cross_study_recall)) + extra[["lead"]] + geom_point(aes(colour = I(col)), size = pt_mm(1.05), stroke = 0, shape = 16) + extra[["txt"]] +
    coord_cartesian(xlim = XL, ylim = YL, expand = FALSE) + scale_x_continuous(n.breaks = 3) +
    labs(x = "Published-type purity", y = "Cross-study\nreadout rate") + base_theme + theme(axis.title.y = element_text(lineheight = 0.95), plot.margin = margin(3.2, 1.6, .6, .6, "mm"))
  pm <- plot_area_mm(mk(), W, H); mx <- function(v) (v - XL[1]) / diff(XL) * pm[["w"]]; my <- function(v) (v - YL[1]) / diff(YL) * pm[["h"]]; ix <- function(m) XL[1] + m / pm[["w"]] * diff(XL); iy <- function(m) YL[1] + m / pm[["h"]] * diff(YL)
  P <- place_point_labels(mx(nm$published_type_purity), my(nm$loso_cross_study_recall), text_w(nm$lab, 5) * 1.05 + 0.4, 1.9, rep(0.7, nrow(nm)), c(0.4, pm[["w"]] - 0.4), c(0.4, pm[["h"]] - 0.4),
                          circles = data.frame(x = mx(r$published_type_purity), y = my(r$loso_cross_study_recall), r = 0.65, own = match(r$lynBC_id, nm$lynBC_id, nomatch = 0L)), prefer = c("W", "E", "NW", "SW", "NE", "SE", "N", "S"))
  stopifnot(all(P$hard == 0)); ld <- P[P$lead, ]
  pe <- mk(list(lead = if (nrow(ld)) geom_segment(data = data.frame(x = ix(ld$lx0), y = iy(ld$ly0), xend = ix(ld$lx1), yend = iy(ld$ly1)), aes(x = x, y = y, xend = xend, yend = yend), colour = "#AAAAAA", linewidth = 0.2, inherit.aes = FALSE),
                txt = geom_text(data = data.frame(x = ix(P$cx), y = iy(P$cy), lab = nm$lab, tc = unname(PTXT[nm$lynBC_id])), aes(x, y, label = lab, colour = I(tc)), family = "Arial", size = 5 / .pt, inherit.aes = FALSE)))
  wt(r[, .(subgroup = lab, published_type_purity, cross_study_readout_rate = loso_cross_study_recall, named_in_the_panel = lynBC_id %in% nm$lynBC_id)], "SuppFig_04d_subgroups.tsv")
  PROV$d <- prov("panel d")
  save_r_panel(pe, "SuppFig_04d", W, H, OUT, provenance = PROV$d)
})

if ("e" %in% only) panel("e", {
  W <- PW[["e"]]; H <- PH[["e"]]
  d <- rd("s4f_db6_reconstruction.tsv"); DB6 <- "lynBC_14"; stopifnot(TYP[[DB6]] == "DB6")
  genes <- d[lynBC_id == DB6][order(-mean_virtual_bin)]$gene; stopifnot(identical(genes, unlist(CK$f_genes)))
  d[, i := match(gene, genes)]; set.seed(3); d[, yj := i + ifelse(lynBC_id == DB6, 0, stats::runif(.N, -0.18, 0.18))]
  pf <- ggplot(d, aes(mean_virtual_bin, yj)) + geom_point(data = d[lynBC_id != DB6], colour = "#BDBDBD", size = pt_mm(0.47), stroke = 0, shape = 16) +
    geom_point(data = d[lynBC_id == DB6], shape = 21, fill = unname(TYPEC[["DB6"]]), colour = "#333333", size = 1.25, stroke = 0.22) +
    scale_y_reverse(breaks = seq_along(genes), labels = genes, limits = c(length(genes) + 0.6, 0.4), expand = expansion(mult = 0)) +
    labs(x = "Reconstructed bin\n(held-out donors)", y = NULL) + base_theme +
    theme(axis.text.y = element_text(face = "italic"), axis.line.y = element_blank(), axis.ticks.y = element_blank(), axis.title.x = element_text(lineheight = 0.95), plot.margin = margin(3.2, 1.6, .6, .6, "mm"))
  wt(d[, .(gene, subgroup = unname(LAB[lynBC_id]), DB6_subgroup = lynBC_id == DB6, mean_reconstructed_bin = mean_virtual_bin, mean_observed_bin, held_out_cells = n_test_cells, held_out_donors = n_test_donors)], "SuppFig_04e_bins.tsv")
  PROV$e <- prov("panel e")
  save_r_panel(pf, "SuppFig_04e", W, H, OUT, provenance = PROV$e)
})

if ("f" %in% only) panel("f", {
  W <- PW[["f"]]; H <- PH[["f"]]
  g2 <- rd("s4d_g2.tsv")
  PROGS <- c("ON_BP_signalplex", "ON_BP_effector", "OFF_BP_glutamate", "oxidative_stress")
  PLAB <- c("ON signalplex", "ON effector", "OFF glutamate", "Oxidative stress")
  g2[, sub := factor(lynBC_id, levels = SG$lynBC_id, labels = SG$number)]
  g2[, prog := factor(program, levels = PROGS, labels = PLAB)]
  g2[, call := fifelse(status != "OK", "not evaluable", fifelse(validated %in% c(TRUE, "True"), "validated",
                 fifelse(opposes_identity_significant %in% c(TRUE, "True"), "toward own", "neither")))]
  ok <- g2[status == "OK"]; ne <- g2[status != "OK"]
  callc <- c("validated" = DIRC[["up"]], "toward own" = DIRC[["down"]], "neither" = "#9E9E9E")
  callf <- c("validated" = DIRC[["up"]], "toward own" = DIRC[["down"]], "neither" = "#FFFFFF")
  pD <- ggplot(ok, aes(x = sub)) +
    geom_linerange(aes(ymin = -matched_null_abs_p95_x1e5, ymax = matched_null_abs_p95_x1e5), colour = "#E6E6E6", linewidth = 1.5) +
    geom_hline(yintercept = 0, linewidth = .25, colour = "#969696", linetype = "22") +
    geom_linerange(aes(ymin = ci_low_x1e5, ymax = ci_high_x1e5, colour = call), linewidth = .45) +
    geom_point(aes(y = identity_loss_x1e5, fill = call), shape = 21, size = 1.1, stroke = .3, colour = "#252525") +
    geom_point(data = ne, aes(x = sub, y = 0), shape = 4, size = .9, stroke = .4, colour = "#9E9E9E") +
    facet_grid(prog ~ ., scales = "free_y") +
    scale_colour_manual(values = callc, guide = "none") +
    scale_fill_manual(values = callf, breaks = c("validated", "toward own", "neither"),
                      labels = c("All criteria met", "Towards own identity, all criteria", "Neither"), name = NULL) +
    scale_x_discrete(drop = FALSE) + scale_y_continuous(labels = mins, n.breaks = 3) +
    labs(x = "Subgroup", y = "Identity shift (×10⁻⁵)") + base_theme +
    theme(strip.text.y = element_text(size = 5.0, angle = 0, hjust = 0), strip.background = element_blank(), panel.spacing.y = unit(1, "mm"),
          legend.position = "top", legend.justification = "right", legend.box.margin = margin(0, 0, -6, 0), axis.text.x = element_text(size = 5.0))
  wt(g2[, .(subgroup = as.character(sub), programme = as.character(prog), status, call, identity_shift_x1e5 = identity_loss_x1e5, ci_low_x1e5, ci_high_x1e5, matched_random_sets_p95_x1e5 = matched_null_abs_p95_x1e5, BH_FDR, n_donors)], "SuppFig_04f_occlusion.tsv")
  PROV$f <- prov("panel f")
  save_r_panel(pD, "SuppFig_04f", W, H, OUT, provenance = PROV$f)
})

if ("g" %in% only) panel("g", {
  W <- PW[["g"]]; H <- PH[["g"]]
  au <- rd("s4eg_audit.tsv")
  au[, kept := retained_reproducible %in% c(TRUE, "True")]
  au[, lab := fifelse(kept, SG$number[match(lynBC_id, SG$lynBC_id)], top_published_bc_type)]; stopifnot(!anyDuplicated(au$lab), uniqueN(au[kept == FALSE]$dominant_study) == 1)
  setorder(au, -max_single_study_share); au[, x := factor(lab, levels = lab)]
  au[, note := fifelse(kept, "", sprintf("%s, %s", STUDY_LABEL[dominant_study], top_published_bc_type))]; stopifnot(!anyNA(au[kept == FALSE]$note))
  pG <- ggplot(au, aes(x = x, y = max_single_study_share)) +
    geom_segment(aes(xend = x, y = 0, yend = max_single_study_share, colour = kept), linewidth = .45) +
    geom_point(aes(fill = kept), shape = 21, size = 1.3, stroke = .3, colour = "#252525") +
    annotate("text", x = nrow(au), y = 1.42, hjust = 1, vjust = 1, size = 5.0 / .pt, family = "Arial", colour = "#333333", lineheight = .9,
             label = sprintf("Removed (red): %d candidate groups dominated by\none study, %s; named by their published type", au[kept == FALSE, .N], STUDY_LABEL[[au[kept == FALSE]$dominant_study[1]]])) +
    scale_colour_manual(values = c("TRUE" = "#9E9E9E", "FALSE" = DIRC[["up"]]), guide = "none") +
    scale_fill_manual(values = c("TRUE" = "#FFFFFF", "FALSE" = DIRC[["up"]]), guide = "none") +
    scale_y_continuous(limits = c(0, 1.45), breaks = c(0, .5, 1)) +
    labs(x = "Candidate group (retained, subgroup number; removed, published type)", y = "Largest single-study share") + base_theme +
    theme(axis.text.x = element_text(size = 5.0, angle = 90, vjust = .5))
  wt(au[, .(candidate_group = lab, retained = kept, largest_single_study_share = max_single_study_share, that_study = STUDY_LABEL[dominant_study], top_published_type = top_published_bc_type, cells = n_cells, donors = n_donors)], "SuppFig_04g_groups.tsv")
  PROV$g <- prov("panel g")
  save_r_panel(pG, "SuppFig_04g", W, H, OUT, provenance = PROV$g)
})

if ("h" %in% only) panel("h", {
  W <- PW[["h"]]; H <- PH[["h"]]
  hp <- rd("s4h_programmes.tsv")
  hl <- melt(hp, id.vars = "lynBC_id", variable.name = "programme", value.name = "median")
  hl[, x := match(lynBC_id, SG$lynBC_id)]
  hl[, programme := factor(programme, levels = c("rod_bipolar", "ON_cone_bipolar", "OFF_cone_bipolar"),
                           labels = c("Rod bipolar", "ON cone bipolar", "OFF cone bipolar"))]
  hl[, pathc := unname(PATHC[EYE_BC_TYPE_PATH[SG$type[match(lynBC_id, SG$lynBC_id)]]])]          # subgroup pathway colour
  pH <- ggplot(hl, aes(x, median)) +                                          # categories: points only, no connecting lines
    geom_point(aes(colour = pathc), size = .9) + scale_colour_identity() +
    facet_grid(programme ~ ., scales = "free_y") +
    scale_x_continuous(breaks = seq_len(28), labels = SG$number, expand = expansion(add = .6)) +
    scale_y_continuous(n.breaks = 3) +
    labs(x = "Subgroup", y = "Programme score (median)") + base_theme +
    theme(axis.text.x = element_text(size = 5.0, angle = 90, vjust = .5), strip.text.y = element_text(size = 5.0, angle = 0, hjust = 0),
          strip.background = element_blank(), panel.spacing.y = unit(1, "mm"))
  wt(hl[, .(subgroup = unname(LAB[lynBC_id]), programme = as.character(programme), median_score = median)], "SuppFig_04h_medians.tsv")
  PROV$h <- prov("panel h")
  save_r_panel(pH, "SuppFig_04h", W, H, OUT, provenance = PROV$h)
})

lg <- file.path(SRC, sprintf("SuppFig04_log_%s.json", paste(only, collapse = ""))); dir.create(SRC, showWarnings = FALSE, recursive = TRUE); tmp <- paste0(lg, ".tmp", Sys.getpid())
jsonlite::write_json(LOG, tmp, auto_unbox = TRUE, pretty = TRUE, digits = NA, null = "null"); stopifnot(file.rename(tmp, lg))
cat("SUPP 04 DONE:", paste(names(PROV), collapse = " "), "\n")
if (any(grepl("^failed_", names(LOG)))) { cat("FAILED PANELS:", paste(sub("^failed_", "", grep("^failed_", names(LOG), value = TRUE)), collapse = " "), "\n"); quit(status = 1) }
