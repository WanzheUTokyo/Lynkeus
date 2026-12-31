#!/usr/bin/env Rscript
# Supplementary Fig. 1: composition of the reference atlas and the 126 fine types.
options(warn = 1)
HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(HERE, "..", "common", "lynkeus_common.R"))
D <- rel_path("analyses/figure_inputs/FigureS1/data"); ST <- "SuppFig_01"; SRC <- src_path(ST); OUT <- NULL; SCRIPT <- "supp/render_supp01.R"
LET <- letters[1:6]; only <- LET[vapply(LET, want, TRUE)]
PW <- list(); PH <- list(); for (k in LET) { s <- panel_size(paste0(ST, k)); PW[[k]] <- s[["W"]]; PH[[k]] <- s[["H"]] }
PROV <- list(); LOG <- list()
panel <- function(id, expr) tryCatch(expr, error = function(e) { cat(sprintf("PANEL %s FAILED: %s\n", id, conditionMessage(e))); LOG[[paste0("failed_", id)]] <<- conditionMessage(e) })
prov <- function(fn) list(script = SCRIPT, panel = fn)
wt <- function(d, n) { dir.create(SRC, showWarnings = FALSE, recursive = TRUE); tmp <- file.path(SRC, paste0(".", n, ".tmp")); fwrite(d, tmp, sep = "\t", na = "NA"); stopifnot(file.rename(tmp, file.path(SRC, n))) }
lwp <- function(pt) pt / (0.75 * .pt)
fmt <- function(v) format(v, big.mark = ",", trim = TRUE)
gp5 <- function(...) grid::gpar(fontsize = 5, fontfamily = "Arial", ...)
th <- theme_eye() + theme(axis.line = element_line(linewidth = lwp(0.3)), axis.ticks = element_line(linewidth = lwp(0.3)), axis.ticks.length = unit(0.5, "mm"),
                          axis.text = element_text(size = 5.0, colour = "#292929"), axis.title = element_text(size = 5.2), legend.text = element_text(size = 5.0), plot.margin = margin(3.2, .8, .6, .6, "mm"))
BR <- EYE_BROAD19_COL; BLAB <- EYE_BROAD19_LABEL; EXPR <- eye_ramp("ramp_expression"); REG <- EYE_REGION_COL
REGC <- c(macula = REG[["macula"]], periphery = REG[["periphery"]], fovea = blend_hex(REG[["macula"]], 0.5), anterior = "#8C8C8C")
SPLITC <- c(discovery = EXPR[4], calibration = EXPR[2])
BG <- fread(file.path(D, "s1_broad_groups.tsv")); DON <- fread(file.path(D, "s1_donors.tsv")); FT <- fread(file.path(D, "s1_fine_types.tsv"))
CK <- fromJSON(file.path(D, "panel_checks.json"), simplifyVector = FALSE)
STUDIES <- BG[, .(n = sum(n_cells)), by = study][order(-n)]$study
STUDY_LABEL <- c(Chen_a = "Chen a", Chen_ancestry = "Chen ancestry", Chen_b_GSE226108 = "Chen b\n(GSE226108)", Chen_c_GSE247157 = "Chen c\n(GSE247157)", Chen_rgc = "Chen RGC",
                 Shekhar_GSE237204 = "Shekhar\n(GSE237204)", sanes_GSE199013 = "van Zyl\n(GSE199013)", chen_tm_cb = "Jian (TM and\nciliary body)")
stopifnot(setequal(STUDIES, names(STUDY_LABEL)), nrow(DON) == 98, nrow(FT) == 126); SLAB <- unname(STUDY_LABEL[STUDIES]); SLAB1 <- gsub("\n", " ", SLAB, fixed = TRUE)
CLS <- EYE_BROAD19_ORDER[EYE_BROAD19_ORDER %in% unique(BG$class)]; stopifnot(length(CLS) == 19)
N_CELLS <- sum(BG$n_cells)
lum <- function(h) { v <- grDevices::col2rgb(h)[, 1] / 255; v <- ifelse(v <= 0.03928, v / 12.92, ((v + 0.055) / 1.055)^2.4); sum(c(0.2126, 0.7152, 0.0722) * v) }
legible <- function(h) { for (a in seq(0.85, 0.30, by = -0.05)) { o <- blend_hex(h, a, bg = "#111111"); if (lum(o) <= 0.13) break }; o }
DARK <- stats::setNames(vapply(unname(BR[CLS]), legible, ""), CLS)

if ("a" %in% only) panel("a", {
  suppressPackageStartupMessages({ library(ComplexHeatmap); library(circlize) })
  W <- PW[["a"]]; H <- PH[["a"]]
  P <- BG[, .(n = sum(n_cells)), by = .(study, class)]; tot <- P[, .(n = sum(n)), by = study]
  stopifnot(all(tot[match(names(CK$a_cells_by_study), study)]$n == unlist(CK$a_cells_by_study)))
  M <- matrix(0, length(STUDIES), 19, dimnames = list(STUDIES, CLS)); M[cbind(match(P$study, STUDIES), match(P$class, CLS))] <- P$n; stopifnot(sum(M) == N_CELLS)
  L <- log10(M); L[M == 0] <- NA; lo <- floor(min(L, na.rm = TRUE)); hi <- ceiling(max(L, na.rm = TRUE)); colf <- circlize::colorRamp2(seq(lo, hi, length.out = length(EXPR)), EXPR)
  genes <- lapply(STUDIES, function(s) BG[study == s]$genes_per_cell / 1e3); counts <- lapply(STUDIES, function(s) log10(BG[study == s]$umis_per_cell))
  bx <- function(v) { b <- grDevices::boxplot.stats(v)$stats; data.table(groups = length(v), whisker_low = b[1], q1 = b[2], median = b[3], q3 = b[4], whisker_high = b[5]) }
  ax <- function(at, ...) list(side = "bottom", at = at, labels = format(at, trim = TRUE, drop0trailing = TRUE), labels_rot = 0, gp = gp5(), ...)
  top <- HeatmapAnnotation("Cells (×10³)" = anno_barplot(colSums(M) / 1e3, border = FALSE, bar_width = 0.8, gp = gpar(fill = unname(BR[CLS]), col = NA), height = unit(7, "mm"), axis_param = list(side = "left", gp = gp5())),
                           annotation_name_side = "left", annotation_name_gp = gp5(), annotation_name_rot = 0)
  right <- rowAnnotation("Cells\n(×10³)" = anno_barplot(rowSums(M) / 1e3, border = FALSE, bar_width = 0.7, gp = gpar(fill = "#7F8A96", col = NA), width = unit(8.5, "mm"), axis_param = ax(c(0, 500, 1000))),
                         "Genes per\ncell (×10³)" = anno_boxplot(genes, outline = FALSE, box_width = 0.6, border = FALSE, gp = gpar(fill = EXPR[2], col = "#333333", lwd = 0.6), width = unit(9.5, "mm"), axis_param = ax(c(1, 3, 5))),
                         "Counts per\ncell (log10)" = anno_boxplot(counts, outline = FALSE, box_width = 0.6, border = FALSE, gp = gpar(fill = EXPR[2], col = "#333333", lwd = 0.6), width = unit(9.5, "mm"), axis_param = ax(c(3, 3.5, 4, 4.5))),
                         annotation_name_side = "top", annotation_name_rot = 0, annotation_name_gp = gp5(lineheight = 0.9), gap = unit(1.8, "mm"))
  cw <- min(3.0, (W - max(text_w(SLAB1, 5)) - 1.8 - 8.5 - 9.5 - 9.5 - 3 * 1.8 - 9.5 - 2.5) / 19); rh <- min(3.6, (H - 3.4 - 7 - 1.2 - max(text_w(unname(BLAB[CLS]), 5)) - 1.6) / length(STUDIES)); stopifnot(cw >= 2.1, rh >= 3.0)
  ht <- Heatmap(L, name = "Cells (log10)", col = colf, na_col = "#F1F1F1", cluster_rows = FALSE, cluster_columns = FALSE, use_raster = FALSE, rect_gp = gpar(col = "#FFFFFF", lwd = 0.5), border = FALSE, top_annotation = top, right_annotation = right,
                row_labels = SLAB1, row_names_side = "left", row_names_gp = gp5(col = "#222222"), column_labels = unname(BLAB[CLS]), column_names_gp = gpar(fontsize = 5, fontfamily = "Arial", col = unname(DARK[CLS])), column_names_rot = 90,
                width = unit(19 * cw, "mm"), height = unit(length(STUDIES) * rh, "mm"),
                heatmap_legend_param = list(title = "Cells\n(log10)", at = lo:hi, labels = as.character(lo:hi), title_gp = gp5(lineheight = 0.9), labels_gp = gp5(), legend_height = unit(13, "mm"), grid_width = unit(1.6, "mm")))
  wt(P[, .(study = gsub("\n", " ", STUDY_LABEL[study], fixed = TRUE), class = unname(BLAB[class]), cells = n, log10_cells = log10(n))], "SuppFig_01a_cells.tsv")
  wt(cbind(study = SLAB1, cells = rowSums(M), rbindlist(lapply(genes, function(v) bx(v * 1e3)))), "SuppFig_01a_genes_per_cell.tsv"); wt(cbind(study = SLAB1, rbindlist(lapply(counts, bx))), "SuppFig_01a_counts_per_cell_log10.tsv")
  PROV$a <- prov("panel a")
  save_r_panel(function() ComplexHeatmap::draw(ht, padding = unit(c(0.6, 0.6, 3.4, 0.6), "mm")), "SuppFig_01a", W, H, OUT, provenance = PROV$a)
})

if ("b" %in% only) panel("b", {
  suppressPackageStartupMessages(library(ComplexHeatmap))
  W <- PW[["b"]]; H <- PH[["b"]]
  d <- copy(DON); sl <- strsplit(d$studies, ";", fixed = TRUE); multi <- sum(lengths(sl) >= 2); stopifnot(multi == CK$b_multi_study_donors, all(unlist(sl) %in% STUDIES))
  sets <- stats::setNames(lapply(STUDIES, function(s) d$donor_code[vapply(sl, function(z) s %in% z, TRUE)]), STUDIES)
  m <- make_comb_mat(sets, mode = "distinct"); m <- m[order(-comb_size(m), comb_name(m))]; cn <- comb_name(m); stopifnot(sum(comb_size(m)) == nrow(d))
  by <- t(vapply(cn, function(k) { s <- d$split[match(extract_comb(m, k), d$donor_code)]; c(discovery = sum(s == "discovery"), calibration = sum(s == "calibration")) }, c(0, 0))); stopifnot(all(rowSums(by) == comb_size(m)))
  nc <- length(cn); cw <- min(3.4, (W - max(text_w(SLAB1, 5)) - 2.0 - 9.0 - 4.5) / nc); rh <- min(3.4, (H - 3.4 - 13 - 1.5 - 6.2) / length(STUDIES)); stopifnot(cw >= 1.5, rh >= 2.2)      # study names on one line: a row is lower than two lines of text
  up <- UpSet(m, set_order = match(STUDIES, set_name(m)), comb_order = seq_len(nc), pt_size = unit(1.25, "mm"), lwd = 0.9, comb_col = "#333333", bg_col = c("#F4F5F7", "#FFFFFF"), bg_pt_col = "#D5DAE1",
              row_labels = SLAB1[match(set_name(m), STUDIES)], row_names_side = "left", row_names_gp = gp5(col = "#222222"), width = unit(nc * cw, "mm"), height = unit(length(STUDIES) * rh, "mm"),
              top_annotation = HeatmapAnnotation(Donors = anno_barplot(by, border = FALSE, bar_width = 0.72, gp = gpar(fill = unname(SPLITC[c("discovery", "calibration")]), col = NA), height = unit(13, "mm"), axis_param = list(side = "left", gp = gp5())),
                                                 annotation_name_side = "left", annotation_name_rot = 90, annotation_name_gp = gp5()),
              right_annotation = rowAnnotation(Donors = anno_barplot(set_size(m), border = FALSE, bar_width = 0.7, gp = gpar(fill = "#7F8A96", col = NA), width = unit(9, "mm"), axis_param = list(side = "bottom", labels_rot = 0, gp = gp5())),
                                               annotation_name_side = "bottom", annotation_name_rot = 0, annotation_name_gp = gp5()))
  lg <- Legend(labels = c("Discovery", "Calibration"), legend_gp = gpar(fill = unname(SPLITC[c("discovery", "calibration")])), nrow = 1, labels_gp = gp5(), grid_height = unit(2.0, "mm"), grid_width = unit(2.0, "mm"), gap = unit(2, "mm"))
  wt(data.table(combination = cn, studies = vapply(cn, function(k) paste(SLAB1[match(set_name(m)[strsplit(k, "")[[1]] == "1"], STUDIES)], collapse = " + "), ""), donors = comb_size(m), discovery = by[, "discovery"], calibration = by[, "calibration"]), "SuppFig_01b_combinations.tsv")
  wt(data.table(study = SLAB1[match(set_name(m), STUDIES)], donors = set_size(m)), "SuppFig_01b_studies.tsv")
  PROV$b <- prov("panel b")
  save_r_panel(function() ComplexHeatmap::draw(up, padding = unit(c(0.6, 0.6, 3.4, 0.6), "mm"), annotation_legend_list = list(lg), annotation_legend_side = "bottom"), "SuppFig_01b", W, H, OUT, provenance = PROV$b)
})

if ("c" %in% only) panel("c", {
  suppressPackageStartupMessages({ library(igraph); library(ggraph) })
  W <- PW[["c"]]; H <- PH[["c"]]
  tot <- sum(FT$n_cells); stopifnot(tot == N_CELLS, setequal(FT$broad, CLS))
  ft <- FT[, .(fine, broad, n_cells)]; ft[, bi := match(broad, CLS)]; setorder(ft, bi, -n_cells); ft[, k := seq_len(.N), by = broad]
  ft[, f := blend_hex(unname(BR[broad]), ifelse(k %% 2 == 1, 0.85, 0.55))]; cl <- ft[, .(n = sum(n_cells), types = .N), by = broad]; stopifnot(!any(ft$fine %in% c(CLS, "eye")))
  edges <- rbind(data.frame(from = "eye", to = cl$broad), data.frame(from = ft$broad, to = ft$fine))
  verts <- rbind(data.frame(name = "eye", size = 0, level = 0L, fillc = NA_character_, lab = "", cls = NA_character_), data.frame(name = cl$broad, size = 0, level = 1L, fillc = NA_character_, lab = unname(BLAB[cl$broad]), cls = cl$broad),
                 data.frame(name = ft$fine, size = ft$n_cells, level = 2L, fillc = ft$f, lab = "", cls = ft$broad))
  KW <- 16.5; TW <- W - KW - 1.4; TH <- H - 3.6 - 0.8
  lay <- ggraph::create_layout(igraph::graph_from_data_frame(edges, vertices = verts), layout = "treemap", weight = size, width = TW, height = TH)
  cs <- as.data.table(lay)[level == 1]; lf <- as.data.table(lay)[level == 2][, .SD[which.max(width * height)], by = cls]; cs <- merge(cs, lf[, .(cls, lx = x, ly = y, lwid = width, lhei = height)], by = "cls")      # the largest tile of every class: its name stands there (no line between fine types under the name)
  cs[, fits := text_w(lab, 5) + 0.9 <= lwid & lhei >= 2.4]; cs[, tc := ifelse(vapply(unname(BR[cls]), lum, 0) < 0.30, "#FFFFFF", "#1A1A1A")]
  key <- cs[fits == FALSE][order(match(cls, CLS))]; key[, `:=`(kx = TW + 1.6, ky = TH - 6.2 - (seq_len(.N) - 1) * 2.25)]; stopifnot(nrow(key) == 0 || min(key$ky) > 0.8, all(key$kx + 2.3 + text_w(key$lab, 5) <= W - 0.9))
  nm <- cs[fits == TRUE]
  pc <- ggraph(lay) + geom_node_tile(aes(filter = level == 2, fill = I(fillc)), colour = "#FFFFFF", linewidth = 0.12) + geom_node_tile(aes(filter = level == 1), fill = NA, colour = "#FFFFFF", linewidth = 0.6) +
    geom_text(data = nm, aes(x = lx, y = ly, label = lab, colour = I(tc)), size = 5 / .pt, family = "Arial", inherit.aes = FALSE) +
    annotate("text", x = TW + 1.6, y = TH - 0.2, label = "126 fine types\nin 19 classes", hjust = 0, vjust = 1, size = 5 / .pt, family = "Arial", colour = "#111111", lineheight = 0.95) +
    (if (nrow(key)) list(geom_rect(data = key, aes(xmin = kx, xmax = kx + 1.6, ymin = ky - 0.7, ymax = ky + 0.7), fill = unname(BR[key$cls]), colour = NA, inherit.aes = FALSE),
                         geom_text(data = key, aes(x = kx + 2.2, y = ky, label = lab), hjust = 0, vjust = 0.5, size = 5 / .pt, family = "Arial", colour = "#222222", inherit.aes = FALSE))) +
    coord_cartesian(xlim = c(0, TW + KW), ylim = c(0, TH), expand = FALSE, clip = "off") + theme_void(base_family = "Arial") + theme(plot.margin = margin(3.6, 0.8, 0.8, 0.6, "mm"))
  wt(merge(cl[, .(broad, cells = n, share = round(n / tot, 5), fine_types = types)], cs[, .(broad = cls, tile_width_mm = round(width, 3), tile_height_mm = round(height, 3), named_inside = fits)], by = "broad")[order(match(broad, CLS)), .(class = unname(BLAB[broad]), cells, share, fine_types, tile_width_mm, tile_height_mm, named_inside)], "SuppFig_01c_classes.tsv")
  ly2 <- as.data.table(lay)[level == 2]; wt(merge(ft[, .(fine, broad, n_cells)], ly2[, .(fine = name, tile_area_mm2 = round(width * height, 4))], by = "fine")[order(match(broad, CLS), -n_cells), .(fine_type = fine, class = unname(BLAB[broad]), cells = n_cells, share = round(n_cells / tot, 6), tile_area_mm2)], "SuppFig_01c_types.tsv")
  PROV$c <- prov("panel c")
  save_r_panel(pc, "SuppFig_01c", W, H, OUT, legend_boxes_mm = if (nrow(key)) list(c(0.6 + TW + 1.2, 3.6 + TH - max(key$ky) - 1.2, W - 0.9, 3.6 + TH - min(key$ky) + 1.2)) else list(), provenance = PROV$c)
})

if ("d" %in% only) panel("d", {
  W <- PW[["d"]]; H <- PH[["d"]]; d <- copy(DON); stopifnot(all(d$sex %in% c("female", "male")), all(d$split %in% names(SPLITC)))
  GL <- c(discovery = "Discovery", calibration = "Calibration"); d[, `:=`(grp = factor(GL[split], GL), sx = factor(c(female = "Female", male = "Male")[sex], c("Female", "Male")), y = n_cells / 1e3)]
  XR <- c(0, ceiling(max(d$age) / 5) * 5); YR <- range(log10(d$y)) + c(-0.06, 0.06); GC <- stats::setNames(unname(SPLITC), GL)
  dens <- function(v, rng) rbindlist(lapply(GL, function(g) { z <- stats::density(v[d$grp == g], from = rng[1], to = rng[2], n = 160); data.table(grp = g, pos = z$x, dens = z$y / max(z$y)) }))
  dt_top <- dens(d$age, XR); dt_rt <- dens(log10(d$y), YR); dt_top[, grp := factor(grp, GL)]; dt_rt[, grp := factor(grp, GL)]
  p_top <- ggplot(dt_top, aes(pos, dens, colour = grp)) + geom_line(linewidth = 0.32) + scale_colour_manual(values = GC, guide = "none") + scale_x_continuous(limits = XR, expand = c(0.02, 0.02)) + scale_y_continuous(limits = c(0, 1.08), expand = c(0, 0)) +
    theme_void(base_family = "Arial") + theme(plot.margin = margin(3.2, 0.2, 0, 0.6, "mm"))
  p_rt <- ggplot(dt_rt, aes(pos, dens, colour = grp)) + geom_line(linewidth = 0.32) + scale_colour_manual(values = GC, guide = "none") + scale_x_continuous(limits = YR, expand = c(0.02, 0.02)) + scale_y_continuous(limits = c(0, 1.08), expand = c(0, 0)) +
    coord_flip() + theme_void(base_family = "Arial") + theme(plot.margin = margin(0.2, 0.6, 0, 0, "mm"))
  p_main <- ggplot(d, aes(age, y)) + geom_point(aes(shape = sx, colour = grp), size = pt_mm(0.98), stroke = 0) +
    scale_shape_manual(values = c(Female = 16, Male = 17), name = NULL) + scale_colour_manual(values = GC, name = NULL) +
    scale_x_continuous(limits = XR, expand = c(0.02, 0.02)) + scale_y_log10(limits = 10^YR, breaks = c(3, 10, 30, 100), labels = function(v) format(v, drop0trailing = TRUE, trim = TRUE), expand = c(0.02, 0.02)) +
    labs(x = "Donor age (years)", y = "Cells per donor (×10³)") + th +
    theme(legend.position = "bottom", legend.box = "vertical", legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(0.8, "mm"), legend.spacing.y = unit(0, "mm"), legend.key.size = unit(2.2, "mm"), plot.margin = margin(0.2, 0.2, 0.6, 0.6, "mm")) +
    guides(colour = guide_legend(order = 1, override.aes = list(size = 1.3, shape = 15)), shape = guide_legend(order = 2, override.aes = list(size = 1.3, colour = "#7F7F7F")))
  pd <- patchwork::wrap_plots(p_top, patchwork::plot_spacer(), p_main, p_rt, ncol = 2, widths = c(5.6, 0.62), heights = c(0.62, 5.6))
  wt(d[, .(donor_code, group = split, age, sex, cells = n_cells)], "SuppFig_01d_donors.tsv")
  PROV$d <- prov("panel d")
  save_r_panel(pd, "SuppFig_01d", W, H, OUT, provenance = PROV$d)
})

if ("e" %in% only) panel("e", {
  W <- PW[["e"]]; H <- PH[["e"]]; g <- BG[, .(class, region, v = log10(n_cells))]; stopifnot(all(g$region %in% names(REGC)))
  RL <- c(macula = "Macula", periphery = "Periphery", fovea = "Fovea", anterior = "Anterior segment")
  g[, `:=`(cls = factor(class, levels = CLS, labels = unname(BLAB[CLS])), reg = factor(RL[region], RL))]; md <- g[, .(m = stats::median(v)), by = cls]
  pe <- ggplot(g, aes(cls, v)) + ggbeeswarm::geom_quasirandom(aes(colour = reg), size = pt_mm(0.36), stroke = 0, width = 0.3) +
    stat_summary(fun.min = stats::median, fun.max = stats::median, geom = "errorbar", width = 0.64, linewidth = lwp(0.7), colour = "#111111") +
    scale_colour_manual(values = stats::setNames(unname(REGC), RL), name = NULL) + scale_y_continuous(labels = ticks) + labs(x = NULL, y = "Cells per donor × region (log10)") + th +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5), axis.ticks.x = element_blank(), legend.position = "top", legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(0.4, "mm"), legend.key.size = unit(2.0, "mm"),
          legend.key.spacing.x = unit(1.0, "mm"), plot.margin = margin(3.2, .8, .6, .6, "mm")) + guides(colour = guide_legend(nrow = 1, override.aes = list(size = 1.2)))
  wt(BG[, .(donor_code, study = gsub("\n", " ", STUDY_LABEL[study], fixed = TRUE), region, class = unname(BLAB[class]), cells = n_cells)], "SuppFig_01e_groups.tsv")
  PROV$e <- prov("panel e")
  save_r_panel(pe, "SuppFig_01e", W, H, OUT, provenance = PROV$e)
})

if ("f" %in% only) panel("f", {
  suppressPackageStartupMessages({ library(ComplexHeatmap); library(circlize) })
  W <- PW[["f"]]; H <- PH[["f"]]
  dm <- fread(file.path(D, "s1_fine_dotmatrix.tsv")); dm[, is_top := as.logical(as.character(is_top))]
  m19 <- unlist(fromJSON(file.path(D, "prepS1_checks.json"), simplifyVector = FALSE)$fine$markers19); stopifnot(length(m19) == 19)
  ft <- copy(FT); ft[, bi := match(broad, EYE_BROAD19_ORDER)]; setorder(ft, bi, -n_cells)
  AL <- eye_labels("anterior_subtype")                                      # names of the anterior fine types as in Fig. 4
  NICE <- c(ML_Cone = "ML cone", S_Cone = "S cone", MG_OFF = "Midget OFF", MG_ON = "Midget ON", PG_OFF = "Parasol OFF", PG_ON = "Parasol ON", "CL_GABAergic amacrine cell" = "GABAergic amacrine cell", "CL_glycinergic amacrine cell" = "Glycinergic amacrine cell")
  nm <- sub("^.*::", "", ft$fine); nm <- ifelse(ft$fine %in% names(AL), unname(AL[ft$fine]), ifelse(nm %in% names(NICE), unname(NICE[nm]), gsub("_", " ", nm, fixed = TRUE))); ft[, name := nm]
  vmax <- ceiling(stats::quantile(dm$mean, 0.995, names = FALSE)); stopifnot(vmax == CK$h_vmax)
  colf <- circlize::colorRamp2(seq(0, vmax, length.out = length(EXPR) - 1), EXPR[-1]); ft[, bk := rep(1:2, c(63, .N - 63))]; stopifnot(nrow(ft) == 126)
  own <- dm[is_top == TRUE][match(ft$fine, fine)]; stopifnot(!anyNA(own$gene), all(own$gene == ft$top_gene), max(abs(own$mean - ft$mean)) < 1e-6, nrow(own) == CK$h_n_selected_drawn)
  GAPm <- 0.45; ng <- vapply(1:2, function(b) uniqueN(ft[bk == b]$broad) - 1, 0); HB <- H - 3.4 - 12.0 - 1.4; rh <- (HB - max(ng) * GAPm) / 63; stopifnot(rh >= 1.8)
  lw <- vapply(1:2, function(b) max(text_w(ft[bk == b]$name, 5)), 0); gw <- vapply(1:2, function(b) max(systemfonts::string_width(own$gene[ft$bk == b], family = "Arial", italic = TRUE, size = 5, res = 2540) / 100), 0)
  LEGW <- 9.5; cw <- min(2.6, (W - LEGW - sum(lw) - sum(gw) - 2 * (2.0 + 0.8 + 2.2) - 3.0) / 40); stopifnot(cw >= 1.9)
  mk <- function(b) { r <- ft[bk == b]; o <- own[ft$bk == b]; cells <- dm[is_top == FALSE & gene %in% m19 & fine %in% r$fine]; stopifnot(nrow(cells) == 63 * 19)
    X <- matrix(NA_real_, 63, 19, dimnames = list(r$fine, m19)); X[cbind(match(cells$fine, r$fine), match(cells$gene, m19))] <- cells$mean; stopifnot(!anyNA(X))
    Heatmap(pmin(X, vmax), name = paste0("expr", b), col = colf, cluster_rows = FALSE, cluster_columns = FALSE, use_raster = FALSE, rect_gp = gpar(col = "#FFFFFF", lwd = 0.4), border = FALSE, show_heatmap_legend = FALSE,
            row_split = factor(r$broad, levels = unique(r$broad)), row_title = NULL, row_gap = unit(GAPm, "mm"), row_labels = r$name, row_names_side = "left", row_names_gp = gpar(fontsize = 5, fontfamily = "Arial", col = unname(DARK[r$broad])),
            column_names_side = "top", column_names_rot = 90, column_names_gp = gp5(fontface = "italic", col = "#222222"), width = unit(19 * cw, "mm"), height = unit(HB, "mm"),
            right_annotation = rowAnnotation(sel = anno_simple(pmin(o$mean, vmax), col = colf, simple_anno_size = unit(cw, "mm"), gp = gpar(col = "#FFFFFF", lwd = 0.4)), gene = anno_text(o$gene, gp = gp5(fontface = "italic", col = "#222222"), just = "left", location = 0),
                                             show_annotation_name = c(sel = TRUE, gene = FALSE), annotation_label = c(sel = "Selected gene", gene = ""), annotation_name_side = "top", annotation_name_rot = 90, annotation_name_gp = gp5(col = "#222222"), gap = unit(0.7, "mm"))) }
  lgd <- ComplexHeatmap::Legend(col_fun = colf, title = "Mean\nexpression,\nln(1 +\nCP10K)", at = c(0, vmax / 2, vmax), labels = ticks(c(0, vmax / 2, vmax)), title_gp = gp5(lineheight = 0.9, col = "#111111"), labels_gp = gp5(), legend_height = unit(16, "mm"), grid_width = unit(1.6, "mm"))
  bwid <- lw + 19 * cw + 0.7 + cw + gw + 4.2
  draw_f <- function() { grid.newpage(); pushViewport(viewport(x = unit(0, "npc"), width = unit(W - LEGW, "mm"), just = "left", layout = grid.layout(1, 2, widths = unit(bwid / sum(bwid), "null"))))      # the two heat maps share the width left of the key
    for (b in 1:2) { pushViewport(viewport(layout.pos.col = b)); ComplexHeatmap::draw(mk(b), newpage = FALSE, padding = unit(c(0.6, 0.6, 3.4, 0.6), "mm")); upViewport() }
    upViewport(); ComplexHeatmap::draw(lgd, x = unit(W - LEGW / 2 - 0.2, "mm"), y = unit(0.56, "npc")) }
  wt(merge(dm, ft[, .(fine, name, class = unname(BLAB[broad]), cells = n_cells, block = bk)], by = "fine")[, .(fine_type = name, class, cells, block, gene, rule_selected_gene_of_the_type = is_top, mean_ln1p_cp10k = mean, detected_fraction = det)], "SuppFig_01f_cells.tsv")
  PROV$f <- prov("panel f")
  save_r_panel(draw_f, "SuppFig_01f", W, H, OUT, legend_boxes_mm = list(c(W - LEGW, 0.44 * H - 15, W - 0.2, 0.44 * H + 15)), provenance = PROV$f)
})

lg <- file.path(SRC, sprintf("SuppFig01_log_%s.json", paste(only, collapse = ""))); dir.create(SRC, showWarnings = FALSE, recursive = TRUE); tmp <- paste0(lg, ".tmp", Sys.getpid())
jsonlite::write_json(LOG, tmp, auto_unbox = TRUE, pretty = TRUE, digits = NA, null = "null"); stopifnot(file.rename(tmp, lg))
cat("SUPP 01 DONE:", paste(names(PROV), collapse = " "), "\n")
if (any(grepl("^failed_", names(LOG)))) { cat("FAILED PANELS:", paste(sub("^failed_", "", grep("^failed_", names(LOG), value = TRUE)), collapse = " "), "\n"); quit(status = 1) }
