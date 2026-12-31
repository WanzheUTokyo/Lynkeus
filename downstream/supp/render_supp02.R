#!/usr/bin/env Rscript
# Supplementary Fig. 2: readout in the sealed donors: study of origin, phrasing and the readouts of each programme.
options(warn = 1)
HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(HERE, "..", "common", "lynkeus_common.R"))
D <- rel_path("analyses/figure_inputs/FigureS2/data"); ST <- "SuppFig_02"; SRC <- src_path(ST); OUT <- NULL; SCRIPT <- "supp/render_supp02.R"
LET <- letters[1:4]; only <- LET[vapply(LET, want, TRUE)]
PW <- list(); PH <- list(); for (k in LET) { s <- panel_size(paste0(ST, k)); PW[[k]] <- s[["W"]]; PH[[k]] <- s[["H"]] }
PROV <- list(); LOG <- list()
panel <- function(id, expr) tryCatch(expr, error = function(e) { cat(sprintf("PANEL %s FAILED: %s\n", id, conditionMessage(e))); LOG[[paste0("failed_", id)]] <<- conditionMessage(e) })
prov <- function(fn) list(script = SCRIPT, panel = fn)
wt <- function(d, n) { dir.create(SRC, showWarnings = FALSE, recursive = TRUE); tmp <- file.path(SRC, paste0(".", n, ".tmp")); fwrite(d, tmp, sep = "\t", na = "NA"); stopifnot(file.rename(tmp, file.path(SRC, n))) }
lwp <- function(pt) pt / (0.75 * .pt)
gp5 <- function(...) grid::gpar(fontsize = 5, fontfamily = "Arial", ...)
th <- theme_eye() + theme(axis.line = element_line(linewidth = lwp(0.3)), axis.ticks = element_line(linewidth = lwp(0.3)), axis.text = element_text(size = 5.0, colour = "#292929"), axis.title = element_text(size = 5.2), legend.text = element_text(size = 5.0))
EXPR <- eye_ramp("ramp_expression"); SCOREH <- eye_ramp("ramp_score"); C_SENT <- EXPR[4]; C_HEAD <- SCOREH[4]
STUDY_LABEL <- c(Chen_a = "Chen a", Chen_ancestry = "Chen ancestry", Chen_b_GSE226108 = "Chen b (GSE226108)", Chen_c_GSE247157 = "Chen c (GSE247157)", Chen_rgc = "Chen RGC",
                 Shekhar_GSE237204 = "Shekhar (GSE237204)", sanes_GSE199013 = "van Zyl (GSE199013)", chen_tm_cb = "Jian (TM and ciliary body)")
THEMES <- list(Photoreceptor = c("PHOTOTRANSDUCTION_OUTER_SEGMENT", "CONNECTING_CILIUM_DISC_MORPHOGENESIS"), Neuron = "AXONAL_NEUROFILAMENT_CYTOSKELETON",
               Macroglia = c("MACROGLIAL_HOMEOSTATIC_BUFFERING", "MACROGLIAL_REACTIVE_GLIOSIS"),
               Outflow = c("TM_DEX_GLUCOCORTICOID_OUTFLOW_RESPONSE", "TM_EXTRACELLULAR_MATRIX_REMODELING", "ACTOMYOSIN_CONTRACTILE_TONE", "CB_AQUEOUS_HUMOR_ION_TRANSPORT"),
               Metabolism = c("STEROL_CHOLESTEROL_SYNTHESIS", "HYPOXIA_GLYCOLYTIC_ADAPTATION", "OXIDATIVE_REDOX_GLUTATHIONE", "UNFOLDED_PROTEIN_ER_STRESS"),
               Immune = c("COMPLEMENT_INNATE_CASCADE", "MHC_I_ANTIGEN_PROCESSING", "MHC_II_ANTIGEN_PRESENTATION", "IFN_TYPE_I_ANTIVIRAL"),
               Other = c("CELL_CYCLE_MITOTIC", "NUCLEAR_OXPHOS_RESPIRATION"))
BS <- fread(file.path(D, "s2_by_study.tsv")); AX <- fread(file.path(D, "s2_per_axis.tsv")); PN <- stats::setNames(unname(EYE_PROGRAMME_LABEL[programme_id(AX$axis_id)]), AX$axis_id)
THEMES <- lapply(THEMES, function(v) AX$axis_id[match(v, programme_id(AX$axis_id))]); CS <- fread(file.path(D, "s2_calibration_vs_sealed.tsv"))
CK <- fromJSON(gsub("\\bNaN\\b", "null", paste(readLines(file.path(D, "panel_checks.json"), warn = FALSE), collapse = "\n")), simplifyVector = FALSE)
stopifnot(nrow(BS) == 7, nrow(AX) == 19, nrow(CS) == 20, setequal(AX$axis_id, names(PN)), setequal(unlist(THEMES), AX$axis_id), all(BS$study %in% names(STUDY_LABEL)))
cs <- function(m, col) { v <- CS[metric == m][[col]]; stopifnot(length(v) == 1); v }

if ("a" %in% only) panel("a", {
  suppressPackageStartupMessages({ library(funkyheatmap); library(tibble) })
  W <- PW[["a"]]; H <- PH[["a"]]
  d <- copy(BS); d[, knn_k := round(knn30_same_study_frac * 30)]; d <- d[order(-knn30_same_study_frac, na.last = TRUE)]; n <- nrow(d)
  stopifnot(identical(d$study, unlist(CK$a_order)), identical(as.numeric(d$knn_k[!is.na(d$knn_k)]), as.numeric(unlist(CK$a_knn_k)[!vapply(CK$a_knn_k, is.null, TRUE)])))
  tm <- d[study == "chen_tm_cb"]; nsc <- as.integer(round(tm$schlemm_accuracy * tm$schlemm_ident_cells)); stopifnot(nsc == CK$a_schlemm[[1]], tm$schlemm_ident_cells == CK$a_schlemm[[2]])
  dat <- tibble(id = unname(STUDY_LABEL[d$study]), donors = as.character(d$ident_panel_donors), knn = d$knn30_same_study_frac, knn_n = ifelse(is.finite(d$knn30_same_study_frac), sprintf("%.2f", d$knn30_same_study_frac), "one study only"),
                acc = d$ident_accuracy, acc_n = sprintf("%.2f", d$ident_accuracy), auc_n = sprintf("%.3f (%d)", d$heldout_auroc_mean_over_strata, d$heldout_n_strata))
  pal <- list(knn = c(EXPR[2], EXPR[3], EXPR[4]), acc = c(SCOREH[2], SCOREH[3], SCOREH[4]))
  note <- sprintf("Schlemm's canal endothelial cells (Jian): %d of %d correct (%.2f)", nsc, tm$schlemm_ident_cells, tm$schlemm_accuracy)
  build <- function(bw) {                                                    # the table with bars of width bw (units of the row height)
    ci <- tibble(id = c("id", "donors", "knn", "knn_n", "acc", "acc_n", "auc_n"), name = c("", "Donors", "Same study among the\n30 nearest neighbours", "", "Correct\nfine type", "", "State AUROC\n(strata)"), group = NA_character_,
                 geom = c("text", "text", "bar", "text", "bar", "text", "text"), palette = c(NA, NA, "knn", NA, "acc", NA, NA),
                 options = list(list(hjust = 0, width = 7.4), list(width = 2.2), list(width = bw, legend = FALSE), list(hjust = 0, width = 4.2), list(width = bw, legend = FALSE), list(hjust = 0, width = 2.0), list(width = 4.6)))
    g <- suppressMessages(suppressWarnings(funky_heatmap(dat, column_info = ci, palettes = pal, scale_column = FALSE, position_args = position_arguments(col_annot_offset = 2.3, col_annot_angle = 0, expand_xmax = 0.3, col_bigspace = 0.5))))
    p <- if (inherits(g, "patchwork")) g$patches$plots[[1]] else g; stopifnot(inherits(p, "ggplot"))
    for (i in seq_along(p$layers)) { L <- p$layers[[i]]
      if (inherits(L$geom, "GeomText")) { L$data$size <- A5; L$data$colour <- "#111111"; if ("fontface" %in% names(L$data)) L$data$fontface <- "plain" }
      if (inherits(L$geom, "GeomRect") && identical(L$aes_params$fill, "#DDDDDD")) L$aes_params$fill <- "#F1F4F7"
      if (inherits(L$geom, "GeomSegment") && "size" %in% names(L$data)) L$data$size <- pmax(L$data$size * 0.4, 0.12)
      if (inherits(L$geom, "GeomRect") && !is.null(L$aes_params$linewidth)) L$aes_params$linewidth <- 0.14
      if (inherits(L$geom, "GeomRect") && "alpha" %in% names(L$data) && !is.null(L$mapping$fill)) { fc <- rlang::as_label(L$mapping$fill); a <- ifelse(is.na(L$data$alpha), 1, L$data$alpha); ok <- !is.na(L$data[[fc]]); L$data[[fc]][ok] <- blend_hex(L$data[[fc]][ok], a[ok]); L$data$alpha <- 1 } }      # opaque colours only
    yb <- min(vapply(p$layers, function(L) if (is.data.frame(L$data) && "ymin" %in% names(L$data)) min(L$data$ymin, na.rm = TRUE) else Inf, 0))
    p + annotate("text", x = 0.4, y = yb - 0.75, label = note, hjust = 0, vjust = 1, family = "Arial", size = A5, colour = "#333333") + theme(plot.margin = margin(3.2, 0.5, 0.5, 0.5, "mm"), plot.background = element_rect(fill = "#FFFFFF", colour = NA))
  }
  extent <- function(p, s) { b <- suppressMessages(suppressWarnings(ggplot_build(p))); x0 <- Inf; x1 <- -Inf; y0 <- Inf; y1 <- -Inf
    for (dd in b$data) { if (!nrow(dd)) next
      if ("label" %in% names(dd)) { ln <- strsplit(as.character(dd$label), "\n", fixed = TRUE); wu <- vapply(ln, function(z) max(text_w(z, 5)), 0) / s; hu <- lengths(ln) * 2.05 / s
        hj <- suppressWarnings(as.numeric(dd$hjust)); hj[is.na(hj)] <- 0.5; vj <- suppressWarnings(as.numeric(dd$vjust)); vj[is.na(vj)] <- 0.5; stopifnot(all(is.na(dd$angle) | dd$angle == 0))
        x0 <- min(x0, dd$x - hj * wu); x1 <- max(x1, dd$x + (1 - hj) * wu); y0 <- min(y0, dd$y - vj * hu); y1 <- max(y1, dd$y + (1 - vj) * hu)
      } else { for (cc in intersect(c("x", "xmin", "xmax", "xend"), names(dd))) { x0 <- min(x0, dd[[cc]], na.rm = TRUE); x1 <- max(x1, dd[[cc]], na.rm = TRUE) }
        for (cc in intersect(c("y", "ymin", "ymax", "yend"), names(dd))) { y0 <- min(y0, dd[[cc]], na.rm = TRUE); y1 <- max(y1, dd[[cc]], na.rm = TRUE) } } }
    c(x0 = x0, x1 = x1, y0 = y0, y1 = y1) }
  Wi <- W - 1.0; Hi <- H - 3.7; fitp <- function(p) { s <- 3; for (it in 1:8) { e <- extent(p, s); s <- min(Wi / (e[["x1"]] - e[["x0"]] + 0.3), Hi / (e[["y1"]] - e[["y0"]] + 0.3)) }; list(e = e, s = s, by_height = Hi / (e[["y1"]] - e[["y0"]] + 0.3) < Wi / (e[["x1"]] - e[["x0"]] + 0.3)) }
  BW <- 7.0; p <- build(BW); f1 <- fitp(p)
  if (f1$by_height) { BW <- min(14, BW + (Wi / f1$s - (f1$e[["x1"]] - f1$e[["x0"]] + 0.3)) / 2); p <- build(BW); f1 <- fitp(p) }      # the height limits the size: the two bars take the width that is left
  cat(sprintf("S02a: bars %.2f units wide, one unit = %.2f mm, table %.1f x %.1f mm in a panel of %.1f x %.1f mm\n", BW, f1$s, (f1$e[["x1"]] - f1$e[["x0"]]) * f1$s, (f1$e[["y1"]] - f1$e[["y0"]]) * f1$s, W, H))
  bars <- NULL; for (L in p$layers) if (inherits(L$geom, "GeomRect") && all(c("xmin", "xmax", "ymin", "ymax") %in% names(L$data)) && "column_id" %in% names(L$data)) bars <- rbind(bars, as.data.table(L$data)[column_id %in% c("knn", "acc"), .(column_id, row_id, xmin, xmax, ymin, ymax)], fill = TRUE)
  p <- suppressMessages(p + coord_equal(xlim = c(f1$e[["x0"]] - 0.15, f1$e[["x1"]] + 0.15), ylim = c(f1$e[["y0"]] - 0.15, f1$e[["y1"]] + 0.15), expand = FALSE))
  wt(d[, .(study = unname(STUDY_LABEL[study]), donors = ident_panel_donors, same_study_share_of_30_neighbours = knn30_same_study_frac, accuracy_of_the_fine_type_readout = ident_accuracy,
           state_auroc_mean_over_strata = heldout_auroc_mean_over_strata, strata = heldout_n_strata)], "SuppFig_02a_studies.tsv")
  if (!is.null(bars)) wt(bars, "SuppFig_02a_bars_as_drawn.tsv")
  PROV$a <- prov("panel a")
  save_r_panel(p, "SuppFig_02a", W, H, OUT, provenance = PROV$a)
})

if ("b" %in% only) panel("b", {
  W <- PW[["b"]]; H <- PH[["b"]]
  d <- AX[!is.na(zs_trained_auroc_gated) & !is.na(zs_heldout_auroc_gated)]; stopifnot(nrow(d) == CK$b_n)
  nin <- function(v) -log10(1 - v)                                                                                         # 0.9 -> 1, 0.99 -> 2, 0.999 -> 3 ...
  d[, `:=`(x = nin(zs_trained_auroc_gated), y = nin(zs_heldout_auroc_gated), grp = factor(ifelse(primary_readout == "program_head", "Regression head", "Sentence readout"), c("Sentence readout", "Regression head")))]
  LIM <- c(nin(0.4), nin(1 - 4e-7)); BRK <- c(0.5, 0.9, 0.99, 0.999, 0.9999, 0.99999); stopifnot(all(is.finite(c(d$x, d$y))), min(d$x, d$y) > LIM[1], max(d$x, d$y) < LIM[2])
  short <- c(MHC_II_ANTIGEN_PRESENTATION = "MHC-II", MHC_I_ANTIGEN_PROCESSING = "MHC-I", CB_AQUEOUS_HUMOR_ION_TRANSPORT = "Aqueous ion transport", MACROGLIAL_REACTIVE_GLIOSIS = "Reactive gliosis",
             IFN_TYPE_I_ANTIVIRAL = "Type I interferon", STEROL_CHOLESTEROL_SYNTHESIS = "Sterol synthesis", HYPOXIA_GLYCOLYTIC_ADAPTATION = "Hypoxia and glycolysis")
  GC <- c("Sentence readout" = C_SENT, "Regression head" = C_HEAD)
  dens <- function(v) { z <- stats::density(v, from = LIM[1], to = LIM[2], n = 200); data.table(pos = z$x, dens = z$y / max(z$y)) }
  p_top <- ggplot(dens(d$x), aes(pos, dens)) + geom_ribbon(aes(ymin = 0, ymax = dens), fill = "#E3E7EC", colour = NA) + geom_line(colour = "#6B7785", linewidth = 0.32) + scale_x_continuous(limits = LIM, expand = c(0.02, 0.02)) +
    scale_y_continuous(limits = c(0, 1.08), expand = c(0, 0)) + theme_void(base_family = "Arial") + theme(plot.margin = margin(3.2, 0.2, 0, 0.6, "mm"))
  p_rt <- ggplot(dens(d$y), aes(pos, dens)) + geom_ribbon(aes(ymin = 0, ymax = dens), fill = "#E3E7EC", colour = NA) + geom_line(colour = "#6B7785", linewidth = 0.32) + scale_x_continuous(limits = LIM, expand = c(0.02, 0.02)) +
    scale_y_continuous(limits = c(0, 1.08), expand = c(0, 0)) + coord_flip() + theme_void(base_family = "Arial") + theme(plot.margin = margin(0.2, 0.6, 0, 0, "mm"))
  mk_main <- function(extra = list()) ggplot(d, aes(x, y)) + geom_abline(slope = 1, intercept = 0, colour = "#9A9A9A", linewidth = lwp(0.4), linetype = "32") + extra[["lead"]] +
    geom_point(aes(colour = grp), size = 1.25, stroke = 0) + extra[["txt"]] + scale_colour_manual(values = GC, name = NULL) +
    scale_x_continuous(limits = LIM, breaks = nin(BRK), labels = format(BRK, drop0trailing = TRUE, scientific = FALSE), expand = c(0.02, 0.02)) + scale_y_continuous(limits = LIM, breaks = nin(BRK), labels = format(BRK, drop0trailing = TRUE, scientific = FALSE), expand = c(0.02, 0.02)) +
    labs(x = "AUROC, phrasings of pretraining", y = "AUROC, unseen phrasing") + th +
    theme(axis.text.x = element_text(angle = 35, hjust = 1), legend.position = "bottom", legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(0.6, "mm"), legend.key.size = unit(2.2, "mm"), plot.margin = margin(0.2, 0.2, 0.6, 0.6, "mm")) +
    guides(colour = guide_legend(nrow = 1, override.aes = list(size = 1.5)))
  wrap <- function(pm) patchwork::wrap_plots(p_top, patchwork::plot_spacer(), pm, p_rt, ncol = 2, widths = c(5.6, 0.62), heights = c(0.62, 5.6))
  g0 <- patchwork::patchworkGrob(wrap(mk_main())); xs <- c(0, cumsum(.units_mm(g0$widths, W, TRUE))); ys <- c(0, cumsum(.units_mm(g0$heights, H, FALSE))); pl <- g0$layout[grepl("^panel", g0$layout$name), ]; pm <- pl[which.max((pl$r - pl$l + 1) * (pl$b - pl$t + 1)), ]
  pw <- xs[pm$r + 1] - xs[pm$l]; ph <- ys[pm$b + 1] - ys[pm$t]; EXT <- LIM + c(-1, 1) * 0.02 * diff(LIM)                 # plotting area of the scatter (mm) and its data range with the expansion
  mx <- function(v) (v - EXT[1]) / diff(EXT) * pw; my <- function(v) (v - EXT[1]) / diff(EXT) * ph; ix <- function(m) EXT[1] + m / pw * diff(EXT); iy <- function(m) EXT[1] + m / ph * diff(EXT)
  it <- d[match(names(short), axis_id)]; it[, lab := unname(short)]; stopifnot(!anyNA(it$x)); dg <- seq(0, 1, length.out = 140)
  diag_r <- data.frame(x0 = dg * pw - 0.25, x1 = dg * pw + 0.25, y0 = dg * ph - 0.25, y1 = dg * ph + 0.25, soft = TRUE); rad <- 0.375 * (1.25 * .pt) / 72 * 25.4
  P <- place_point_labels(mx(it$x), my(it$y), text_w(it$lab, 5) * 1.05 + 0.5, 1.9, rep(rad + 0.15, nrow(it)), c(0.4, pw - 0.4), c(0.4, ph - 0.4), circles = data.frame(x = mx(d$x), y = my(d$y), r = rad, own = match(d$axis_id, it$axis_id, nomatch = 0L)), rects = diag_r, soft_w = 1.0, dists = c(0, 0.5, 1.0, 1.6, 2.4, 3.4, 4.6, 6.0, 7.8, 10, 12.5, 15.5, 19))
  if (any(P$hard > 0)) cat("S02b: no free place for", paste(it$lab[P$hard > 0], collapse = ", "), "\n")
  stopifnot(all(P$hard == 0)); ld <- P[P$lead, ]
  pb <- wrap(mk_main(list(lead = if (nrow(ld)) geom_segment(data = data.frame(x = ix(ld$lx0), y = iy(ld$ly0), xend = ix(ld$lx1), yend = iy(ld$ly1)), aes(x = x, y = y, xend = xend, yend = yend), colour = "#8C8C8C", linewidth = lwp(0.3), inherit.aes = FALSE),
                               txt = geom_text(data = data.frame(x = ix(P$cx), y = iy(P$cy), lab = it$lab), aes(x, y, label = lab), family = "Arial", size = 5 / .pt, colour = "#222222", inherit.aes = FALSE))))
  wt(d[, .(programme = unname(PN[axis_id]), prespecified_readout = ifelse(primary_readout == "program_head", "regression head", "sentence"), auroc_phrasings_of_pretraining = zs_trained_auroc_gated, auroc_unseen_phrasing = zs_heldout_auroc_gated, named_in_the_panel = axis_id %in% names(short))], "SuppFig_02b_programmes.tsv")
  PROV$b <- prov("panel b")
  save_r_panel(pb, "SuppFig_02b", W, H, OUT, provenance = PROV$b)
})

if ("c" %in% only) panel("c", {
  suppressPackageStartupMessages({ library(ComplexHeatmap); library(circlize) })
  W <- PW[["c"]]; H <- PH[["c"]]
  COLS <- c(strat_spearman_sentence_gated = "Sentence\nρ", strat_spearman_proghead_gated = "Head\nρ", cls_ridge_r2_gated = "Linear\nR²", hi_minus_mid_auroc_on_nolow = "High vs\nmiddle\nAUROC", strat_spearman_hi_minus_mid_on_nolow = "High −\nmiddle\nρ")
  ids <- unlist(THEMES, use.names = FALSE); th_of <- rep(names(THEMES), lengths(THEMES)); r <- AX[match(ids, axis_id)]; r[, theme := th_of]
  r[, `:=`(bold = tier == "Tier-A" & primary_readout == "program_head", name = paste0(unname(PN[axis_id]), ifelse(tier == "Tier-B", " †", "")))]
  stopifnot(setequal(unname(PN[r[bold == TRUE]$axis_id]), unname(PN[AX[tier == "Tier-A" & primary_readout == "program_head"]$axis_id])), length(CK$c_head_primary_tierA) == sum(r$bold), nrow(r) == CK$c_rings)
  summ <- c(strat_spearman_sentence_gated = cs("tier_a_mean_strat_spearman_sentence_gated", "sealed"), strat_spearman_proghead_gated = cs("tier_a_mean_strat_spearman_proghead_gated", "sealed"),
            cls_ridge_r2_gated = cs("cls_state_ridge_r2_mean", "sealed"), hi_minus_mid_auroc_on_nolow = cs("nolow_15pairs_mean_hi_minus_mid_auroc", "sealed"))
  X <- rbind(as.matrix(r[, names(COLS), with = FALSE]), unname(summ[names(COLS)])); MEAN <- "Mean, 17 text programmes"; rownames(X) <- c(r$name, MEAN); colnames(X) <- unname(COLS); nr <- nrow(X)
  prim <- c(ifelse(r$primary_readout == "program_head", 2L, 1L), NA); split <- factor(c(r$theme, " "), levels = c(names(THEMES), " ")); strata <- c(as.character(r$n_strata_ge50), "")
  colf <- circlize::colorRamp2(seq(0, 1, length.out = length(SCOREH)), SCOREH); lumf <- function(hex) { v <- grDevices::col2rgb(hex) / 255; 0.2126 * v[1, ] + 0.7152 * v[2, ] + 0.0722 * v[3, ] }
  cw <- min(11.5, (W - max(text_w(names(THEMES), 5)) - max(text_w(rownames(X), 5, "bold")) - 9.0 - 19.5 - 5.5) / 5); rh <- min(3.5, (H - 3.4 - 8.2 - 7 * 0.9 - 1.6) / nr); stopifnot(cw >= 7.0, rh >= 2.6)
  ht <- Heatmap(X, name = "Value", col = colf, na_col = "#EEF0F3", cluster_rows = FALSE, cluster_columns = FALSE, use_raster = FALSE, rect_gp = gpar(col = "#FFFFFF", lwd = 0.6), border = FALSE,
                row_split = split, row_gap = unit(0.9, "mm"), row_title_rot = 0, row_title_gp = gp5(col = "#555555"), row_names_side = "left", row_names_gp = gpar(fontsize = 5, fontfamily = "Arial", col = "#222222", fontface = c(ifelse(r$bold, "bold", "plain"), "plain")),
                column_names_side = "top", column_names_rot = 0, column_names_centered = TRUE, column_names_gp = gp5(lineheight = 0.95, col = "#222222"), width = unit(5 * cw, "mm"), height = unit(nr * rh + 7 * 0.9, "mm"),
                right_annotation = rowAnnotation(Strata = anno_text(strata, gp = gp5(col = "#555555"), just = "center", location = 0.5, width = unit(7, "mm")), show_annotation_name = FALSE),
                cell_fun = function(j, i, x, y, w, h, fill) { if (!is.finite(X[i, j])) return(invisible(NULL))
                  grid.text(sprintf("%.2f", X[i, j]), x, y, gp = gp5(col = if (lumf(fill) < 0.45) "#FFFFFF" else "#1A1A1A"))
                  if (isTRUE(prim[i] == j)) grid.rect(x, y, w - unit(0.6, "mm"), h - unit(0.6, "mm"), gp = gpar(col = "#111111", fill = NA, lwd = 0.9)) },
                heatmap_legend_param = list(title = "Value", at = c(0, 0.5, 1), labels = c("0", "0.5", "1"), title_gp = gp5(col = "#111111"), labels_gp = gp5(), legend_height = unit(13, "mm"), grid_width = unit(1.6, "mm")))
  lg <- list(Legend(labels = "Primary readout", type = "grid", legend_gp = gpar(fill = "#FFFFFF"), border = "#111111", labels_gp = gp5(), grid_height = unit(2.4, "mm"), grid_width = unit(3.0, "mm")),
             Legend(labels = "Not applicable", type = "grid", legend_gp = gpar(fill = "#EEF0F3"), labels_gp = gp5(), grid_height = unit(2.4, "mm"), grid_width = unit(3.0, "mm")),
             Legend(labels = c("† Not written into", "the text; regression", "head only", "Bold: read by the", "regression head"), type = "grid", legend_gp = gpar(fill = "#FFFFFF", col = NA), labels_gp = gp5(col = "#555555"), grid_height = unit(2.1, "mm"), grid_width = unit(0.1, "mm")))      # lines of text (keys without a mark)
  long <- rbindlist(lapply(seq_along(COLS), function(j) data.table(axis_id = r$axis_id, readout = gsub("\n", " ", unname(COLS)[j], fixed = TRUE), value = r[[names(COLS)[j]]])))[is.finite(value)]
  wt(merge(long, r[, .(axis_id, programme = unname(PN[axis_id]), group = theme, written_into_the_text = tier == "Tier-A", prespecified_readout = ifelse(primary_readout == "program_head", "regression head", "sentence"), strata = n_strata_ge50)], by = "axis_id")[, axis_id := NULL], "SuppFig_02c_values.tsv")
  wt(data.table(readout = gsub("\n", " ", unname(COLS[names(summ)]), fixed = TRUE), mean_over_the_17_text_programmes = unname(summ)), "SuppFig_02c_means.tsv")
  PROV$c <- prov("panel c")
  draw_c <- function() { op <- ht_opt$DIMNAME_PADDING; ht_opt$DIMNAME_PADDING <- unit(1.5, "mm"); on.exit(ht_opt$DIMNAME_PADDING <- op)      # room under the two-line column names
    ComplexHeatmap::draw(ht, padding = unit(c(0.6, 0.6, 3.4, 0.6), "mm"), annotation_legend_list = lg, merge_legend = TRUE, legend_gap = unit(2.2, "mm"))
    decorate_annotation("Strata", grid.text("Strata", x = unit(0.5, "npc"), y = unit(1, "npc") + unit(1.6, "mm"), just = "bottom", gp = gp5(col = "#222222")), slice = 1) }
  save_r_panel(draw_c, "SuppFig_02c", W, H, OUT, provenance = PROV$c)
})

if ("d" %in% only) panel("d", {
  suppressPackageStartupMessages(library(ggrepel))
  W <- PW[["d"]]; H <- PH[["d"]]
  s <- AX[!is.na(zs_locked_del30_auroc) & !is.na(model_free_core70_to_h30_auroc)]; stopifnot(nrow(s) == 5)
  mm <- c(mean(s$zs_locked_del30_auroc), mean(s$model_free_core70_to_h30_auroc)); stopifnot(abs(mm[1] - cs("zs_locked_del30_auroc", "sealed")) < 1e-5, abs(mm[2] - cs("model_free_core70_to_heldout30_auroc", "sealed")) < 1e-5)
  rows <- rbind(s[, .(lab = unname(PN[axis_id]), m = zs_locked_del30_auroc, b = model_free_core70_to_h30_auroc, kind = "Programme, sealed donors")],
                data.table(lab = c("Mean, sealed donors", "Mean, calibration group"), m = c(cs("zs_locked_del30_auroc", "sealed"), cs("zs_locked_del30_auroc", "calibration")), b = c(cs("model_free_core70_to_heldout30_auroc", "sealed"), cs("model_free_core70_to_heldout30_auroc", "calibration")),
                           kind = c("Mean, sealed donors", "Mean, calibration group")))
  stopifnot(max(abs(rows$m - vapply(CK$d_rows, function(r) r[[2]], 0))) < 1e-6, max(abs(rows$b - vapply(CK$d_rows, function(r) r[[3]], 0))) < 1e-6)
  XL <- c("Model,\nmembers\ndeleted", "Direct\nscore"); KD <- c("Programme, sealed donors", "Mean, sealed donors", "Mean, calibration group")
  long <- rbind(rows[, .(lab, kind, x = XL[1], v = m)], rows[, .(lab, kind, x = XL[2], v = b)]); long[, `:=`(x = factor(x, XL), kind = factor(kind, KD))]
  KC <- stats::setNames(c(C_SENT, "#111111", "#8D949A"), KD); KW <- stats::setNames(c(0.28, 0.55, 0.55), KD); KT <- stats::setNames(c("solid", "solid", "22"), KD)
  pd <- ggplot(long, aes(x, v, group = lab)) + geom_line(aes(colour = kind, linewidth = kind, linetype = kind)) + geom_point(aes(colour = kind), size = 1.1, stroke = 0) +
    ggrepel::geom_text_repel(data = long[x == XL[1] & kind == KD[1]], aes(label = lab), hjust = 1, direction = "y", nudge_x = -0.12, size = 5 / .pt, family = "Arial", colour = "#222222", segment.size = 0.2, segment.colour = "#AAAAAA",
                             min.segment.length = 0.3, box.padding = 0.08, point.padding = 0.1, seed = 2, xlim = c(NA, 0.92)) +
    scale_colour_manual(values = KC, name = NULL) + scale_linewidth_manual(values = KW, name = NULL) + scale_linetype_manual(values = KT, name = NULL) +
    scale_x_discrete(expand = expansion(add = c(1.75, 0.5))) + scale_y_continuous(breaks = c(0.65, 0.7, 0.75, 0.8), labels = function(v) format(v, nsmall = 2)) + labs(x = NULL, y = "AUROC") + th +
    theme(axis.text.x = element_text(size = 5.0, lineheight = 0.95, colour = "#222222"), legend.position = "bottom", legend.direction = "vertical", legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(0.6, "mm"), legend.key.size = unit(2.3, "mm"),
          legend.key.width = unit(4.2, "mm"), legend.key.spacing.y = unit(0, "mm"), plot.margin = margin(3.2, 0.8, 0.6, 0.6, "mm"))
  wt(rows[, .(row = lab, kind, model_readout_after_deletion = m, direct_score_of_the_remaining_members = b)], "SuppFig_02d_rows.tsv")
  PROV$d <- prov("panel d")
  save_r_panel(pd, "SuppFig_02d", W, H, OUT, provenance = PROV$d)
})

lg <- file.path(SRC, sprintf("SuppFig02_log_%s.json", paste(only, collapse = ""))); dir.create(SRC, showWarnings = FALSE, recursive = TRUE); tmp <- paste0(lg, ".tmp", Sys.getpid())
jsonlite::write_json(LOG, tmp, auto_unbox = TRUE, pretty = TRUE, digits = NA, null = "null"); stopifnot(file.rename(tmp, lg))
cat("SUPP 02 DONE:", paste(names(PROV), collapse = " "), "\n")
if (any(grepl("^failed_", names(LOG)))) { cat("FAILED PANELS:", paste(sub("^failed_", "", grep("^failed_", names(LOG), value = TRUE)), collapse = " "), "\n"); quit(status = 1) }
