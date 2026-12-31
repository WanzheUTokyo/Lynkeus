#!/usr/bin/env Rscript
# Supplementary Fig. 3, panels f, g and h: additional analyses of perturbation responses.
options(warn = 1)
HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(HERE, "..", "common", "lynkeus_common.R"))
source(file.path(CODE, "supp", "helpers_release.R"))     # txt_w_mm
SRCD <- src_path("SuppFig_03"); OUT <- NULL; SCRIPT <- "supp/render_supp03_fgh.R"
TT <- rel_path("analyses/figure_inputs/FigureS3/data_v3/s3fgh_enrichment_all_tests.tsv")
STEM <- c(f = "SuppFig_03f", g = "SuppFig_03g", h = "SuppFig_03h"); only <- names(STEM)[vapply(names(STEM), want, TRUE)]
lg <- list(script = SCRIPT, table = TT,
           table_md5 = unname(tools::md5sum(TT)), r = R.version.string, ggplot2 = as.character(packageVersion("ggplot2")))
SZ <- list(f = unname(panel_size("SuppFig_03f")), g = unname(panel_size("SuppFig_03g")), h = unname(panel_size("SuppFig_03h")))     # W, H in mm from the page file

th <- theme_eye() + theme(axis.line = element_line(linewidth = .3), axis.ticks = element_line(linewidth = .25),
                          axis.text = element_text(size = 5.2, colour = "#292929"), axis.title = element_text(size = 5.6),
                          legend.text = element_text(size = 5.0), legend.title = element_text(size = 5.2, face = "plain"), plot.margin = margin(3, .8, .6, .6, "mm"))
EXPR <- eye_ramp("ramp_expression"); GREY <- "#4D4D4D"
REFC <- "#999999"; REF_LAB <- "AUC = 0.5"                                          # neutral reference (grey as the reference lines of i, j)
XL <- c(.3, .8); XB <- seq(.3, .8, by = .1)
LMAX <- 16.5                                                                       # mm per label line in g and h (44-mm panels)

# ---------------------------------------------------------------- text widths: measured with the Arial files the PDF is rendered with
# (runs 4441912/4441945: helpers txt_w_mm() measures at res = 72, i.e. a 5-pixel em at 5 pt, where FreeType rounds every advance
#  to whole pixels: "Syndromic/systemic" 16.6 mm against 15.7 mm on the svglite device that ggplot lays out with.  Measured here
#  at res = 7200 with the Arial files that match_fonts() returns; the three routes are compared in the log)
AR_FILE <- c(plain = systemfonts::match_fonts("Arial")$path, bold = systemfonts::match_fonts("Arial", weight = "bold")$path)   # the Arial files that the devices use
stopifnot(all(file.exists(AR_FILE)))
wmm <- function(s, pt = 5.0, face = "plain") systemfonts::string_width(s, path = AR_FILE[[face]], index = 0L, size = pt, res = 7200) / 7200 * 25.4
DIAG_S <- c("Syndromic/systemic", "Retinitis pigmentosa,", "Usher syndrome, AR", "Anterior segment (9 classes)")
lg$font_diagnostic <- list(
  systemfonts = as.character(packageVersion("systemfonts")),
  match_arial = tryCatch({ m <- systemfonts::match_fonts("Arial"); paste0(m$path, " #", m$index) }, error = function(e) conditionMessage(e)),
  match_arial_bold = tryCatch({ m <- systemfonts::match_fonts("Arial", weight = "bold"); paste0(m$path, " #", m$index) }, error = function(e) conditionMessage(e)),
  strings = DIAG_S,
  width_mm_txt_w_mm_res72 = tryCatch(txt_w_mm(DIAG_S, 5.0), error = function(e) conditionMessage(e)),
  width_mm_file_res7200 = wmm(DIAG_S),
  width_mm_svglite_grid = tryCatch({
    tf <- tempfile(fileext = ".svg")
    svglite::svglite(tf, width = 3, height = 3, pointsize = 6, system_fonts = list(sans = "Arial", serif = "Arial", mono = "Arial"))
    grid::pushViewport(grid::viewport(gp = grid::gpar(fontsize = 5.0, fontfamily = "Arial")))
    w <- vapply(DIAG_S, function(s) grid::convertWidth(grid::stringWidth(s), "mm", valueOnly = TRUE), 1)
    invisible(grDevices::dev.off()); unlink(tf); unname(w) }, error = function(e) conditionMessage(e)),
  subheading_bold_file_mm = wmm("Specificity-matched", face = "bold"))
str(lg$font_diagnostic)

# ---------------------------------------------------------------- the test table (text kept as written; numbers parsed for plotting only)
raw <- fread(TT, sep = "\t", colClasses = "character", na.strings = "", encoding = "UTF-8")
KEY <- c("gene_set", "classes", "readout", "group", "matching")
stopifnot(identical(names(raw), c(KEY, "n_set", "n_other", "auc", "p", "median_pct_set", "q_bh")))
lg$table_rows <- nrow(raw); lg$table_full_duplicates <- sum(duplicated(raw)); lg$table_key_duplicates <- sum(duplicated(raw[, ..KEY]))
if (lg$table_key_duplicates > lg$table_full_duplicates) stop("conflicting duplicate keys in the test table")
raw <- unique(raw)
ANT <- unique(raw[startsWith(classes, "CB_NPCE+CB_PCE+Ciliary_Muscle+")]$classes)
ANT <- ANT[lengths(strsplit(ANT, "+", fixed = TRUE)) == 9]
stopifnot(length(ANT) == 1)
lg$anterior_classes <- ANT
CLS <- data.table(label = c("Photoreceptors", "Rod", "Cone", "RPE", "BC", "AC", "HC", "RGC", "MG", "Astrocyte", "Microglia", "Anterior segment (9 classes)"),
                  classes = c("Rod+Cone", "Rod", "Cone", "RPE", "BC", "AC", "HC", "RGC", "MG", "Astrocyte", "Microglia", ANT))
skipped <- list(); no_cal <- list()
one <- function(gs, cl, ro, mt, grp) raw[gene_set == gs & classes == cl & readout == ro & matching == mt & group == grp]
row_of <- function(panel, label, gs, cl, ro, mt, sub = NA_character_, block = 1L) {
  d <- one(gs, cl, ro, mt, "discovery"); k <- one(gs, cl, ro, mt, "calibration")
  stopifnot(nrow(d) <= 1, nrow(k) <= 1)
  if (nrow(d) == 0 || is.na(d$auc)) {
    skipped[[length(skipped) + 1]] <<- list(panel = panel, label = label, gene_set = gs, classes = cl, readout = ro, matching = mt,
                                           why = if (nrow(d) == 0) "no discovery row in the table" else "discovery auc empty")
    return(NULL)
  }
  if (nrow(k) == 0 || is.na(k$auc)) no_cal[[length(no_cal) + 1]] <<- list(panel = panel, label = label,
                                                                        why = if (nrow(k) == 0) "no calibration row" else "calibration auc empty")
  gk <- function(col) if (nrow(k)) k[[col]] else NA_character_
  data.table(label = label, subheading = sub, block = block, gene_set = gs, classes = cl, readout = ro, matching = mt,
             n_discovery = d$n_set, auc_discovery = d$auc, p_discovery = d$p, q_discovery = d$q_bh,
             n_calibration = gk("n_set"), auc_calibration = gk("auc"), p_calibration = gk("p"), q_calibration = gk("q_bh"))
}

# f: RetNet, all identified genes, by major class (displacement readout, frequency-matched)
Ft <- rbindlist(lapply(seq_len(nrow(CLS)), function(i) row_of("f", CLS$label[i], "RetNet_all", CLS$classes[i], "zero_disp_excess", "pct_freq")))
# g: RetNet disease categories in photoreceptors, discovery n_set >= 5, by discovery AUC (high to low)
gd <- raw[startsWith(gene_set, "RetNet::") & classes == "Rod+Cone" & readout == "zero_disp_excess" & matching == "pct_freq" &
            group == "discovery" & as.integer(n_set) >= 5]
gd <- gd[order(-as.numeric(auc), gene_set)]
lg$g_categories_with_n_set_ge5 <- nrow(gd)
abbr <- function(s) { s <- sub("^RetNet::", "", s); s <- gsub("autosomal dominant", "AD", s, fixed = TRUE)
  s <- gsub("autosomal recessive", "AR", s, fixed = TRUE); gsub("X-linked", "XL", s, fixed = TRUE) }
Gt <- rbindlist(lapply(gd$gene_set, function(gs) row_of("g", abbr(gs), gs, "Rod+Cone", "zero_disp_excess", "pct_freq")))
H1 <- rbindlist(lapply(seq_len(nrow(CLS)), function(i) row_of("h", CLS$label[i], "RetNet_all", CLS$classes[i], "zero_disp_excess", "pct_freq_spec",
                                                              "Specificity-matched", 1L)))
H2s <- list(list("Identity readout, photoreceptors", "RetNet_all", "Rod+Cone", "zero_within_excess"),
            list("Identity readout, anterior segment", "RetNet_all", ANT, "zero_within_excess"),
            list("CSNB (AR) genes in BC", "RetNet::Congenital stationary night blindness, autosomal recessive", "BC", "zero_disp_excess"),
            list("Cone/cone-rod dystrophy (AD) genes in cones", "RetNet::Cone or cone-rod dystrophy, autosomal dominant", "Cone", "zero_disp_excess"),
            list("Cone/cone-rod dystrophy (AR) genes in cones", "RetNet::Cone or cone-rod dystrophy, autosomal recessive", "Cone", "zero_disp_excess"),
            list("Optic atrophy (AD) genes in RGC", "RetNet::Optic atrophy, autosomal dominant", "RGC", "zero_disp_excess"))
H2 <- rbindlist(lapply(H2s, function(s) row_of("h", s[[1]], s[[2]], s[[3]], s[[4]], "pct_freq", NA_character_, 2L)))
Ht <- rbind(H1, H2)
lg$rows_drawn <- c(f = nrow(Ft), g = nrow(Gt), h = nrow(Ht)); lg$rows_skipped <- skipped; lg$rows_without_calibration_point <- no_cal

# ---------------------------------------------------------------- label folding and row positions
wrap_label <- function(s, max_mm, pt = 5.0) {
  W <- function(x) wmm(x, pt)
  if (W(s) <= max_mm) return(s)
  if (grepl(", ", s, fixed = TRUE)) {                      # coordinator: long names may be folded into two lines at the comma
    k <- regexpr(", ", s, fixed = TRUE)[1]; a <- substr(s, 1, k); b <- substr(s, k + 2, nchar(s))
    if (W(a) <= max_mm && W(b) <= max_mm) return(paste0(a, "\n", b))
  }
  tok <- regmatches(s, gregexpr("\\([^)]*\\)|[^ ]+", s))[[1]]   # words; "(9 classes)" stays one piece
  stopifnot(identical(paste(tok, collapse = " "), s))
  n <- length(tok); best <- NULL
  for (m in 0:(2^(n - 1) - 1)) {                             # every set of break points: fewest lines, then the narrowest widest line
    br <- as.logical(intToBits(m))[seq_len(n - 1)]
    lines <- character(0); cur <- tok[1]
    for (j in seq_len(n - 1)) if (br[j]) { lines <- c(lines, cur); cur <- tok[j + 1] } else cur <- paste(cur, tok[j + 1])
    lines <- c(lines, cur); w <- W(lines)
    if (all(w <= max_mm)) { sc <- c(length(lines), max(w))
      if (is.null(best) || sc[1] < best$sc[1] || (sc[1] == best$sc[1] && sc[2] < best$sc[2] - 1e-9)) best <- list(sc = sc, lines = lines) }
  }
  if (is.null(best)) stop("label cannot be folded into ", max_mm, " mm: ", s)
  paste(best$lines, collapse = "\n")
}
LINE_GAP <- .9; BLOCK_GAP <- 1.2; PAD <- .83
lay_y <- function(k, block) {
  pos <- numeric(length(k))
  for (i in seq_along(k)[-1]) pos[i] <- pos[i - 1] + (k[i - 1] + k[i]) / 2 + LINE_GAP + if (block[i] != block[i - 1]) BLOCK_GAP else 0
  y <- pos[length(pos)] - pos
  list(y = y, lim = c(-(k[length(k)] / 2 + PAD), y[1] + k[1] / 2 + PAD))
}
prep <- function(dt, lmax) {
  dt <- copy(dt)
  dt[, lab_w := vapply(label, wrap_label, "", max_mm = lmax)]
  dt[, k := lengths(strsplit(lab_w, "\n", fixed = TRUE))]
  dt[, `:=`(auc_d = as.numeric(auc_discovery), auc_c = as.numeric(auc_calibration), n_lab = sprintf("n = %s", n_discovery))]
  dt
}

make_panel <- function(d, ylim, xlab, margin_l = .6, clip = "on") {
  refs <- data.table(x = .5, what = factor(REF_LAB, levels = REF_LAB))
  ggplot(d, aes(y = y)) +
    geom_vline(data = refs, aes(xintercept = x, linetype = what, colour = what), linewidth = .25) +
    geom_point(data = d[is.finite(auc_c)], aes(x = auc_c, shape = "Calibration"), colour = GREY, fill = "white", size = .95, stroke = .3) +
    geom_point(aes(x = auc_d, shape = "Discovery"), colour = EXPR[4], fill = EXPR[4], size = 1.15, stroke = .25) +
    scale_linetype_manual(values = setNames("solid", REF_LAB), name = NULL) +
    scale_colour_manual(values = setNames(REFC, REF_LAB), name = NULL) +
    scale_shape_manual(values = c("Discovery" = 21, "Calibration" = 21), breaks = c("Discovery", "Calibration"), name = NULL,
                       guide = guide_legend(order = 1, override.aes = list(fill = c(EXPR[4], "white"), colour = c(EXPR[4], GREY), size = c(1.15, .95)))) +
    guides(linetype = guide_legend(order = 2, override.aes = list(linewidth = .35)), colour = guide_legend(order = 2)) +
    scale_x_continuous(breaks = XB, labels = function(v) sub("-", "−", as.character(round(v, 1)))) +
    scale_y_continuous(breaks = d$y, labels = d$lab_w, sec.axis = sec_axis(~ ., breaks = d$y, labels = d$n_lab)) +
    coord_cartesian(xlim = XL, ylim = ylim, expand = FALSE, clip = clip) +
    labs(x = xlab, y = NULL) + th +
    theme(axis.text.y = element_text(size = 5.0, colour = "#333333"), axis.title.x = element_text(size = 5.4),
          axis.text.x = element_text(size = 5.0), panel.grid.major.x = element_line(colour = "#EEEEEE", linewidth = .13),
          axis.line.y.right = element_blank(), axis.ticks.y.right = element_blank(),
          legend.position = "bottom", legend.direction = "vertical", legend.text = element_text(size = 5.0), legend.key.size = unit(2.0, "mm"),
          legend.margin = margin(0, 0, 0, 0), legend.box = "vertical", legend.box.margin = margin(-1.2, 0, 0, 0, "mm"), legend.spacing.y = unit(0, "mm"),
          plot.margin = margin(3, 1.2, .6, margin_l, "mm"))
}
geom_mm <- function(p, w_mm, h_mm) {             # panel geometry on a device of the panel size (as helpers_from_fig3.R panel_mm)
  tf <- tempfile(fileext = ".svg")
  svglite::svglite(tf, width = w_mm / 25.4, height = h_mm / 25.4, pointsize = 6, system_fonts = list(sans = "Arial", serif = "Arial", mono = "Arial"))
  on.exit({ invisible(grDevices::dev.off()); unlink(tf) })
  g <- ggplot2::ggplotGrob(p)
  ws <- .eye_units_mm(g$widths, w_mm, TRUE); hs <- .eye_units_mm(g$heights, h_mm, FALSE)
  P <- g$layout[grepl("^panel", g$layout$name), ][1, ]; A <- g$layout[g$layout$name == "axis-l", ][1, ]
  list(panel_w = sum(ws[P$l:P$r]), panel_h = sum(hs[P$t:P$b]), panel_x0 = sum(ws[seq_len(P$l - 1)]), axis_l_w = sum(ws[A$l:A$r]))
}
geo_log <- function(gm, ylim, d) list(panel_w_mm = gm$panel_w, panel_h_mm = gm$panel_h, panel_x0_mm = gm$panel_x0,
                                      mm_per_label_line = gm$panel_h / diff(ylim),
                                      label_column_mm = max(wmm(unlist(strsplit(d$lab_w, "\n", fixed = TRUE)))),
                                      axis_l_mm = gm$axis_l_w,
                                      labels_folded = d[k > 1, .(label, lab_w)])
prov <- function(L) list(script = SCRIPT, panel = sprintf("panel %s", L))

# f
Fp <- prep(Ft, Inf); lf <- lay_y(Fp$k, Fp$block); Fp[, y := lf$y]
pf <- make_panel(Fp, lf$lim, "AUC (zeroing response)\nRetNet genes by major class")
lg$geometry$f <- geo_log(geom_mm(pf, SZ$f[1], SZ$f[2]), lf$lim, Fp)
# g
Gp <- prep(Gt, LMAX); lgy <- lay_y(Gp$k, Gp$block); Gp[, y := lgy$y]
pg <- make_panel(Gp, lgy$lim, "AUC (zeroing response)\nRetNet disease categories\nin photoreceptors")
lg$geometry$g <- geo_log(geom_mm(pg, SZ$g[1], SZ$g[2]), lgy$lim, Gp)
# h (subheading = first layout row, no break and no point)
HEAD <- "Specificity-matched"
Hp <- prep(Ht, LMAX); lh <- lay_y(c(1L, Hp$k), c(1L, Hp$block)); y_head <- lh$y[1]; Hp[, y := lh$y[-1]]
head_w <- wmm(HEAD, face = "bold")
off <- .85 + 0.8 * (5.6 / 2) / 2 * 25.4 / 72
ml <- .6
for (it in 1:4) {
  ph0 <- make_panel(Hp, lh$lim, "AUC (zeroing response)\nOther prespecified comparisons", margin_l = ml, clip = "off")
  gh <- geom_mm(ph0, SZ$h[1], SZ$h[2])
  head_left <- gh$panel_x0 - off - head_w
  if (head_left >= .6 - 1e-6) break
  ml <- ml + (.6 - head_left) + .05
}
stopifnot(head_left >= .6 - 1e-6)
x_head <- XL[1] - off / gh$panel_w * diff(XL)
ph <- ph0 + annotate("text", x = x_head, y = y_head, label = HEAD, hjust = 1, vjust = .5, family = "Arial", fontface = "bold",
                     size = 5.0 / .pt, colour = "#333333")
lg$geometry$h <- c(geo_log(gh, lh$lim, Hp), list(subheading = HEAD, subheading_w_mm = head_w, subheading_left_mm = head_left, left_margin_mm = ml,
                                                  label_offset_theme_mm = off, label_offset_gtable_minus_labels_mm = gh$axis_l_w - max(wmm(unlist(strsplit(Hp$lab_w, "\n", fixed = TRUE)))),
                                                  subheading_x_auc = x_head, subheading_y = y_head))
for (L in c("f", "g", "h")) stopifnot(lg$geometry[[L]]$mm_per_label_line > 1.35, lg$geometry[[L]]$panel_w_mm > 14)

out_tab <- function(dt, with_sub = FALSE) {
  o <- dt[, .(row = seq_len(.N), label, label_on_figure = gsub("\n", " | ", lab_w, fixed = TRUE), gene_set, classes, readout, matching,
              n_discovery, auc_discovery, p_discovery, q_discovery, n_calibration, auc_calibration, p_calibration, q_calibration)]
  if (with_sub) { o[, subheading := dt$subheading]; setcolorder(o, c("row", "label", "label_on_figure", "subheading")) }
  o
}
wt <- function(d, n) {   # unquoted TSV (no field holds a tab, quote or line break)
  stopifnot(!any(vapply(d, function(v) any(grepl("[\t\n\"]", v)), TRUE))); dir.create(SRCD, showWarnings = FALSE, recursive = TRUE)
  tmp <- file.path(SRCD, paste0(".", n, ".tmp", Sys.getpid())); fwrite(d, tmp, sep = "\t", na = "NA", quote = FALSE); stopifnot(file.rename(tmp, file.path(SRCD, n))) }
if ("f" %in% only) { wt(out_tab(Fp), "SuppFig_03f_rows.tsv"); save_r_panel(pf, STEM[["f"]], SZ$f[1], SZ$f[2], OUT, provenance = prov("f")) }
if ("g" %in% only) { wt(out_tab(Gp), "SuppFig_03g_rows.tsv"); save_r_panel(pg, STEM[["g"]], SZ$g[1], SZ$g[2], OUT, provenance = prov("g")) }
if ("h" %in% only) { wt(out_tab(Hp, TRUE), "SuppFig_03h_rows.tsv"); save_r_panel(ph, STEM[["h"]], SZ$h[1], SZ$h[2], OUT, provenance = prov("h")) }
lgf <- file.path(SRCD, sprintf("SuppFig03_log_%s.json", paste(only, collapse = ""))); tmp <- paste0(lgf, ".tmp", Sys.getpid())
jsonlite::write_json(lg, tmp, auto_unbox = TRUE, pretty = TRUE, digits = NA, null = "null"); stopifnot(file.rename(tmp, lgf))
cat("SUPP 03 f-h DONE:", paste(only, collapse = " "), "\n")
