#!/usr/bin/env Rscript
# Figure 4, panels h and i.
#   h  enrichment of genes induced by dexamethasone in trabecular meshwork cells along the ranking of high against low readout
#   i  expression differences of ion transporters between non-pigmented and pigmented ciliary epithelium

HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(HERE, "..", "common", "lynkeus_common.R"))
suppressPackageStartupMessages({ library(gtable); library(ggh4x) })
DAT <- rel_path("analyses/figure_inputs/Figure4/data"); OUT <- NULL
C13 <- rel_path("analyses/ciliary_epithelium_layers"); C14 <- rel_path("analyses/outflow_glucocorticoid_response")
only <- c("h", "i")[vapply(c("h", "i"), want, TRUE)]
SCRIPT <- "fig4/render_fig4_hi.R"
OUTFLOW <- c("Fibroblast::JCT", "Fibroblast::BeamA", "Fibroblast::BeamB", "Fibroblast::CB_Fibro", "Pericyte::Pericyte1")   # palette order
TCOL <- setNames(eye_col("anterior_subtype", OUTFLOW), OUTFLOW)
TLAB <- eye_labels("anterior_subtype")[OUTFLOW]
stopifnot(identical(unname(TLAB), c("JCT", "Beam A", "Beam B", "CB fibroblast", "Pericyte")))
MID <- "#9A9A9A"
PW <- list(); PH <- list()
for (k in c("h", "i")) { s <- panel_size(paste0("Fig4", k)); PW[[k]] <- s[["W"]]; PH[[k]] <- s[["H"]] }
PROV <- list(); LOG <- list()
panel <- function(id, expr) tryCatch(expr, error = function(e) { cat(sprintf("PANEL %s FAILED: %s\n", id, conditionMessage(e))); LOG[[paste0("failed_", id)]] <<- conditionMessage(e) })
prov <- function(fn) list(script = SCRIPT, panel = fn)
legend_boxes <- function(p, W, H) {           # ggplot guide boxes, measured on a device of the panel's size
  grDevices::pdf(NULL, width = W / 25.4, height = H / 25.4); on.exit(grDevices::dev.off())
  lapply(.eye_ggplot_legend_boxes(p, W, H), `[[`, "box")
}

if ("h" %in% only) panel("h", {
  W <- PW[["h"]]; H <- PH[["h"]]; FSh <- 5.2
  TB <- fread(file.path(DAT, "4h_fgsea_runs.tsv")); CU <- fread(file.path(DAT, "4h_curves.tsv")); TK <- fread(file.path(DAT, "4h_ticks.tsv"))
  ref <- fread(file.path(C14, "c14_fgsea.tsv"))[grouping == "model" & pathway == "published_without_label_genes"]
  pl <- TB[run == "Pooled"]
  stopifnot(nrow(pl) == 1, pl$set_size == ref$size, pl$set_size == 111, pl$n_pairs == 119, abs(pl$NES - ref$NES) < 1e-9, abs(pl$q_printed - ref$padj) <= 1e-9 * ref$padj)
  RUNS <- c("Pooled", "JCT", "Beam A", "Beam B", "CB fibroblast")
  stopifnot(setequal(TB$run, RUNS), sum(TB[run != "Pooled"]$n_pairs) == 119)
  RCOL <- c(Pooled = "#3A3A3A", setNames(unname(TCOL[c("Fibroblast::JCT", "Fibroblast::BeamA", "Fibroblast::BeamB", "Fibroblast::CB_Fibro")]), RUNS[-1]))
  CU[, xr := x / n_ranked]; TK[, xr := x / n_ranked]
  CU[, run := factor(run, levels = RUNS)]; TK[, run := factor(run, levels = RUNS)]
  yr <- range(CU$y); span <- diff(yr)
  tk_h <- 0.058 * span; tk_gap <- 0.016 * span
  base <- min(yr[1], 0) - 0.07 * span
  TK[, row := as.integer(run)]; TK[, y0 := base - row * (tk_h + tk_gap)]; TK[, y1 := y0 + tk_h]
  y_lo <- min(TK$y0) - 0.02 * span
  qf <- function(q) ifelse(q >= 0.001, sprintf("%.3f", q), fmt_sci_q(q))
  TB <- TB[match(RUNS, run)]
  TB[, lab := ifelse(run == "Pooled", sprintf("Pooled, %d pairs", n_pairs), sprintf("%s, %d", run, n_pairs))]
  KX0 <- 0.44; KXL <- KX0 + 0.045; KXN <- 0.885; KXQ <- 1.0
  ymax_right <- max(CU[xr >= KX0 - 0.02]$y)
  plot_h_mm <- H - 3.0 - 0.6 - 7.2                                  # top margin, bottom margin, x axis + title (approx.)
  y_hi <- yr[2] + 0.04 * span
  repeat {
    dy <- 2.25 * (y_hi - y_lo) / plot_h_mm
    k_top <- y_hi - 0.3 * dy; k_bot <- k_top - 5.6 * dy
    if (k_bot >= ymax_right + 0.05 * span) break
    y_hi <- y_hi + 0.01 * span
  }
  KY <- k_top - (0:5) * dy - 0.5 * dy
  KT <- data.table(run = factor(RUNS, levels = RUNS), y = KY[-1], lab = TB$lab, nes = sub("^-", "−", sprintf("%.2f", TB$NES)), q = qf(TB$q_printed))
  ph <- ggplot() +
    geom_hline(yintercept = 0, linetype = "22", colour = "#64748B", linewidth = 0.25) +
    geom_line(data = CU[run != "Pooled"], aes(x = xr, y = y, colour = run), linewidth = 0.45) +
    geom_line(data = CU[run == "Pooled"], aes(x = xr, y = y, colour = run), linewidth = 0.68) +
    geom_segment(data = TK, aes(x = xr, xend = xr, y = y0, yend = y1, colour = run), linewidth = 0.16) +
    geom_segment(data = KT, aes(x = KX0, xend = KX0 + 0.032, y = y, yend = y, colour = run), linewidth = 0.6) +
    geom_text(data = KT, aes(x = KXL, y = y, label = lab), hjust = 0, size = FSh / .pt, family = "Arial", colour = INK) +
    geom_text(data = KT, aes(x = KXN, y = y, label = nes), hjust = 1, size = FSh / .pt, family = "Arial", colour = INK) +
    geom_text(data = KT, aes(x = KXQ, y = y, label = q), hjust = 1, size = FSh / .pt, family = "Arial", colour = INK) +
    annotate("text", x = c(KXN, KXQ), y = KY[1], label = c("NES", "q"), hjust = 1, size = FSh / .pt, family = "Arial", fontface = "italic", colour = "#555555") +
    scale_colour_manual(values = RCOL, guide = "none") +
    scale_x_continuous(breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1"), expand = c(0.01, 0.01)) +
    scale_y_continuous(breaks = function(l) { b <- pretty(c(min(yr[1], 0), yr[2]), n = 4); b[b >= min(yr[1], 0) - 0.05 * span & b <= yr[2] + 1e-9] },   # first render stopped at -0.2 while curves reach -0.40
                       labels = function(b) sub("^-", "−", format(b, trim = TRUE))) +
    coord_cartesian(ylim = c(y_lo, y_hi), expand = FALSE, clip = "off") +
    labs(x = "Gene rank, high vs low glucocorticoid read-out (fraction of ranked genes)",
         y = "Enrichment score, genes induced by\ndexamethasone in cultured TM cells") +
    theme_eye() +
    theme(axis.text = element_text(size = 5.2), axis.title = element_text(size = 5.6, lineheight = 0.95),
          plot.margin = margin(3.0, 1.2, 0.6, 0.6, "mm"))
  pa_h <- plot_area_mm(ph, W, H); xs_h <- function(v) pa_h[["x0"]] + (v + 0.01) / 1.02 * pa_h[["w"]]; ys_h <- function(v) pa_h[["y0"]] + (y_hi - v) / (y_hi - y_lo) * pa_h[["h"]]
  key_box <- list(c(xs_h(KX0) - 0.3, ys_h(KY[2] + 0.5 * dy), xs_h(KXL) + max(text_w(KT$lab, FSh)) + 0.3, ys_h(KY[6] - 0.5 * dy)))
  numbers <- sprintf("%s: %d pairs, %d genes in the set, NES %.2f, %s %s", TB$run, TB$n_pairs, TB$set_size, TB$NES,
                     ifelse(TB$run == "Pooled", "q (fgsea BH, as c14_fgsea.tsv)", "q (BH over the four subtypes)"), qf(TB$q_printed))
  PROV$h <- prov("panel h")
  save_r_panel(ph, "Fig4h", W, H, OUT, legend_boxes_mm = key_box, provenance = PROV$h)
  LOG$h <- list(runs = TB[, .(run, n_pairs, set_size, NES, q_printed)], key_rows_y = KY, y_range = c(y_lo, y_hi))
})

if ("i" %in% only) panel("i", {
  W <- PW[["i"]]; H <- PH[["i"]]; FSi <- 5.2
  Gd <- fread(file.path(C13, "c13_4j_display_genes.tsv")); V <- fread(file.path(C13, "c13_4j_display_donor_values.tsv"), colClasses = c(donor_id = "character"))
  E <- fread(file.path(C13, "c13_edger_npce_vs_pce.tsv"))
  stopifnot(nrow(Gd) == 15, all(Gd$gene %in% E$gene))
  Em <- E[match(Gd$gene, gene)]
  stopifnot(max(abs(Em$logFC - Gd$logFC)) < 1e-12, max(abs(Em$FDR - Gd$FDR) / Gd$FDR) < 1e-9)
  wv <- dcast(V, gene + donor_id ~ layer, value.var = "log2cpm1")
  stopifnot(!anyNA(wv$NPCE), !anyNA(wv$PCE))
  wv[, dlt := NPCE - PCE]
  S <- wv[, .(n = .N, mean = mean(dlt), sd = sd(dlt), n_pos = sum(dlt > 0), mN = mean(NPCE), mP = mean(PCE)), by = gene]
  S[, se := sd / sqrt(n)][, tc := qt(0.975, n - 1)][, lo := mean - tc * se][, hi := mean + tc * se]
  M <- merge(Gd, S, by = "gene")
  stopifnot(nrow(M) == 15, all(M$n == 49), all(M$n == M$n_donors), max(abs(M$mN - M$mean_log2cpm1_NPCE)) < 1e-9,
            max(abs(M$mP - M$mean_log2cpm1_PCE)) < 1e-9, all(M$n_pos == M$n_donors_NPCE_higher), all(sign(M$mean) == sign(M$logFC)))
  M <- M[match(Gd$gene, gene)]
  M[, y := 16 - seq_len(.N)]
  M[, side := ifelse(mean > 0, "NPCE", "PCE")]
  M[, same := ifelse(mean > 0, n_pos, n - n_pos)]
  M[, member := factor(ifelse(programme_member, "Model programme gene", "Other ion transporter"), levels = c("Model programme gene", "Other ion transporter"))]
  BCOL <- c(NPCE = unname(EYE_BROAD19_COL[["CB_NPCE"]]), PCE = unname(EYE_BROAD19_COL[["CB_PCE"]]))
  XLO <- min(M$lo) - 0.25; XM <- XLO - 0.55; XHI <- max(M$hi) + 0.25; XC <- XHI + 0.75
  YH <- max(M$y) + 0.95
  lab_pce <- data.table(x = -0.25, y = YH, lab = "Higher in PCE", col = BCOL[["PCE"]])
  lab_npce <- data.table(x = 0.25, y = YH, lab = "Higher in NPCE", col = BCOL[["NPCE"]])
  pi_ <- ggplot(M) +
    geom_vline(xintercept = 0, colour = "#8A8A8A", linewidth = 0.28) +
    geom_rect(aes(xmin = pmin(0, mean), xmax = pmax(0, mean), ymin = y - 0.33, ymax = y + 0.33, fill = side)) +
    geom_segment(aes(x = lo, xend = hi, y = y, yend = y), colour = INK, linewidth = 0.32) +
    geom_segment(aes(x = lo, xend = lo, y = y - 0.15, yend = y + 0.15), colour = INK, linewidth = 0.32) +
    geom_segment(aes(x = hi, xend = hi, y = y - 0.15, yend = y + 0.15), colour = INK, linewidth = 0.32) +
    geom_point(aes(x = XM, y = y, shape = member), fill = ifelse(M$programme_member, INK, "#FFFFFF"), colour = INK, size = 1.25, stroke = 0.35) +
    geom_text(aes(x = XC, y = y, label = sprintf("%d/%d", same, n)), size = FSi / .pt, family = "Arial", colour = "#444444") +
    annotate("text", x = XC, y = YH, label = "Donors", size = FSi / .pt, family = "Arial", fontface = "italic", colour = "#444444") +
    geom_text(data = lab_pce, aes(x = x, y = y, label = lab), hjust = 1, size = FSi / .pt, family = "Arial", fontface = "bold", colour = lab_pce$col) +
    geom_text(data = lab_npce, aes(x = x, y = y, label = lab), hjust = 0, size = FSi / .pt, family = "Arial", fontface = "bold", colour = lab_npce$col) +
    scale_fill_manual(values = BCOL, guide = "none") +
    scale_shape_manual(values = c("Model programme gene" = 22, "Other ion transporter" = 21), labels = c("Model programme gene" = "Model programme\ngene", "Other ion transporter" = "Other ion\ntransporter"), name = NULL) +
    guides(shape = guide_legend(override.aes = list(fill = c(INK, "#FFFFFF"), colour = INK, size = 1.3, stroke = 0.35)), x = guide_axis(cap = "both")) +
    scale_y_continuous(breaks = M$y, labels = M$gene) +
    scale_x_continuous(breaks = seq(-4, 4, 2), labels = c("−4", "−2", "0", "2", "4")) +
    coord_cartesian(xlim = c(XM - 0.45, XC + 0.55), ylim = c(0.4, 15.6), expand = FALSE, clip = "off") +
    labs(x = "Paired difference NPCE − PCE, log2(1 + CPM)", y = NULL) +
    theme_eye() +
    theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(),
          axis.text.y = element_text(size = FSi, face = "italic", colour = INK), axis.text.x = element_text(size = 5.2),
          legend.position = "inside", legend.position.inside = c(0.115, 0.985), legend.justification = c(0, 1),
          legend.text = element_text(size = 5.0, lineheight = 0.92), legend.key.size = unit(2.3, "mm"), legend.key.spacing.y = unit(0.5, "mm"), legend.margin = margin(0, 0, 0, 0),
          legend.background = element_rect(fill = "#FFFFFF", colour = NA),
          plot.margin = margin(3.0, 3.6, 0.6, 0.6, "mm"))                                                                    # right: half of the donor column stands beyond the axis range
  numbers <- sprintf("%s: %+.2f [%+.2f, %+.2f] log2(1+CPM), %d/49 donors same sign, edgeR logFC %+.2f, FDR %.1e%s", M$gene, M$mean, M$lo, M$hi, M$same,
                     M$logFC, M$FDR, ifelse(M$programme_member, " (programme gene)", ""))
  PROV$i <- prov("panel i")
  lb <- legend_boxes(pi_, W, H)
  save_r_panel(pi_, "Fig4i", W, H, OUT, legend_boxes_mm = list(), provenance = PROV$i)
  LOG$i <- list(genes = M$gene, same_sign = M$same, legend_boxes = lb)
})

cat("FIG4 h i DONE:", paste(names(PROV), collapse = " "), "\n")
if (any(grepl("^failed_", names(LOG)))) { cat("FAILED PANELS:", paste(sub("^failed_", "", grep("^failed_", names(LOG), value = TRUE)), collapse = " "), "\n"); quit(status = 1) }
