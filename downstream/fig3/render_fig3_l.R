#!/usr/bin/env Rscript
# Figure 3, panel l: perturbation ranking of inherited retinal disease genes (running enrichment of RetNet genes along the excess-displacement percentile).

HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(HERE, "..", "common", "lynkeus_common.R"))
DIN <- rel_path("analyses/figure_inputs/Figure3/data_v3")
DOUT <- src_path("Fig3"); dir.create(DOUT, showWarnings = FALSE, recursive = TRUE); OUT <- NULL
STEM <- "Fig3l"
SCRIPT <- "fig3/render_fig3_l.R"
wt <- function(d, n) { tmp <- file.path(DOUT, sprintf(".%s.tmp%d", n, Sys.getpid())); fwrite(d, tmp, sep = "\t"); stopifnot(file.rename(tmp, file.path(DOUT, n))) }
SIGNED <- list(n_set = 295L, n_other = 14725L, n_genes = 15020L, colours = c(pr = "#16324F", an = "#6D9EC1", name = "#A62B2B"),
               text = c("295 RetNet genes", "Photoreceptors: AUC 0.561", "P = 3.1 × 10⁻⁴", "calibration donors: 0.557",
                        "Anterior classes: AUC 0.464", "Top per category"),
               named = c(PDE6H = 30L, NR2E3 = 56L, SAMD7 = 175L, GNB3 = 215L, RHO = 218L, TULP1 = 342L))

INK <- "#1F1F1F"; MID <- "#9A9A9A"; FS <- 5.0
FS_L <- 5.0
LN_L_MM <- 1.95
EXPR <- eye_ramp("ramp_expression"); DIV <- eye_ramp("ramp_diverging")
C_PR <- EXPR[5]; C_AN <- EXPR[3]; C_NAME <- DIV[length(DIV)]
cat("colours: photoreceptors", C_PR, "anterior", C_AN, "named genes", C_NAME, "\n")
stopifnot(toupper(c(C_PR, C_AN, C_NAME)) == toupper(SIGNED$colours))
W <- panel_size("Fig3l")[["W"]]; H <- panel_size("Fig3l")[["H"]]

pg <- fread(file.path(DIN, "3l_per_gene_photoreceptor_percentiles.tsv")); pa <- fread(file.path(DIN, "3l_per_gene_anterior_percentiles.tsv"))
tt <- unique(fread(file.path(DIN, "3l_enrichment_all_tests.tsv")))
pg[, in_retnet := as.logical(in_retnet)]; pa[, in_retnet := as.logical(in_retnet)]
sel <- function(cls_re, grp) tt[gene_set == "RetNet_all" & grepl(cls_re, classes) & readout == "zero_disp_excess" & group == grp & matching == "pct_freq"]
prim <- sel("^Rod\\+Cone$", "discovery"); ant <- sel("^CB_NPCE\\+", "discovery"); cal <- sel("^Rod\\+Cone$", "calibration")
stopifnot(nrow(prim) == 1, nrow(ant) == 1, nrow(cal) == 1, prim$n_set == sum(pg$in_retnet), ant$n_set == sum(pa$in_retnet))
# the numbers printed in the panel are recomputed from the per-gene table and must equal the test table
w <- wilcox.test(pg[in_retnet == TRUE]$pct_freq, pg[in_retnet == FALSE]$pct_freq)
auc <- as.numeric(w$statistic) / (sum(pg$in_retnet) * sum(!pg$in_retnet))
stopifnot(abs(auc - prim$auc) < 1e-6, abs(w$p.value - prim$p) / prim$p < 1e-3)
stopifnot(nrow(pg) == SIGNED$n_genes, !anyDuplicated(pg$gene), prim$n_set == SIGNED$n_set, prim$n_other == SIGNED$n_other,
          prim$n_set + prim$n_other == nrow(pg))

curve <- function(d) {
  st <- setNames(d$pct_freq, d$gene); st <- sort(st[!duplicated(names(st))], decreasing = TRUE)
  ep <- fgsea::plotEnrichment(d[in_retnet == TRUE]$gene, st, gseaParam = 0)
  gb <- ggplot_build(ep)$data
  cv <- as.data.frame(gb[[1]]); tk <- as.data.frame(gb[[2]])
  list(cv = data.table(x = cv$x / length(st), y = cv$y), tk = data.table(x = tk$x / length(st)), n = length(st), rank = match(d[in_retnet == TRUE]$gene, names(st)), genes = d[in_retnet == TRUE]$gene)
}
set.seed(20261208)
cp <- curve(pg); ca <- curve(pa)
stopifnot(nrow(cp$tk) == sum(pg$in_retnet), max(cp$cv$y) > 0, cp$n == SIGNED$n_genes)
top <- data.table(gene = cp$genes, rank = cp$rank)[order(rank)]
rn <- fread(file.path(DIN, "3l_retnet_ird_genes.tsv"))
rn[, sym := ifelse(nzchar(hgnc_current), hgnc_current, gene)]
CATS <- c("Retinitis pigmentosa, autosomal recessive", "Retinitis pigmentosa, autosomal dominant", "Cone or cone-rod dystrophy", "Leber congenital amaurosis",
          "Congenital stationary night blindness", "Macular degeneration")
lab <- NULL
for (ct in CATS) {
  g <- unique(rn[startsWith(retnet_category, ct)]$sym)
  cand <- top[gene %in% g & !grepl("^MT-", gene) & !(gene %in% lab$gene)]
  if (nrow(cand)) lab <- rbind(lab, cbind(cand[1], category = ct))
}
stopifnot(nrow(lab) == length(CATS), !anyDuplicated(lab$gene))
lab[, x := rank / cp$n]
lab <- lab[order(rank)]
stopifnot(identical(lab$gene, names(SIGNED$named)), identical(as.integer(lab$rank), unname(SIGNED$named)))
fmt_p <- function(p) { e <- floor(log10(p)); sup <- c("⁰", "¹", "²", "³", "⁴", "⁵", "⁶", "⁷", "⁸", "⁹")
  sprintf("%.1f × 10⁻%s", p / 10^e, paste(sup[as.integer(strsplit(as.character(abs(e)), "")[[1]]) + 1], collapse = "")) }
stopifnot(prim$p < 1)
printed <- c(sprintf("%d RetNet genes", prim$n_set), sprintf("Photoreceptors: AUC %.3f", prim$auc), sprintf("P = %s", fmt_p(prim$p)),
             sprintf("calibration donors: %.3f", cal$auc), sprintf("Anterior classes: AUC %.3f", ant$auc), "Top per category")
stopifnot(identical(printed, SIGNED$text))
yr <- range(c(cp$cv$y, ca$cv$y)); sp <- diff(yr)
tk_h <- 0.075 * sp; y_tk0 <- yr[1] - 2.3 * tk_h
y_top <- yr[2] + 0.66 * sp; y_bot <- y_tk0 - 0.15 * tk_h
upm <- (y_top - y_bot) / 37.5                 # data units per mm of plot height (plot area about 37.5 mm tall)
LN <- 1.95 * upm                              # line pitch of the text blocks
LN_L <- LN_L_MM * upm
txt <- function(x, i, label, col, hjust, face = "plain", size = FS, pitch = LN) annotate("text", x = x, y = y_top - 0.2 * upm - (i - 1) * pitch, hjust = hjust, vjust = 1, label = label, family = "Arial", fontface = face, size = size / .pt, colour = col)
pl <- ggplot() +
  geom_hline(yintercept = 0, linetype = "22", colour = MID, linewidth = .25) +
  geom_line(data = ca$cv, aes(x, y), colour = C_AN, linewidth = .45, linetype = "22") +
  geom_line(data = cp$cv, aes(x, y), colour = C_PR, linewidth = .68) +
  geom_segment(data = cp$tk, aes(x = x, xend = x, y = y_tk0, yend = y_tk0 + tk_h), colour = INK, linewidth = .16) +
  geom_segment(data = lab, aes(x = x, xend = x, y = y_tk0, yend = y_tk0 + 1.7 * tk_h), colour = C_NAME, linewidth = .3) +
  # right block: the statistics, each line in the colour of its curve
  txt(.99, 1, sprintf("%d RetNet genes", prim$n_set), INK, 1) +                                   # revision 2
  txt(.99, 2, sprintf("Photoreceptors: AUC %.3f", prim$auc), C_PR, 1) +
  txt(.99, 3, sprintf("P = %s", fmt_p(prim$p)), C_PR, 1) +
  txt(.99, 4, sprintf("calibration donors: %.3f", cal$auc), C_PR, 1) +
  txt(.99, 5, sprintf("Anterior classes: AUC %.3f", ant$auc), C_AN, 1) +
  # left block: the named genes (highest-ranked per disease category), marked in the barcode by the longer coloured ticks
  txt(.015, 1, "Top per category", C_NAME, 0, size = FS_L, pitch = LN_L) +                          # revision 1
  lapply(seq_len(nrow(lab)), function(i) txt(.015, i + 1, lab$gene[i], C_NAME, 0, face = "italic", size = FS_L, pitch = LN_L)) +
  scale_x_continuous(breaks = c(0, .5, 1), labels = c("Top", "", "Bottom"), expand = c(0.012, 0.012)) +
  scale_y_continuous(limits = c(y_bot, y_top), breaks = scales::breaks_extended(4)(c(yr[1], yr[2])), labels = function(v) gsub("-", "−", sprintf("%g", round(v, 3)), fixed = TRUE)) +
  labs(x = "Zeroing rank (within bins)", y = "Running enrichment score") +
  theme_eye() + theme(axis.text = element_text(size = 5.2), axis.title = element_text(size = 5.6), plot.margin = margin(3.0, 2.0, .6, .6, "mm"))
wt(cp$cv, paste0(STEM, "_drawn_curve_photoreceptors.tsv")); wt(ca$cv, paste0(STEM, "_drawn_curve_anterior.tsv"))
wt(top, paste0(STEM, "_drawn_set_gene_ranks.tsv")); wt(lab, paste0(STEM, "_drawn_named_genes.tsv"))
ix_pr <- which.max(cp$cv$y); ix_an <- which.min(ca$cv$y)
END_LABELS_FIXED <- 0L
fix_end_labels <- function(gt) {
  n <- 0L
  walk <- function(g) {
    if (inherits(g, "text") && is.character(g$label) && all(c("Top", "Bottom") %in% g$label)) {
      lb <- g$label
      g$x <- do.call(grid::unit.c, lapply(seq_along(lb), function(i) if (lb[i] == "Top") unit(0, "npc") else if (lb[i] == "Bottom") unit(1, "npc") else g$x[i]))
      g$hjust <- ifelse(lb == "Top", 0, ifelse(lb == "Bottom", 1, 0.5))
      n <<- n + 1L
      return(g)
    }
    if (inherits(g, "gtable")) { for (k in seq_along(g$grobs)) g$grobs[[k]] <- walk(g$grobs[[k]]); return(g) }
    if (inherits(g, "gTree")) { for (k in seq_along(g$children)) g$children[[k]] <- walk(g$children[[k]]); return(g) }
    g
  }
  ia <- which(gt$layout$name == "axis-b"); stopifnot(length(ia) == 1L)
  gt$grobs[[ia]] <- walk(gt$grobs[[ia]])
  stopifnot(n == 1L)
  END_LABELS_FIXED <<- END_LABELS_FIXED + n
  gt
}
draw_l <- function() { grid::grid.newpage(); gt <- fix_end_labels(ggplotGrob(pl)); grid::grid.draw(gt) }   # order of print.ggplot
numbers <- sprintf("AUC %.4f, P %.3g, n set %d, n other %d; calibration AUC %.4f; anterior AUC %.4f; max running score %.3f at rank fraction %.3f; anterior min %.3f; named: %s",
                   prim$auc, prim$p, prim$n_set, prim$n_other, cal$auc, ant$auc, max(cp$cv$y), cp$cv$x[ix_pr], min(ca$cv$y), paste(sprintf("%s (%s, rank %d)", lab$gene, lab$category, lab$rank), collapse = "; "))
save_r_panel(draw_l, STEM, W, H, OUT,
             provenance = list(script = SCRIPT, panel = "panel l", printed_text = c(printed, lab$gene)))
stopifnot(END_LABELS_FIXED == 2L)
LOG <- list(stem = STEM, out = OUT, numbers = numbers, printed_text = c(printed, lab$gene),
            primary = list(auc = prim$auc, p = prim$p, n_set = prim$n_set, n_other = prim$n_other, wilcox_auc_recomputed = auc, wilcox_p_recomputed = w$p.value),
            calibration = list(auc = cal$auc, n_set = cal$n_set, n_other = cal$n_other), anterior = list(auc = ant$auc, n_set = ant$n_set, n_other = ant$n_other),
            n_genes_photoreceptor_ranking = cp$n, n_genes_anterior_ranking = ca$n,
            named = lab[, .(gene, rank, category, x)], colours = list(photoreceptors = C_PR, anterior = C_AN, named = C_NAME),
            font_pt = list(statistics_block = FS, named_gene_block = FS_L, axis_text = 5.2, axis_title = 5.6),
            upper_left_line_pitch_mm = LN_L_MM, end_label_grobs_changed_per_device = END_LABELS_FIXED / 2)
tmp <- file.path(DOUT, sprintf(".fig3_r_l_v3_log.json.tmp%d", Sys.getpid()))
jsonlite::write_json(LOG, tmp, auto_unbox = TRUE, pretty = TRUE, digits = NA); stopifnot(file.rename(tmp, file.path(DOUT, paste0(STEM, "_log.json"))))
cat(sprintf("DONE auc=%.4f p=%.3g n_set=%d maxES=%.3f minES_ant=%.3f\n", auc, w$p.value, sum(pg$in_retnet), max(cp$cv$y), min(ca$cv$y)))
print(lab)
cat("FIG3_L_V3_DONE", STEM, "\n")
