#!/usr/bin/env Rscript
# Figure 3, panels b, e and k.
#   b  change of the identity readout of each cell under the three edits of GRM6
#   e  pairwise correlation of the zeroing responses of the reproduced genes, with a clustering tree
#   k  correlation network among the top-responding genes in rod bipolar cells

HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(HERE, "..", "common", "lynkeus_common.R"))
F3 <- rel_path("analyses/perturbation_figure_inputs"); OLD <- rel_path("analyses/figure_inputs/Figure3/base")
DAT <- src_path("Fig3"); dir.create(DAT, showWarnings = FALSE, recursive = TRUE); OUT <- NULL
only <- c("b", "e", "k")[vapply(c("b", "e", "k"), want, TRUE)]
SCRIPT <- "fig3/render_fig3_bek.R"
MID <- "#9A9A9A"; FS <- 5.2
PW <- list(); PH <- list()
for (k in c("b", "e", "k")) { s <- panel_size(paste0("Fig3", k)); PW[[k]] <- s[["W"]]; PH[[k]] <- s[["H"]] }
DIV <- eye_ramp("ramp_diverging"); EXPR <- eye_ramp("ramp_expression"); SCORE <- eye_ramp("ramp_score")
PROV <- list(); LOG <- list()
panel <- function(id, expr) tryCatch(expr, error = function(e) { cat(sprintf("PANEL %s FAILED: %s\n", id, conditionMessage(e))); LOG[[paste0("failed_", id)]] <<- conditionMessage(e) })
prov <- function(fn) list(script = SCRIPT, panel = fn)
mns <- function(s) gsub("-", "−", s, fixed = TRUE)                 # typographic minus
num_lab <- function(v) mns(sprintf("%g", round(v, 6)))
lgl <- function(x) as.logical(as.character(x))
wt <- function(d, n) { n <- sub("^3", "Fig3", n); tmp <- file.path(DAT, paste0(".", n, ".tmp")); fwrite(d, tmp, sep = "\t", na = "NA"); stopifnot(file.rename(tmp, file.path(DAT, n))) }
pyv <- fromJSON(file.path(OLD, "data/fig3_py_values.json"))

txt_w_mm <- function(s, pt, italic = FALSE, bold = FALSE) systemfonts::string_width(s, family = "Arial", italic = italic, weight = if (bold) "bold" else "normal", size = pt, res = 72) / 72 * 25.4
key_text <- function(label, x, y, size = 5.2, face = "plain", col = "#222222", just = "left")
  grid.text(label, x = unit(x, "mm"), y = unit(y, "mm"), just = c(just, "centre"), gp = gpar(fontsize = size, fontfamily = "Arial", fontface = face, col = col))
key_pt <- function(x, y, fill, col, size_mm = 1.6, lwd = .55, pch = 21)
  grid.points(unit(x, "mm"), unit(y, "mm"), pch = pch, size = unit(size_mm, "mm"), gp = gpar(fill = fill, col = col, lwd = lwd))
sym_t <- function(x) ifelse(abs(x) <= 10, .6 * x / 10, sign(x) * (.6 + log10(abs(x) / 10)))     # x in units of 10^-5
panel_box <- function(p, w_mm, h_mm) {
  tf <- tempfile(fileext = ".svg")
  svglite::svglite(tf, width = w_mm / 25.4, height = h_mm / 25.4, pointsize = 6, system_fonts = list(sans = "Arial", serif = "Arial", mono = "Arial"))
  on.exit({ invisible(grDevices::dev.off()); unlink(tf) })
  g <- ggplot2::ggplotGrob(p)
  ws <- .eye_units_mm(g$widths, w_mm, TRUE); hs <- .eye_units_mm(g$heights, h_mm, FALSE)
  L <- g$layout[grepl("^panel", g$layout$name), ][1, ]
  c(x0 = sum(ws[seq_len(L$l - 1)]), y0 = sum(hs[seq_len(L$t - 1)]), w = sum(ws[L$l:L$r]), h = sum(hs[L$t:L$b]))
}

# ======================================================================================================================= b
if ("b" %in% only) panel("b", {
  suppressPackageStartupMessages(library(ggbeeswarm))
  W <- PW[["b"]]; H <- PH[["b"]]
  ex <- fread(file.path(F3, "f3b.tsv"))
  stopifnot(nrow(ex) == 228, setequal(ex$op, c("zero", "minus2", "plus2")), uniqueN(ex$global_row) == 76, all(ex[, .N, by = op]$N == 76),
            !anyNA(ex$identity_v2_within_axis), all(ex$displacement_v2 > 0), uniqueN(ex$donor_id) == pyv$a$n_donors)
  st <- ex[, .(imean = mean(identity_v2_within_axis) * 1e4, imed = median(identity_v2_within_axis) * 1e4, dmed = median(displacement_v2) * 1e3, n = .N,
               n_pos = sum(identity_v2_within_axis > 0)), by = op]
  for (o in st$op) stopifnot(abs(st[op == o]$imean - pyv$b$per_op[[o]]$identity_mean_x1e4) < 1e-4,
                             abs(st[op == o]$dmed - pyv$b$per_op[[o]]$displacement_median_x1e3) < 1e-4)
  OPS <- c("zero", "minus2", "plus2"); OPL <- c(zero = "zero", minus2 = "−2 bins", plus2 = "+2 bins")          # the words of panel a
  OPC <- c(zero = SCORE[5], minus2 = SCORE[3], plus2 = EXPR[4])
  st <- st[match(OPS, op)]
  db <- data.table(global_row = ex$global_row, donor_id = ex$donor_id, op = ex$op, xi = match(ex$op, OPS), v4 = ex$identity_v2_within_axis * 1e4, disp = ex$displacement_v2 * 1e3)
  db[, v := sym_t(v4)]; n_lin <- sum(abs(db$v4) <= 10)
  YL <- range(db$v) + c(-.08, .08)
  pb <- ggplot(db, aes(xi, v, group = xi)) +
    geom_hline(yintercept = 0, linetype = "22", colour = MID, linewidth = .28) +
    geom_boxplot(aes(fill = op), outlier.shape = NA, width = 0.62, colour = INK, linewidth = 0.3, show.legend = FALSE) +
    ggbeeswarm::geom_quasirandom(aes(colour = op), width = 0.26, size = pt_mm(0.62), stroke = 0, shape = 16, show.legend = FALSE) +
    scale_fill_manual(values = stats::setNames(blend_hex(unname(OPC), 0.26), names(OPC))) + scale_colour_manual(values = OPC) +
    scale_x_continuous(breaks = 1:3, labels = unname(OPL[OPS]), limits = c(0.45, 3.55), expand = c(0, 0),
                       sec.axis = dup_axis(labels = sprintf("%.1f", st$dmed), name = "Median overall\ndisplacement (×10⁻³)")) +
    scale_y_continuous(breaks = sym_t(c(-40, -20, -10, 0, 10, 20)), labels = mns(c("-40", "-20", "-10", "0", "10", "20")), limits = YL, expand = c(0, 0)) +
    labs(x = "*GRM6* input edit", y = "Identity readout (×10⁻⁴, symlog)") +
    theme_eye() +
    theme(axis.text.x.bottom = element_text(size = FS, colour = INK), axis.text.x.top = element_text(size = 5.0, colour = "#222222"), axis.ticks.x.top = element_blank(), axis.line.x.top = element_blank(),
          axis.title.x.bottom = ggtext::element_markdown(size = 5.4), axis.title.x.top = element_text(size = 5.0, colour = "#333333", lineheight = 0.95, margin = margin(b = 0.4, unit = "mm")),
          axis.text.y = element_text(size = 5.0), axis.title.y = element_text(size = 5.4), plot.margin = margin(3.0, 0.8, 0.6, 0.6, "mm"))
  wt(data.table(global_row = ex$global_row, donor_id = ex$donor_id, op = ex$op, identity_x1e4 = db$v4, identity_symlog = db$v, overall_displacement_x1e3 = db$disp), "3b_cells_drawn.tsv")
  PROV$b <- prov("panel b")
  save_r_panel(pb, "Fig3b", W, H, OUT, provenance = PROV$b)
  LOG$b <- list(per_op = st, n_cells = uniqueN(ex$global_row), n_donors = uniqueN(ex$donor_id), symlog_limits = YL, n_linear_part = n_lin, ggbeeswarm = as.character(utils::packageVersion("ggbeeswarm")))
})

if ("e" %in% only) panel("e", {
  suppressPackageStartupMessages(library(ggdendro))
  W <- PW[["e"]]; H <- PH[["e"]]; UPC <- DIV[5]; DNC <- DIV[1]                  # the two ends of the diverging ramp, as in panels d and i
  e3 <- fread(file.path(OLD, "data/3e_bubbles.tsv"))
  RDN <- c("Identity, discovery donors", "Identity, calibration donors", "Displacement, discovery donors")
  stopifnot(nrow(e3) == 72, setequal(e3$readout, RDN), all(e3[, .N, by = readout]$N == 24), !anyNA(e3$value))
  w <- dcast(e3, gene + group ~ readout, value.var = "value")
  setnames(w, RDN, c("disc", "cal", "disp"))
  fe <- fread(file.path(F3, "f3e.tsv")); fe[, `:=`(core_panel = lgl(core_panel), lab = lgl(is_label_gene))]
  core <- fe[core_panel == TRUE]
  stopifnot(nrow(core) == 58, !anyDuplicated(core$gene), all(lgl(core$core_library_rule)), !anyNA(core$lab))
  top24 <- core[order(-abs(identity_discovery))][seq_len(24)]$gene
  stopifnot(nrow(w) == 24, setequal(w$gene, top24))
  m <- core[match(w$gene, gene)]
  fd <- fread(file.path(F3, "f3d.tsv"))
  stopifnot(max(abs(w$disc - m$identity_discovery * 1e5)) < 1e-6, max(abs(w$cal - m$replication_calibration_donors * 1e5)) < 1e-6)
  w[, lab := m$lab]
  stopifnot(identical(w[lab == TRUE]$gene, "LDHA"))
  n_nom <- fd[identity_nominee == 1, .N]; n_rob <- fd[identity_robust == 1, .N]
  stopifnot(n_nom == 142, n_rob == 58, fd[identity_robust == 1 & identity_effect > 0, .N] == 26, setequal(fd[identity_robust == 1]$gene, core$gene),
            all(sign(w$cal) == sign(w$disc)), w[disc > 0, .N] == 11, w[disc < 0, .N] == 13)
  # ---- correlations of the zeroing responses (code/fig3/prep_fig3e.py)
  pr <- fread(file.path(DAT, "Fig3e_response_correlation.tsv")); rec <- jsonlite::fromJSON(file.path(DAT, "Fig3e_record.json"))
  stopifnot(nrow(pr) == 58 * 57 / 2, setequal(c(pr$gene_a, pr$gene_b), core$gene), !anyNA(pr$r_discovery), all(abs(pr$r_discovery) <= 1), rec$genes == 58)
  n <- 24; G0 <- w$gene
  M <- diag(1, n); dimnames(M) <- list(G0, G0); M2 <- matrix(NA_real_, n, n, dimnames = list(G0, G0)); diag(M2) <- 1
  q <- pr[gene_a %in% G0 & gene_b %in% G0]; stopifnot(nrow(q) == n * (n - 1) / 2)
  M[cbind(q$gene_a, q$gene_b)] <- q$r_discovery; M[cbind(q$gene_b, q$gene_a)] <- q$r_discovery
  M2[cbind(q$gene_a, q$gene_b)] <- q$r_calibration; M2[cbind(q$gene_b, q$gene_a)] <- q$r_calibration
  hc <- stats::hclust(stats::as.dist(1 - M), method = "average")               # the linkage of panel k (f3_inputs.py: average linkage on 1 - r)
  G <- G0[hc$order]; w <- w[match(G, gene)]; w[, k := seq_len(.N)]
  KB <- 2L; repeat { cl <- stats::cutree(hc, k = KB)[G]; if (sum(table(cl) > 1) >= 2 || KB >= n) break; KB <- KB + 1L }      # branches: the tree is cut into the smallest number of branches of which at least two hold more than one gene (a gene that stands alone under the root does not count)
  stopifnot(length(rle(unname(cl))$lengths) == KB)                             # every branch is one run along the tree
  run <- rle(unname(cl)); B <- data.table(to = cumsum(run$lengths)); B[, from := to - run$lengths + 1L]; B[, size := to - from + 1L]
  B[, `:=`(pos = vapply(seq_len(.N), function(a) w[from[a]:to[a]][disc > 0, .N], 0L), neg = vapply(seq_len(.N), function(a) w[from[a]:to[a]][disc < 0, .N], 0L))]
  B[, name := fifelse(size < 2, "", fifelse(pos == size, "Towards RB identity", fifelse(neg == size, "Away from RB identity", sprintf("%d towards, %d away", pos, neg))))]
  iu <- upper.tri(M)
  sg <- sign(stats::setNames(m$identity_discovery, G0)); same <- outer(sg, sg, "==")
  r_same <- mean(M[iu & same]); r_opp <- mean(M[iu & !same]); ok2 <- iu & is.finite(M2)
  rho12 <- stats::cor(M[ok2], M2[ok2], method = "spearman")
  cat(sprintf("3e: branches %s; mean r, same direction %.3f, opposite %.3f; discovery against calibration matrix, Spearman %.3f over %d pairs\n", paste(sprintf("%s (%d)", B$name, B$size), collapse = " | "), r_same, r_opp, rho12, sum(ok2)))
  FS <- 5.0; LABW <- max(txt_w_mm(G, FS, italic = TRUE)); GAP <- 0.75; DOT <- 0.95; TG <- 1.3
  S <- min((W - 2 * ((GAP + DOT + TG + LABW) / sqrt(2) + 0.6)) / (n - 0.5), 2.62)      # horizontal step between two genes along the upper edge; the names of both lower edges end inside the panel
  X0 <- (W - S * (n - 1)) / 2; xk <- X0 + S * (seq_len(n) - 1)
  TREE_H <- 6.4; STRIP <- 1.75; YT <- H - 3.4 - 2.6 - TREE_H - 2 * STRIP - 0.9       # upper edge of the triangle
  cat(sprintf("3e geometry: longest name %.2f mm, step %.3f mm, tile edge %.3f mm\n", LABW, S, S / sqrt(2))); for (kk in 2:6) { cc <- stats::cutree(hc, k = kk)[G]; cat("  k =", kk, ":", paste(sprintf("%d(%d+,%d-)", rle(unname(cc))$lengths, vapply(split(sign(w$disc), factor(cc, unique(cc))), function(z) sum(z > 0), 0L), vapply(split(sign(w$disc), factor(cc, unique(cc))), function(z) sum(z < 0), 0L)), collapse = " "), "\n") }
  stopifnot(S / sqrt(2) >= 1.66, YT - S * n / 2 - (GAP + DOT + TG + LABW) / sqrt(2) > 0.6)
  RLIM <- ceiling(max(abs(M[upper.tri(M)])) * 10) / 10                         # the colours end at the largest |r| of the 24 genes, rounded up to one decimal
  rcol <- function(v) { f <- grDevices::colorRamp(DIV, space = "Lab")((pmin(pmax(v, -RLIM), RLIM) / RLIM + 1) / 2); grDevices::rgb(f[, 1], f[, 2], f[, 3], maxColorValue = 255) }
  SLIM <- 120; scol <- function(v) rcol(pmin(pmax(v, -SLIM), SLIM) / SLIM * RLIM)
  P <- as.data.table(t(utils::combn(n, 2))); setnames(P, c("j", "i")); P[, r := M[cbind(G[i], G[j])]]
  P[, `:=`(cx = (xk[i] + xk[j]) / 2, cy = YT - S * (i - j) / 2, id = seq_len(.N))]
  poly <- P[, .(x = cx + c(0, S / 2, 0, -S / 2), y = cy + c(S / 2, 0, -S / 2, 0), fill = rcol(r)), by = id]
  # frames of the two branches: the triangle of every pair of genes within a branch
  fr <- rbindlist(lapply(seq_len(nrow(B)), function(a) if (B$size[a] < 2) NULL else data.table(g = a, x = c(xk[B$from[a]] - S / 2, (xk[B$from[a]] + xk[B$to[a]]) / 2, xk[B$to[a]] + S / 2),
                                                                                              y = c(YT, YT - S * (B$to[a] - B$from[a] + 1) / 2, YT))))
  dd <- ggdendro::dendro_data(stats::as.dendrogram(hc), type = "rectangle")$segments; hmax <- max(dd$y, dd$yend)
  Y0 <- YT + 2 * STRIP + 0.9                                                    # foot of the tree
  seg <- data.table(x = X0 + S * (dd$x - 1), xend = X0 + S * (dd$xend - 1), y = Y0 + dd$y / hmax * TREE_H, yend = Y0 + dd$yend / hmax * TREE_H)
  st <- rbind(data.table(k = w$k, row = 1L, v = w$disc), data.table(k = w$k, row = 2L, v = w$cal)); st[, `:=`(x0 = xk[k] - S / 2, x1 = xk[k] + S / 2, y1 = YT + 0.45 + (3 - row) * STRIP, fill = scol(v))]; st[, y0 := y1 - STRIP + 0.12]
  # names along the two lower edges: row k ends on the left edge, column k on the right edge
  q2 <- 1 / sqrt(2)
  LL <- data.table(k = w$k, gene = w$gene, lab = w$lab, sgn = sign(w$disc), ex = xk[1] + S * (w$k - 1) / 2 - S / 4, ey = YT - S * (w$k - 1) / 2 - S / 4)
  RR <- data.table(k = w$k, gene = w$gene, lab = w$lab, sgn = sign(w$disc), ex = xk[n] - S * (n - w$k) / 2 + S / 4, ey = YT - S * (n - w$k) / 2 - S / 4)
  LL[, `:=`(dx = ex - (GAP + DOT / 2) * q2, dy = ey - (GAP + DOT / 2) * q2, tx = ex - (GAP + DOT + TG) * q2, ty = ey - (GAP + DOT + TG) * q2)]
  RR[, `:=`(dx = ex + (GAP + DOT / 2) * q2, dy = ey - (GAP + DOT / 2) * q2, tx = ex + (GAP + DOT + TG) * q2, ty = ey - (GAP + DOT + TG) * q2)]
  DD <- rbind(LL, RR); DD[, dcol := fifelse(sgn > 0, UPC, DNC)]
  # keys: correlation and identity change (lower left), dots and count (lower right)
  KX <- 3.0; KW <- 15; KY1 <- 13.0; KY2 <- 6.4; bar <- function(x, y, cols) { nb <- length(cols); xx <- seq(x, x + KW, length.out = nb + 1); data.table(x0 = xx[-(nb + 1)], x1 = xx[-1], y0 = y, y1 = y + 1.3, fill = cols) }
  kb <- rbind(bar(KX, KY1, rcol(seq(-RLIM, RLIM, length.out = 60))), bar(KX, KY2, scol(seq(-SLIM, SLIM, length.out = 60))))
  kt <- rbind(data.table(x = KX + KW * c(0, 0.5, 1), y = KY1 - 0.5, t = c(mns(sprintf("%g", -RLIM)), "0", sprintf("%g", RLIM))), data.table(x = KX + KW * c(0, 0.5, 1), y = KY2 - 0.5, t = c(mns(sprintf("-%d", SLIM)), "0", sprintf("%d", SLIM))))
  KD <- c("Towards RB identity", "Away from RB identity", "Label gene of a", "state sentence"); KDX <- W - 0.9 - max(txt_w_mm(KD, FS)); KDY <- c(13.2, 11.0, 8.8, 6.9)
  CNT <- c(sprintf("%d of %d nominees reproduced;", n_rob, n_nom), sprintf("the %d largest shown", n))
  pe <- mm_canvas(W, H) +
    geom_polygon(data = poly, aes(x, y, group = id), fill = poly$fill, colour = "#FFFFFF", linewidth = 0.12) +
    geom_path(data = fr, aes(x, y, group = g), colour = "#111111", linewidth = 0.42, linejoin = "mitre", lineend = "butt") +
    geom_rect(data = st, aes(xmin = x0, xmax = x1, ymin = y0, ymax = y1), fill = st$fill, colour = "#FFFFFF", linewidth = 0.12) +
    geom_segment(data = seg, aes(x = x, y = y, xend = xend, yend = yend), colour = "#333333", linewidth = 0.26, lineend = "square") +
    annotate("text", x = xk[1] - S / 2 - 0.8, y = st[k == 1]$y0 + (STRIP - 0.12) / 2, label = c("D", "C"), hjust = 1, vjust = 0.5, family = "Arial", size = FS / .pt, colour = "#222222") +
    annotate("text", x = (xk[B[size > 1]$from] + xk[B[size > 1]$to]) / 2, y = Y0 + TREE_H + 1.5, label = B[size > 1]$name, hjust = 0.5, vjust = 0.5, family = "Arial", size = FS / .pt, colour = "#111111") +
    geom_point(data = DD[lab == FALSE], aes(dx, dy), colour = DD[lab == FALSE]$dcol, size = pt_mm(DOT), stroke = 0, shape = 16) +
    geom_point(data = DD[lab == TRUE], aes(dx, dy), shape = 21, fill = "#FFFFFF", colour = "#4D4D4D", size = 1.05, stroke = 0.35) +
    geom_text(data = LL, aes(tx, ty, label = gene), angle = 45, hjust = 1, vjust = 0.5, family = "Arial", fontface = "italic", size = FS / .pt, colour = INK) +
    geom_text(data = RR, aes(tx, ty, label = gene), angle = -45, hjust = 0, vjust = 0.5, family = "Arial", fontface = "italic", size = FS / .pt, colour = INK) +
    geom_rect(data = kb, aes(xmin = x0, xmax = x1, ymin = y0, ymax = y1), fill = kb$fill, colour = kb$fill, linewidth = 0.05) +
    annotate("rect", xmin = KX, xmax = KX + KW, ymin = c(KY1, KY2), ymax = c(KY1, KY2) + 1.3, fill = NA, colour = "#475569", linewidth = 0.15) +
    geom_text(data = kt, aes(x, y, label = t), hjust = 0.5, vjust = 1, family = "Arial", size = FS / .pt, colour = "#222222") +
    annotate("text", x = KX, y = c(KY1, KY2) + 2.5, label = c("Correlation (r)", "Identity change (×10⁻⁵)"), hjust = 0, vjust = 0.5, family = "Arial", size = FS / .pt, colour = "#111111") +
    annotate("text", x = KX, y = 2.1, label = "D, discovery; C, calibration", hjust = 0, vjust = 0.5, family = "Arial", size = FS / .pt, colour = "#222222") +
    annotate("point", x = KDX - 1.2, y = KDY[1:2], colour = c(UPC, DNC), size = pt_mm(DOT), stroke = 0, shape = 16) +
    annotate("point", x = KDX - 1.2, y = KDY[3], shape = 21, fill = "#FFFFFF", colour = "#4D4D4D", size = 1.05, stroke = 0.35) +
    annotate("text", x = KDX, y = KDY, label = KD, hjust = 0, vjust = 0.5, family = "Arial", size = FS / .pt, colour = "#222222") +
    annotate("text", x = W - 0.9, y = c(3.9, 2.0), label = CNT, hjust = 1, vjust = 0.5, family = "Arial", size = FS / .pt, colour = INK)
  wt(P[, .(gene_row = G[i], gene_column = G[j], place_row = i, place_column = j, r_discovery = r, r_calibration = M2[cbind(G[i], G[j])], centre_x_mm = round(cx, 4), centre_y_mm_from_top = round(H - cy, 4))], "3e_tiles_drawn.tsv")
  wt(w[, .(gene, place = k, branch = unname(cl[gene]), identity_discovery_x1e5 = disc, identity_calibration_x1e5 = cal, direction = fifelse(disc > 0, "towards", "away"), label_gene = lab, x_mm = round(xk[k], 4))], "3e_genes_drawn.tsv")
  wt(data.table(x = round(seg$x, 4), xend = round(seg$xend, 4), height = c(dd$y), height_end = c(dd$yend)), "3e_tree_drawn.tsv")
  key_box1 <- c(KX - 0.3, H - (KY1 + 3.5), KX + max(KW + 2.4, txt_w_mm("D, discovery; C, calibration", FS)) + 0.3, H - 1.0); key_box2 <- c(KDX - 2.0, H - (KDY[1] + 1.2), W - 0.4, H - 1.0)
  PROV$e <- prov("panel e")
  save_r_panel(pe, "Fig3e", W, H, OUT, legend_boxes_mm = list(key_box1, key_box2), provenance = PROV$e)
  LOG$e <- list(genes_along_the_edge = G, branches = B, step_mm = S, tile_edge_mm = S / sqrt(2), r_range = range(M[iu]), mean_r_same_direction = r_same, mean_r_opposite = r_opp, spearman_discovery_calibration = rho12,
                n_nominees = n_nom, n_robust = n_rob, label_genes = w[lab == TRUE]$gene, strip_limit = SLIM)
})

if ("k" %in% only) panel("k", {
  suppressPackageStartupMessages({ library(igraph); library(ggraph); library(ggrepel) })
  W <- PW[["k"]]; H <- PH[["k"]]; KEY_W <- 20.0; KW <- W - KEY_W
  gm <- fread(file.path(F3, "f3k.tsv")); nodes <- fread(file.path(F3, "f3k_nodes.tsv")); edges <- fread(file.path(F3, "f3k_edges.tsv"))
  oldn <- fread(file.path(OLD, "data/3k_nodes_layout.tsv"))
  msz <- gm[, .N, by = module][order(module)]
  stopifnot(nrow(gm) == 120, identical(msz$N, c(8L, 98L, 13L, 1L)), nrow(edges) == 76, edges[correlation < 0, .N] == 12, nrow(nodes) == 31,
            !anyDuplicated(nodes$gene), all(c(edges$source, edges$target) %in% nodes$gene), all(nodes$gene %in% gm$gene), setequal(oldn$gene, nodes$gene))
  nodes[, `:=`(module = gm$module[match(gene, gm$gene)], lab = lgl(is_label_gene), hub = lgl(hub))]
  o2 <- oldn[match(nodes$gene, gene)]
  stopifnot(identical(as.integer(o2$module), as.integer(nodes$module)), identical(lgl(o2$hub), nodes$hub), identical(lgl(o2$lab), nodes$lab),
            identical(as.integer(o2$degree), as.integer(nodes$degree)))
  stopifnot(nodes[hub == TRUE, .N] == 11, nodes[hub == TRUE & lab == TRUE, .N] == 6, all(nodes[lab == TRUE]$module == 1), all(nodes[lab == FALSE]$module == 2))
  TEXT_HUBS <- c("DGKI", "CAMK4", "PTPRM", "PREX2", "LINGO2")
  stopifnot(setequal(nodes[hub == TRUE & lab == FALSE]$gene, TEXT_HUBS))
  setorder(edges, -correlation)                                  # negative edges last = drawn on top
  g <- graph_from_data_frame(edges[, .(from = source, to = target, correlation)], directed = FALSE,
                             vertices = nodes[, .(name = gene, module, lab, hub, degree)])
  stopifnot(all(igraph::degree(g)[nodes$gene] == nodes$degree))
  E(g)$sign <- ifelse(E(g)$correlation > 0, "positive", "negative")
  gpos <- igraph::delete_edges(g, which(E(g)$correlation <= 0)); comm <- igraph::cluster_walktrap(gpos); V(g)$community <- as.integer(igraph::membership(comm))
  CT <- table(module = V(g)$module, community = V(g)$community); cat("communities by module:\n"); print(CT)
  stopifnot(all(colSums(CT > 0) == 1))                                       # no community mixes the two modules
  ee <- igraph::ends(g, E(g), names = FALSE); cross <- V(g)$community[ee[, 1]] != V(g)$community[ee[, 2]]
  grid_components <- function(g, aspect = 1.45, fill = 0.60) {
    # one grid cell per connected component (largest first, row-wise); inside its cell every component is laid out with
    # Kamada-Kawai and stretched to `fill` of the cell in both directions, the rest of the cell is kept for the gene names
    comp <- igraph::components(g, mode = "weak")
    ord <- order(-comp$csize)
    ncol <- if (comp$no == 4L) 2L else max(1L, ceiling(sqrt(comp$no * aspect)))
    nrow <- ceiling(comp$no / ncol)
    xy <- matrix(0, nrow = igraph::vcount(g), ncol = 2)
    for (i in seq_along(ord)) {
      k <- ord[i]
      vs <- which(comp$membership == k)
      sg <- igraph::induced_subgraph(g, vs)
      l <- if (length(vs) >= 3) igraph::layout_with_kk(igraph::as.undirected(sg)) else cbind(seq_along(vs) - mean(seq_along(vs)), 0)
      l <- sweep(l, 2, (apply(l, 2, max) + apply(l, 2, min)) / 2)
      l[, 1] <- l[, 1] / max(abs(l[, 1]), 1e-6)
      l[, 2] <- l[, 2] / max(abs(l[, 2]), 1e-6)
      ci <- (i - 1L) %% ncol; ri <- (i - 1L) %/% ncol
      cx <- (ci + 0.5) * aspect; cy <- (nrow - ri - 0.5)
      xy[vs, 1] <- cx + l[, 1] * 0.5 * aspect * fill
      xy[vs, 2] <- cy + l[, 2] * 0.5 * fill
    }
    xy
  }
  set.seed(42)
  PWK <- KW - 1.2; PHK <- H - 3.6                               # plot panel of the network (theme_void, margins 3.0 / 0.6 / 0.6 / 0.6 mm)
  ncomp <- igraph::components(g)$no
  place <- function(xy) {
  MG <- 2.4
  px <- MG + (xy[, 1] - min(xy[, 1])) / diff(range(xy[, 1])) * (PWK - 2 * MG)
  py <- MG + (xy[, 2] - min(xy[, 2])) / diff(range(xy[, 2])) * (PHK - 2 * MG)
  rr <- ifelse(V(g)$hub, .85, .6); n_push <- 0L
  for (it in 1:800) { moved <- FALSE
    for (a in 1:(length(px) - 1)) for (b in (a + 1):length(px)) {
      dx <- px[b] - px[a]; dy <- py[b] - py[a]; d <- sqrt(dx^2 + dy^2); need <- rr[a] + rr[b] + 1.2
      if (d < need) { if (d < 1e-9) { dx <- 1; dy <- 0; d <- 1 }; sh <- (need - d) / 2 + 1e-3
        px[a] <- px[a] - dx / d * sh; py[a] <- py[a] - dy / d * sh; px[b] <- px[b] + dx / d * sh; py[b] <- py[b] + dy / d * sh; moved <- TRUE } }
    px <- pmin(pmax(px, MG * .6), PWK - MG * .6); py <- pmin(pmax(py, MG * .6), PHK - MG * .6)
    n_push <- it; if (!moved) break }
  list(px = px, py = py, n_push = n_push, dmin = min(dist(cbind(px, py)))) }
  hull_of <- function(x, y, r = 2.1, n = 36) { a <- seq(0, 2 * pi, length.out = n + 1)[-1]; Q <- cbind(rep(x, each = n) + r * cos(a), rep(y, each = n) + r * sin(a)); Q[grDevices::chull(Q), , drop = FALSE] }   # convex hull of a disc around every gene of the community
  inside <- function(qx, qy, Hh) { j <- c(2:nrow(Hh), 1); cr <- (Hh[j, 1] - Hh[, 1]) * (qy - Hh[, 2]) - (Hh[j, 2] - Hh[, 2]) * (qx - Hh[, 1]); all(cr >= 0) || all(cr <= 0) }
  foreign <- function(L) { cm <- V(g)$community; sum(vapply(sort(unique(cm)), function(k) { Hh <- hull_of(L$px[cm == k], L$py[cm == k]); o <- which(cm != k); sum(vapply(o, function(i) inside(L$px[i], L$py[i], Hh), TRUE)) }, 0)) }
  CAND <- c(list(grid = function() grid_components(g, aspect = PWK / PHK, fill = 0.92)),
            lapply(c(kk_2 = 2, kk_3 = 3, kk_4 = 4, kk_6 = 6), function(wg) function() { set.seed(42); igraph::layout_with_kk(g, weights = ifelse(cross, wg, 1)) }))   # Kamada-Kawai with longer edges between communities
  TRY <- lapply(CAND, function(f) { L <- place(f()); L$foreign <- foreign(L); L }); nfor <- vapply(TRY, function(L) L$foreign, 0); cat("genes inside the shaded area of another community, per layout:", paste(sprintf("%s %d", names(nfor), nfor), collapse = ", "), "\n")
  PICK <- names(nfor)[which.min(nfor)]; if (min(nfor) > 0) cat("WARNING: no layout keeps every gene out of the shaded areas of the other communities\n"); px <- TRY[[PICK]]$px; py <- TRY[[PICK]]$py; n_push <- TRY[[PICK]]$n_push; dmin <- TRY[[PICK]]$dmin
  V(g)$px <- px; V(g)$py <- py
  V(g)$cls <- ifelse(V(g)$lab, "label", ifelse(V(g)$hub, "hub", "m2"))
  EDGE_COL <- c(positive = DIV[4], negative = DIV[2])
  ND <- data.table(name = V(g)$name, x = px, y = py, hub = V(g)$hub, lab = V(g)$lab, module = V(g)$module, degree = V(g)$degree, community = V(g)$community)
  CMS <- ND[, .N, by = community][order(-N, community)]$community
  VIVID <- c("#2F7DE1", "#F2B705", "#F0506E", "#17A673", "#8E5BD9", "#FF8C1A"); stopifnot(length(CMS) <= length(VIVID))
  darker <- function(hex, f = 0.62) { v <- grDevices::col2rgb(hex) * f / 255; grDevices::rgb(v[1, ], v[2, ], v[3, ]) }
  NEUT <- "#9AA4B2"; NEUT_LINE <- "#475569"; CN <- ND[, .N, by = community]; ONE <- CMS %in% CN[N < 2]$community                       # a gene without a positive edge is a community of its own: neutral grey, no shaded area
  CCOL <- stats::setNames(ifelse(ONE, NEUT, VIVID[seq_along(CMS)]), CMS); CDARK <- stats::setNames(darker(unname(CCOL)), CMS); PALE_K <- 0.60; HUB_S <- 2.9; GENE_S <- 1.75; CKEY <- CMS[!ONE]
  HTINT <- stats::setNames(blend_hex(unname(CCOL), 0.15), CMS); HEDGE <- stats::setNames(blend_hex(unname(CCOL), 0.55), CMS)
  cc <- as.character(V(g)$community)
  V(g)$nfill <- ifelse(V(g)$lab, "#FFFFFF", ifelse(V(g)$hub, unname(CCOL[cc]), blend_hex(unname(CCOL[cc]), PALE_K)))
  V(g)$nring <- ifelse(V(g)$lab, unname(CCOL[cc]), ifelse(V(g)$hub, "#1F2937", unname(CDARK[cc])))
  V(g)$nsize <- ifelse(V(g)$hub, HUB_S, GENE_S); V(g)$nstroke <- ifelse(V(g)$lab, 0.62, ifelse(V(g)$hub, 0.42, 0.28))
  ND[, `:=`(fill = V(g)$nfill, outline = V(g)$nring, size = V(g)$nsize, community_colour = unname(CCOL[as.character(community)]))]
  CSH <- ND[, .N, by = community][N >= 2]$community                         # a gene without a positive edge is a community of its own and is not shaded
  hull_layers <- lapply(CMS[CMS %in% CSH], function(k) { m <- ND[community == k]; Hh <- hull_of(m$x, m$y); geom_polygon(data = data.frame(x = Hh[, 1], y = Hh[, 2]), aes(x, y), inherit.aes = FALSE, fill = HTINT[[as.character(k)]], colour = HEDGE[[as.character(k)]], linewidth = 0.3) })
  EL <- as.data.table(igraph::as_data_frame(g, what = "edges"))
  P <- ND[match(EL$from, name)]; Q <- ND[match(EL$to, name)]
  smp <- rbindlist(lapply(seq_len(nrow(EL)), function(j) { Lj <- sqrt((Q$x[j] - P$x[j])^2 + (Q$y[j] - P$y[j])^2); n <- max(3L, as.integer(ceiling(Lj / .4)) + 1L)
    t <- seq(0, 1, length.out = n); t <- t[-c(1L, n)]; data.table(x = P$x[j] + t * (Q$x[j] - P$x[j]), y = P$y[j] + t * (Q$y[j] - P$y[j])) }))
  LBL <- rbind(ND[, .(x, y, label = ifelse(name %in% TEXT_HUBS, name, ""), ps = ifelse(hub, HUB_S, GENE_S))], smp[, .(x, y, label = "", ps = .35)])
  fm <- names(formals(ggrepel::geom_label_repel))
  cat("ggrepel", as.character(utils::packageVersion("ggrepel")), "geom_label_repel formals:", paste(fm, collapse = ", "), "\n")
  rep_args <- list(data = LBL, mapping = aes(x = x, y = y, label = label, point.size = ps), inherit.aes = FALSE,
                   family = "Arial", fontface = "bold.italic", size = 5.2 / .pt, colour = INK, fill = "#FFFFFF",
                   label.padding = unit(.12, "mm"), label.r = unit(0, "mm"), linewidth = 0,
                   force = 4.5, force_pull = .6, box.padding = .34, point.padding = .28, segment.size = .2, segment.colour = "#6E6E6E",
                   min.segment.length = .5, max.time = Inf, max.iter = 200000, max.overlaps = Inf, seed = 42)
  if ("label.size" %in% fm) rep_args$label.size <- 0
  lab_layer <- do.call(ggrepel::geom_label_repel, rep_args)
  pk <- ggraph(g, layout = "manual", x = V(g)$px, y = V(g)$py) +
    hull_layers +
    geom_edge_link(aes(colour = sign), edge_width = .32, show.legend = FALSE) +
    scale_edge_colour_manual(values = EDGE_COL, guide = "none") +
    geom_node_point(aes(fill = I(nfill), colour = I(nring), size = I(nsize), stroke = I(nstroke)), shape = 21, show.legend = FALSE) +
    lab_layer +
    coord_cartesian(xlim = c(0, PWK), ylim = c(0, PHK), expand = FALSE, clip = "off") +
    theme_void(base_family = "Arial") +
    theme(plot.background = element_rect(fill = "#FFFFFF", colour = NA), plot.margin = margin(3.0, .6, .6, .6, "mm"))
  KT <- H / 2 + 9.6
  KTXT <- c("Community", "Hub", "Other gene", "Label gene of a", "state sentence", "r > 0", "r < 0")

  draw_key_k <- function(x0, ytop) {
    y <- ytop; pitch <- 2.5
    for (a in seq_along(CKEY)) grid.roundrect(unit(x0 + (a - 1) * 2.0 + 0.85, "mm"), unit(y, "mm"), width = unit(1.7, "mm"), height = unit(1.5, "mm"), r = unit(0.45, "mm"), gp = gpar(fill = CCOL[[as.character(CKEY[a])]], col = CDARK[[as.character(CKEY[a])]], lwd = 0.6))
    key_text("Community", x0 + length(CKEY) * 2.0 + 0.4, y, 5.0); y <- y - pitch
    key_pt(x0 + 1.1, y, NEUT, "#1F2937", HUB_S * 0.7528, .9); key_text("Hub", x0 + 2.8, y, 5.0); y <- y - pitch
    key_pt(x0 + 1.1, y, blend_hex(NEUT, PALE_K), NEUT_LINE, GENE_S * 0.7528, .6); key_text("Other gene", x0 + 2.8, y, 5.0); y <- y - pitch
    key_pt(x0 + 1.1, y, "#FFFFFF", NEUT_LINE, GENE_S * 0.7528, 1.1); key_text("Label gene of a", x0 + 2.8, y, 5.0)
    key_text("state sentence", x0 + 2.8, y - 1.95, 5.0); y <- y - pitch - 1.95
    grid.lines(unit(c(x0, x0 + 2.0), "mm"), unit(c(y, y), "mm"), gp = gpar(col = EDGE_COL[["positive"]], lwd = 1.25)); key_text("r > 0", x0 + 2.5, y, 5.0)
    grid.lines(unit(c(x0 + 8.4, x0 + 10.4), "mm"), unit(c(y, y), "mm"), gp = gpar(col = EDGE_COL[["negative"]], lwd = 1.25)); key_text("r < 0", x0 + 10.9, y, 5.0)
    invisible(NULL)
  }
  kx0 <- KW + .4
  kb <- c(kx0 - .3, KT - (3 * 2.5 + 2.5 + 1.95) - 1.2, kx0 + max(length(CKEY) * 2.0 + 0.4 + txt_w_mm("Community", 5.0), 2.8 + max(txt_w_mm(KTXT[2:5], 5.0))) + .3, KT + 1.6)     # the key (from the bottom)
  stopifnot(kb[3] <= W - .3, kx0 + 10.9 + txt_w_mm("r < 0", 5.0) <= W - .3)
  draw_k <- function() { grid.newpage()
    pushViewport(viewport(x = 0, y = 0, width = KW / W, height = 1, just = c("left", "bottom"))); print(pk, newpage = FALSE); popViewport()
    draw_key_k(kx0, KT) }
  wt(ND, "3k_nodes_drawn.tsv"); wt(EL, "3k_edges_drawn.tsv")
  neg <- EL[correlation < 0]; neg[, `:=`(m_from = ND$module[match(from, ND$name)], m_to = ND$module[match(to, ND$name)])]
  PROV$k <- prov("panel k")
  save_r_panel(draw_k, "Fig3k", W, H, OUT, legend_boxes_mm = list(c(kb[1], H - kb[4], kb[3], H - kb[2])), provenance = PROV$k)
  LOG$k <- list(n_nodes = nrow(ND), n_edges = nrow(EL), n_negative = nrow(neg), negative_edges = neg[, .(from, to, correlation, m_from, m_to)], layout = PICK, foreign_per_layout = as.list(nfor),
                communities = ND[order(community, -degree), .(community, name, module, hub)],
                n_components = ncomp, labelled = TEXT_HUBS, push_iterations = n_push, min_centre_distance_mm = dmin, label_formals_has_label.size = "label.size" %in% fm,
                ggraph = as.character(utils::packageVersion("ggraph")), igraph = as.character(utils::packageVersion("igraph")), ggrepel = as.character(utils::packageVersion("ggrepel")))
})

cat("FIG3 b e k DONE:", paste(names(PROV), collapse = " "), "\n")
if (any(grepl("^failed_", names(LOG)))) { cat("FAILED PANELS:", paste(sub("^failed_", "", grep("^failed_", names(LOG), value = TRUE)), collapse = " "), "\n"); quit(status = 1) }
