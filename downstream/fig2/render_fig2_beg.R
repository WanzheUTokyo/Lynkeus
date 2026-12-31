#!/usr/bin/env Rscript
# Figure 2, panels b, e and g.
#   b  rod bipolar programme score of the 28 subgroups, drawn as a rose
#   e  co-expression module shared by RB and DB6 with its upstream regulons
#   g  summary of the evidence for the 28 subgroups

HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(HERE, "..", "common", "lynkeus_common.R"))
suppressPackageStartupMessages({
  library(patchwork); library(ggridges); library(ggnewscale); library(ggrepel); library(igraph); library(ggraph)
  library(ComplexHeatmap); library(circlize)
})
V2 <- TRUE; V5 <- TRUE; TRIAL <- ""
OUT <- NULL; DOUT <- src_path("Fig2"); dir.create(DOUT, showWarnings = FALSE, recursive = TRUE)
C2 <- rel_path("analyses/bipolar_programme_scores"); C3 <- rel_path("analyses/bipolar_coexpression_modules"); C4 <- rel_path("analyses/regulons_scenic")
G3 <- rel_path("perturbation_library/targeted_experiments/masked_reconstruction")
OLD <- rel_path("analyses/figure_inputs/Figure2/base/data"); L06 <- rel_path("analyses/atlas_first_pass/fig2_bc")
SCRIPT <- "fig2/render_fig2_beg.R"
BLOCK <- c(b = "d", e = "f", g = "i")                                        # letter on the page -> block of this script
only <- unname(BLOCK[vapply(names(BLOCK), want, TRUE)])
STEM <- c(d = "Fig2b", f = "Fig2e", i = "Fig2g")
SZ <- list(d = unname(panel_size("Fig2b")), f = unname(panel_size("Fig2e")), i = unname(panel_size("Fig2g")))
TABLE <- c(F2d_rose.tsv = "Fig2b_rose.tsv", F2f_nodes.tsv = "Fig2e_nodes.tsv", F2f_edges.tsv = "Fig2e_edges.tsv", F2i_matrix.tsv = "Fig2g_matrix.tsv")
wt <- function(d, n) { n <- if (n %in% names(TABLE)) TABLE[[n]] else stop("unknown table ", n); tmp <- file.path(DOUT, paste0(".", n, ".tmp")); fwrite(d, tmp, sep = "\t", na = "NA"); stopifnot(file.rename(tmp, file.path(DOUT, n))) }
CHECKS <- list()
flush_json <- function() {
  p <- file.path(DOUT, sprintf("Fig2_checks_%s.json", paste(names(BLOCK)[BLOCK %in% only], collapse = ""))); tmp <- paste0(p, ".tmp", Sys.getpid())
  jsonlite::write_json(list(checks = CHECKS), tmp, auto_unbox = TRUE, pretty = TRUE, digits = NA, null = "null"); stopifnot(file.rename(tmp, p))
}
pv <- function(fn) list(script = SCRIPT, panel = fn)

# ---------------------------------------------------------------- common: subgroups, colours, helpers
SG <- fread(file.path(OLD, "fig2_subgroups.tsv"), colClasses = list(character = "number"))
stopifnot(nrow(SG) == 28, !anyDuplicated(SG$lynBC_id))
ORDER <- SG$lynBC_id
NUM <- setNames(SG$number, ORDER); TYP <- setNames(SG$type, ORDER); PW <- setNames(SG$pathway, ORDER)
LABS <- setNames(SG$label, ORDER)
stopifnot(all(TYP %in% EYE_BC_TYPE_ORDER), all(unname(PW) == unname(EYE_BC_TYPE_PATH[TYP])))
SGCOL <- eye_subgroup_colours(TYP, ORDER)
CHECKS$common <- list(subgroup_colour_mismatch_vs_table = sum(toupper(unname(SGCOL[ORDER])) != toupper(SG$colour)),
                      palette = Sys.getenv("EYE_PALETTE_TSV"))
PATHCOL <- EYE_BC_PATH_COL; TYPECOL <- EYE_BC_TYPE_COL
INK <- "#111111"; GREY <- "#4D4D4D"; NS <- unname(EYE_DIRECTION_COL[["ns"]]); HAIR <- "#DDDDDD"
DIV <- EYE_DIV_HEX; EXPR <- EYE_EXPR_HEX; SCORE <- EYE_SCORE_HEX
shade <- function(hex, f) { v <- grDevices::col2rgb(hex)[, 1] / 255 * f; grDevices::rgb(v[1], v[2], v[3]) }
DB6COL <- unname(TYPECOL[["DB6"]]); DB6DARK <- shade(DB6COL, 0.6)
DB6ID <- ORDER[TYP[ORDER] == "DB6"]; stopifnot(length(DB6ID) == 1)
FS <- 5.2
th <- theme_eye() + theme(axis.line = element_line(linewidth = .30, colour = "#333333"), axis.ticks = element_line(linewidth = .26, colour = "#333333"),
                          axis.text = element_text(size = 5.2, colour = "#222222"), axis.title = element_text(size = 5.6, colour = INK),
                          legend.title = element_text(size = 5.2, face = "plain", colour = INK), legend.text = element_text(size = 5.0, colour = "#222222"))
txt_w_mm <- function(s, pt, italic = FALSE, bold = FALSE) systemfonts::string_width(s, family = "Arial", italic = italic, weight = if (bold) "bold" else "normal", size = pt, res = 72) / 72 * 25.4
place_labels <- function(px, py, w, h, ox, oy, orad, xlim, ylim, pad = .45, dists = c(0, 1.2, 2.6, 4.4, 6.5), cross_w = 0, up_w = 0, amb_w = 0) {
  amb <- rep(FALSE, length(px))
  n <- length(px); cx <- rep(NA_real_, n); cy <- rep(NA_real_, n); used <- rep(NA_real_, n)
  crowd <- vapply(seq_len(n), function(i) sum((ox - px[i])^2 + (oy - py[i])^2 < 6^2), 0)
  placed <- list()
  ovl <- function(ax0, ax1, ay0, ay1, bx0, bx1, by0, by1) pmax(0, pmin(ax1, bx1) - pmax(ax0, bx0)) * pmax(0, pmin(ay1, by1) - pmax(ay0, by0))
  for (i in order(-crowd, -w)) {
    best <- c(Inf, NA, NA, NA); best_amb <- FALSE
    r0 <- orad[which.min((ox - px[i])^2 + (oy - py[i])^2)]
    for (d in dists) for (a in seq(0, 315, by = 45) * pi / 180) {
      gx <- cos(a); gy <- sin(a)
      x <- px[i] + gx * (r0 + pad + d + w[i] / 2 * (abs(gx) > .3)) ; y <- py[i] + gy * (r0 + pad + d + h[i] / 2 * (abs(gy) > .3))
      x0 <- x - w[i] / 2 - pad / 2; x1 <- x + w[i] / 2 + pad / 2; y0 <- y - h[i] / 2 - pad / 2; y1 <- y + h[i] / 2 + pad / 2
      c_pts <- sum(ovl(x0, x1, y0, y1, ox - orad, ox + orad, oy - orad, oy + orad))
      c_lab <- if (length(placed)) sum(vapply(placed, function(b) ovl(x0, x1, y0, y1, b[1], b[2], b[3], b[4]), 0)) else 0
      c_out <- (x0 < xlim[1]) + (x1 > xlim[2]) + (y0 < ylim[1]) + (y1 > ylim[2])
      c_cross <- 0
      if (cross_w > 0 && d > 0) { vx <- x - px[i]; vy <- y - py[i]; L2 <- vx^2 + vy^2
        tt <- pmin(1, pmax(0, ((ox - px[i]) * vx + (oy - py[i]) * vy) / L2))
        dd2 <- (ox - (px[i] + tt * vx))^2 + (oy - (py[i] + tt * vy))^2
        c_cross <- sum(dd2 < (orad + .35)^2 & tt > .08) }
      d_own <- sqrt((x - px[i])^2 + (y - py[i])^2); d_oth <- sqrt((ox - x)^2 + (oy - y)^2)
      is_amb <- any(d_oth < d_own - 1e-6 & ((ox - px[i])^2 + (oy - py[i])^2) > 1e-6)
      cost <- 1000 * (c_pts + c_lab) + 1e5 * c_out + d + .05 * (gy < 0) + cross_w * c_cross + up_w * (1 - gy) / 2 + amb_w * is_amb
      if (cost < best[1]) best_amb <- is_amb
      if (cost < best[1]) best <- c(cost, x, y, d)
    }
    cx[i] <- best[2]; cy[i] <- best[3]; used[i] <- best[4]
    amb[i] <- best_amb
    placed[[length(placed) + 1]] <- c(cx[i] - w[i] / 2 - pad / 2, cx[i] + w[i] / 2 + pad / 2, cy[i] - h[i] / 2 - pad / 2, cy[i] + h[i] / 2 + pad / 2)
    if (best[1] >= 1000) message(sprintf("place_labels: label %d keeps an overlap (cost %.1f)", i, best[1]))
  }
  data.frame(cx = cx, cy = cy, dist = used, ambiguous = amb, cost_ok = TRUE)
}
panel_mm <- function(p, w_mm, h_mm) {
  tf <- tempfile(fileext = ".svg")
  svglite::svglite(tf, width = w_mm / 25.4, height = h_mm / 25.4, pointsize = 6, system_fonts = list(sans = "Arial", serif = "Arial", mono = "Arial"))
  on.exit({ invisible(grDevices::dev.off()); unlink(tf) })
  g <- ggplot2::ggplotGrob(p)
  ws <- .eye_units_mm(g$widths, w_mm, TRUE); hs <- .eye_units_mm(g$heights, h_mm, FALSE)
  L <- g$layout[grepl("^panel", g$layout$name), ]
  c(w = sum(ws[L$l[1]:L$r[1]]), h = sum(hs[L$t[1]:L$b[1]]))
}
line_obs <- function(x0, y0, x1, y1, step = .45, r = .28) { n <- max(2, ceiling(sqrt((x1 - x0)^2 + (y1 - y0)^2) / step))
  t <- seq(0, 1, length.out = n); data.frame(x = x0 + t * (x1 - x0), y = y0 + t * (y1 - y0), r = r) }
read_c2 <- function(cols) fread(cmd = sprintf("gzip -dc %s", shQuote(file.path(C2, "c2_bc_cell_program_scores.tsv.gz"))), select = cols)
AUD <- fread(file.path(L06, "fig2_bc_subgroups_study_audit.tsv"))
AUD <- AUD[as.character(retained_reproducible) %in% c("True", "TRUE")]
AUD <- AUD[match(ORDER, lynBC_id)]
stopifnot(nrow(AUD) == 28, !anyNA(AUD$lynBC_id), max(abs(AUD$published_type_purity - SG$published_type_purity)) < 1e-9,
          max(abs(AUD$loso_cross_study_recall - SG$loso_cross_study_recall)) < 1e-9, all(AUD$n_donors == SG$n_donors_audit))

if ("d" %in% only) {
  W <- SZ$d[1]; H <- SZ$d[2]
  ss <- fread(file.path(C2, "c2_subgroup_summary.tsv"))
  stopifnot(setequal(ss$lynBC_id, ORDER), nrow(ss) == 28, all(ss$rod_bipolar_mean > 0), !anyNA(ss$ISL1_mean_log1p_cp10k), !anyNA(ss$rod_bipolar_median),
            all(ss$rod_bipolar_q25 <= ss$rod_bipolar_median & ss$rod_bipolar_median <= ss$rod_bipolar_q75), sum(ss$n_cells) == 519173)
  ss <- ss[order(-rod_bipolar_mean)]; n <- nrow(ss); ss[, pos := seq_len(.N)]; stopifnot(!is.unsorted(-ss$rod_bipolar_mean))
  ss[, `:=`(lab = LABS[lynBC_id], col = unname(PATHCOL[PW[lynBC_id]]))]; stopifnot(!anyNA(ss$lab), !anyNA(ss$col))
  YMAX <- 1.95; HOLE <- -0.30; RINGS <- c(0.5, 1.0, 1.5); LABY <- YMAX + 0.04; OUTER <- LABY; NX <- n + 2       # two empty positions after the last petal carry the numbers of the rings
  stopifnot(max(ss$rod_bipolar_q75) < YMAX, max(ss$rod_bipolar_mean) < YMAX)
  th <- 90 - 360 * (ss$pos - 0.5) / NX                                        # direction of the petal, degrees counter-clockwise from the right
  ss[, `:=`(ang = ifelse(th < -90, th + 180, th), hj = ifelse(th < -90, 1, 0), lead0 = pmax(rod_bipolar_mean, rod_bipolar_q75) + 0.08)]
  FILL4 <- c("#F8B195", "#F67280", "#C06C84", "#6C5B7B")                      # the four colours of the tutorial, light = low
  ISLB <- c(0, 0.4, 0.8, 1.2, 1.6); stopifnot(max(ss$ISL1_mean_log1p_cp10k) <= 1.6, min(ss$ISL1_mean_log1p_cp10k) >= 0)
  arcs <- rbindlist(lapply(RINGS, function(r) data.table(ring = r, x = seq(0.5, n + 0.5, length.out = 240), y = r)))          # the rings end where the petals end
  rl <- data.table(y = RINGS, lab = c("0.5", "1.0", "1.5")); LW <- function(pt) pt / (0.75 * .pt)
  LMAX <- max(txt_w_mm(ss$lab, 5)); MB <- max(0.4, (LMAX + 0.36 - 0.1 * H) / 0.8); MT <- max(3.0, MB + 0.6)
  p2d <- ggplot(ss) +
    geom_line(data = arcs, aes(x = x, y = y, group = ring), colour = "#CFCFCF", linewidth = LW(0.25)) +
    geom_segment(data = ss[lead0 < LABY - 0.15], aes(x = pos, xend = pos, y = lead0, yend = LABY - 0.05), colour = "#C4C4C4", linewidth = LW(0.25)) +
    geom_col(aes(x = pos, y = rod_bipolar_mean, fill = ISL1_mean_log1p_cp10k), width = 0.92, colour = NA) +
    geom_segment(aes(x = pos, xend = pos, y = rod_bipolar_q25, yend = rod_bipolar_q75, linetype = "Quartiles"), colour = INK, linewidth = 0.3) +
    geom_point(aes(x = pos, y = rod_bipolar_median, shape = "Median"), fill = "#FFFFFF", colour = INK, size = pt_mm(0.95), stroke = 0.25) +
    geom_text(aes(x = pos, y = LABY, label = lab, angle = ang, hjust = hj), colour = ss$col, size = 5 / .pt, family = "Arial") +                  # at the limit of the radial axis; the names stand in the margin that coord_polar keeps free
    geom_text(data = rl, aes(x = n + 1.5, y = y, label = lab), size = 5 / .pt, family = "Arial", colour = "#6B6B6B") +
    scale_x_continuous(limits = c(0.5, NX + 0.5), expand = c(0, 0)) + scale_y_continuous(limits = c(HOLE, OUTER), expand = c(0, 0)) +
    scale_fill_gradientn(colours = FILL4, limits = c(0, 1.6), breaks = ISLB, labels = c("0", "0.4", "0.8", "1.2", "1.6"),
                         name = "Petal length:\nmean rod-bipolar\nprogramme score\n\nPetal colour:\nISL1 mean,\nln(1 + CP10K)") +
    scale_shape_manual(values = c(Median = 21), name = NULL) + scale_linetype_manual(values = c(Quartiles = "solid"), name = NULL) +
    guides(fill = guide_colourbar(order = 1, title.position = "top", barwidth = unit(1.6, "mm"), barheight = unit(18, "mm")),
           shape = guide_legend(order = 2), linetype = guide_legend(order = 3)) +
    coord_polar(start = 0, direction = 1, clip = "off") +
    theme_eye() +
    theme(axis.line = element_blank(), axis.ticks = element_blank(), axis.text = element_blank(), axis.title = element_blank(), panel.grid = element_blank(),
          legend.position = "right", legend.justification = "center", legend.title = element_text(size = 5.0, lineheight = 0.95, face = "plain"), legend.text = element_text(size = 5.0),
          legend.key.size = unit(2.4, "mm"), legend.spacing.y = unit(1.0, "mm"), legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(if (H < W - 16) 4.2 else 0.2, "mm"),      # a panel lower than wide: the rose stands in the middle of the room left of the key, and its names at the right need air before the key
          plot.margin = margin(MT, 0.4, MB, 0.4, "mm"))
  save_r_panel(p2d, STEM[["d"]], W, H, OUT, provenance = pv("panel b"))
  CHECKS$d <- list(order = ss$lynBC_id, mean_range = range(ss$rod_bipolar_mean), subgroups_with_median_zero = sum(ss$rod_bipolar_median == 0), isl1_range = range(ss$ISL1_mean_log1p_cp10k),
                   top3 = ss[1:3, .(id = lynBC_id, mean = rod_bipolar_mean, median = rod_bipolar_median, isl1 = ISL1_mean_log1p_cp10k)])
  wt(ss[, .(rank = pos, lynBC_id, label = lab, cells = n_cells, rod_bipolar_mean, rod_bipolar_median, rod_bipolar_q25, rod_bipolar_q75, ISL1_mean = ISL1_mean_log1p_cp10k)], "F2d_rose.tsv")
  flush_json()
}

grid_components <- function(g, aspect = 1.45, fill = 0.60) {
  comp <- igraph::components(g, mode = "weak")
  ord <- order(-comp$csize)
  ncol <- if (comp$no == 4L) 2L else max(1L, ceiling(sqrt(comp$no * aspect)))
  nrow <- ceiling(comp$no / ncol)
  xy <- matrix(0, nrow = igraph::vcount(g), ncol = 2)
  for (i in seq_along(ord)) {
    k <- ord[i]
    vs <- which(comp$membership == k)
    sg <- igraph::induced_subgraph(g, vs)
    l <- if (length(vs) >= 3) igraph::layout_with_kk(igraph::as_undirected(sg)) else cbind(seq_along(vs) - mean(seq_along(vs)), 0)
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
if ("f" %in% only) {
  W <- SZ$f[1]; H <- SZ$f[2]
  nodes <- fread(file.path(C3, "c3_module_nodes.tsv")); edges <- fread(file.path(C3, "c3_module_edges.tsv")); meta <- fread(file.path(C3, "c3_module_meta.tsv"))
  nodes[, idx := .I - 1L]
  m10 <- nodes[module == 10]
  stopifnot(nrow(m10) == 67, !anyDuplicated(m10$gene))
  e10 <- edges[src %in% m10$idx & dst %in% m10$idx]
  stopifnot(nrow(e10) == 155)
  ge <- data.table(from = nodes$gene[e10$src + 1L], to = nodes$gene[e10$dst + 1L], etype = "coexp", runs = NA_integer_)
  occ <- fread(file.path(C4, "bc28/out/c4_bc28_target_occurrence_5runs.tsv"))
  tf_all <- occ[TF %in% c("NR2F2", "TP63") & n_runs_target >= 3 & gene != TF]
  te <- tf_all[gene %in% m10$gene]
  stopifnot(nrow(te) == 5, !any(c("NR2F2", "TP63") %in% m10$gene))
  tfe <- te[, .(from = TF, to = gene, etype = "tf", runs = as.integer(n_runs_target))]
  hubs <- strsplit(meta[module == 10]$top_hubs, ";")[[1]][1:4]
  rk <- fread(file.path(G3, "g3_db6_rank_genes_groups_v1v2.tsv"))
  g3s <- jsonlite::read_json(file.path(G3, "g3_summary.json"))
  markers <- union(rk[!is.na(rank_filtered_v2_db6own) & rank_filtered_v2_db6own <= 12]$names, unlist(g3s$rank_genes_groups[[grep("db6_top12_private_markers$", names(g3s$rank_genes_groups))]]))
  hi <- sort(intersect(m10$gene, markers))
  stopifnot(identical(hi, c("LRRC4C", "PTPRM", "RALYL", "ROBO1")))
  vt <- data.table(name = c(m10$gene, "NR2F2", "TP63"))
  vt[, ntype := fifelse(name %in% c("NR2F2", "TP63"), "Regulon TF", fifelse(name %in% hi, "DB6 marker", "Module gene"))]
  gm <- igraph::graph_from_data_frame(ge[, .(from, to)], directed = FALSE, vertices = m10[, .(name = gene)])
  dg <- igraph::degree(gm)
  vt[, deg := fifelse(name %in% names(dg), dg[name], NA_real_)]
  vt[, sz := fifelse(ntype == "Regulon TF", 3.0, 0.9 + 1.5 * sqrt(deg / max(dg)))]
  labset <- unique(c("NR2F2", "TP63", hi, te$gene, hubs))
  vt[, lcol := fifelse(ntype == "Module gene", INK, DB6DARK)]
  LEGH <- 8.6                                                         # legend block (two rows) at the bottom, mm
  ASP <- (W - 1.6) / (H - 3.0 - 0.6 - LEGH)
  set.seed(42)
  lm <- grid_components(gm, aspect = ASP, fill = 1.0)
  rownames(lm) <- igraph::V(gm)$name
  cen <- colMeans(lm); R <- max(sqrt(rowSums(sweep(lm, 2, cen)^2)))
  unit_v <- function(v) v / sqrt(sum(v^2))
  rot <- function(v, deg) { a <- deg * pi / 180; c(cos(a) * v[1] - sin(a) * v[2], sin(a) * v[1] + cos(a) * v[2]) }
  ctg <- colMeans(lm[unique(te$gene), , drop = FALSE])                 # centre of the target cluster
  u <- unit_v(ctg - cen)
  PTF <- t(sapply(c(40, -40), function(dg) { v <- rot(u, dg); p <- ctg + v * 0.42 * R
    for (k in 1:60) { if (min(sqrt(rowSums(sweep(lm, 2, p)^2))) >= 0.18 * R) break; p <- p + v * 0.03 * R }; p }))
  own <- function(tf) colMeans(lm[te[TF == tf]$gene, , drop = FALSE])
  if (sum((PTF[1, ] - own("NR2F2"))^2) + sum((PTF[2, ] - own("TP63"))^2) > sum((PTF[2, ] - own("NR2F2"))^2) + sum((PTF[1, ] - own("TP63"))^2)) PTF <- PTF[2:1, ]
  rownames(PTF) <- c("NR2F2", "TP63")
  # arcs to neighbouring targets bend to opposite sides (ordered by angle seen from the TF), so the five edges stay apart
  tfe[, ang := mapply(function(f, g) atan2(lm[g, 2] - PTF[f, 2], lm[g, 1] - PTF[f, 1]), from, to)]
  setorder(tfe, from, ang); tfe[, bend := fifelse(seq_len(.N) %% 2 == 1, 1L, -1L), by = from]; tfe[, ang := NULL]
  ge[, bend := NA_integer_]
  XY <- rbind(lm, PTF)[vt$name, ]
  gr <- igraph::graph_from_data_frame(rbind(ge, tfe), directed = TRUE, vertices = vt)
  stopifnot(identical(igraph::V(gr)$name, vt$name))
  pad <- 0.07
  XL <- range(XY[, 1]) + c(-1, 1) * pad * diff(range(XY[, 1])); YL <- range(XY[, 2]) + c(-1, 1) * pad * diff(range(XY[, 2]))
  NODECOL <- c("Regulon TF" = DB6DARK, "DB6 marker" = DB6COL, "Module gene" = EXPR[2])
  base_f <- function(lay = list()) ggraph(gr, layout = "manual", x = XY[, 1], y = XY[, 2]) +
    geom_edge_link(aes(filter = etype == "coexp"), edge_colour = "#C9C9C9", edge_width = 0.13) +
    geom_edge_arc(aes(filter = etype == "tf" & bend == 1, edge_width = factor(runs, levels = c("3", "4", "5"))), edge_colour = DB6COL, strength = 0.28,
                  arrow = arrow(length = unit(1.1, "mm"), type = "closed", angle = 22), start_cap = circle(2.0, "mm"), end_cap = circle(1.4, "mm")) +
    geom_edge_arc(aes(filter = etype == "tf" & bend == -1, edge_width = factor(runs, levels = c("3", "4", "5"))), edge_colour = DB6COL, strength = -0.28,
                  arrow = arrow(length = unit(1.1, "mm"), type = "closed", angle = 22), start_cap = circle(2.0, "mm"), end_cap = circle(1.4, "mm")) +
    scale_edge_width_manual(values = c("3" = 0.25, "4" = 0.42, "5" = 0.62), drop = FALSE, name = "Runs (of 5)") +
    lay[["seg"]] +
    geom_node_point(aes(fill = ntype, shape = ntype, size = sz), colour = INK, stroke = 0.26) +
    scale_fill_manual(values = NODECOL, name = NULL, breaks = names(NODECOL)) +
    scale_shape_manual(values = c("Regulon TF" = 23, "DB6 marker" = 21, "Module gene" = 21), name = NULL, breaks = names(NODECOL)) +
    scale_size_identity() + lay[["box"]] + lay[["txt"]] + scale_colour_identity() +
    coord_cartesian(xlim = XL, ylim = YL, expand = FALSE, clip = "off") +
    guides(fill = guide_legend(order = 1, nrow = 1, override.aes = list(size = 1.9)), shape = guide_legend(order = 1, nrow = 1),
           edge_width = guide_legend(order = 2, nrow = 1, theme = theme(legend.key.width = unit(3.6, "mm")))) +
    theme_void(base_family = "Arial") +
    theme(plot.background = element_rect(fill = "#FFFFFF", colour = NA),
          legend.position = "bottom", legend.box = "vertical", legend.box.just = "center", legend.justification = "center",
          legend.text = element_text(family = "Arial", size = 5.0, colour = INK), legend.title = element_text(family = "Arial", size = 5.0, colour = INK),
          legend.key.height = unit(2.3, "mm"), legend.key.width = unit(2.6, "mm"), legend.spacing.x = unit(0.4, "mm"), legend.spacing.y = unit(0.2, "mm"),
          legend.box.spacing = unit(0.6, "mm"), legend.margin = margin(0, 2.2, 0, 2.2, "mm"),
          plot.margin = margin(3.0, 2.0, 0.6, 2.0, "mm"))
  pmf <- panel_mm(base_f(), W, H)
  to_mm <- function(x, y) cbind((x - XL[1]) / diff(XL) * pmf[["w"]], (y - YL[1]) / diff(YL) * pmf[["h"]])
  NM <- to_mm(XY[, 1], XY[, 2]); rownames(NM) <- vt$name
  rad <- vt$sz * 0.5 + 0.15
  obs <- data.frame(x = NM[, 1], y = NM[, 2], r = rad)
  arc_pts <- function(a, b, s = 0.12, n = 40) {                       # ggraph arc approximated by a quadratic Bezier (bulge s x length)
    m <- (a + b) / 2; v <- b - a; pr <- c(-v[2], v[1]); cpt <- m + pr * s
    t <- seq(0, 1, length.out = n); cbind((1 - t)^2 * a[1] + 2 * (1 - t) * t * cpt[1] + t^2 * b[1], (1 - t)^2 * a[2] + 2 * (1 - t) * t * cpt[2] + t^2 * b[2])
  }
  for (k in seq_len(nrow(tfe))) for (s_ in c(0.28, -0.28, 0.14, -0.14)) {   # the bend side of geom_edge_arc is not assumed: both sides
    ap <- arc_pts(NM[tfe$from[k], ], NM[tfe$to[k], ], s = s_); obs <- rbind(obs, data.frame(x = ap[, 1], y = ap[, 2], r = 0.55)) }
  lab_d <- data.table(name = labset, px = NM[labset, 1], py = NM[labset, 2])
  lab_d[, `:=`(w = txt_w_mm(name, 5.0, italic = TRUE) + 0.5, h = 2.0)]
  own_r <- rad[match(lab_d$name, vt$name)]
  pl <- place_labels(lab_d$px, lab_d$py, lab_d$w, lab_d$h, obs$x, obs$y, obs$r, c(0, pmf[["w"]]), c(0, pmf[["h"]]), pad = .35,
                     dists = c(0, 1.0, 2.2, 3.6, 5.2, 7.0, 9.0, 11.0, 13.5), cross_w = 400)
  lab_d[, `:=`(lx = pl$cx, ly = pl$cy, dist = pl$dist, col = vt$lcol[match(name, vt$name)])]
  from_mm <- function(mx, my) cbind(XL[1] + mx / pmf[["w"]] * diff(XL), YL[1] + my / pmf[["h"]] * diff(YL))
  lab_d[, c("x", "y") := as.data.table(from_mm(lx, ly))]
  lab_d[, c("nx", "ny") := as.data.table(XY[name, , drop = FALSE])]
  # leader from the node edge to the nearest side of the label box when the label is not next to its node
  lab_d[, `:=`(ex = pmin(pmax(px, lx - w / 2), lx + w / 2), ey = pmin(pmax(py, ly - h / 2), ly + h / 2))]
  lab_d[, c("sx", "sy") := as.data.table(from_mm(ex, ey))]
  segd <- lab_d[dist > 0]
  lab_d[, c("bx0", "by0") := as.data.table(from_mm(lx - w / 2, ly - h / 2))]
  lab_d[, c("bx1", "by1") := as.data.table(from_mm(lx + w / 2, ly + h / 2))]
  lay <- list(seg = if (nrow(segd)) geom_segment(data = segd, aes(x = nx, y = ny, xend = sx, yend = sy), inherit.aes = FALSE, colour = "#8C8C8C", linewidth = 0.13),
              box = geom_rect(data = lab_d, aes(xmin = bx0, xmax = bx1, ymin = by0, ymax = by1), inherit.aes = FALSE, fill = "#FFFFFF", colour = NA),
              txt = geom_text(data = lab_d, aes(x = x, y = y, label = name, colour = col), inherit.aes = FALSE, family = "Arial", fontface = "italic", size = 5.0 / .pt))
  p2f <- base_f(lay)
  save_r_panel(p2f, STEM[["f"]], W, H, OUT, provenance = pv("panel e"))
  CHECKS$f <- list(n_m10 = nrow(m10), n_coexp_edges = nrow(e10), tf_edges_into_m10 = te[, .(TF, gene, n_runs_target)],
                   tf_targets_ge3_runs_total = tf_all[, .N, by = TF], tf_edges_below_3_runs_into_m10 = occ[TF %in% c("NR2F2", "TP63") & gene %in% m10$gene & n_runs_target < 3, .(TF, gene, n_runs_target)],
                   db6_markers_in_m10 = hi, hubs = hubs, n_components_module = igraph::components(gm)$no, labels = labset,
                   label_dist_mm = setNames(as.list(round(lab_d$dist, 2)), lab_d$name), tf_positions = PTF, panel_mm = pmf)
  wt(cbind(vt, x = XY[, 1], y = XY[, 2]), "F2f_nodes.tsv"); wt(rbind(ge, tfe), "F2f_edges.tsv")
  flush_json()
}

if ("i" %in% only) {
  W <- SZ$i[1]; H <- SZ$i[2]
  cs <- read_c2(c("lynBC_id", "rod_bipolar", "ON_cone_bipolar", "OFF_cone_bipolar"))
  stopifnot(nrow(cs) == 519173)
  pm <- cs[, .(rod = mean(rod_bipolar), on = mean(ON_cone_bipolar), off = mean(OFF_cone_bipolar)), by = lynBC_id][match(ORDER, lynBC_id)]
  stopifnot(!anyNA(pm$lynBC_id))
  PZ <- t(scale(as.matrix(pm[, .(rod, on, off)])))
  rownames(PZ) <- c("Rod-bipolar programme", "ON programme", "OFF programme"); colnames(PZ) <- ORDER
  runs <- c(file.path(C4, "bc28/out/c4_bc28_rss_long.tsv"), sprintf("%s/bc28_rep%d/out/c4_bc28_rep%d_rss_long.tsv", C4, 1:4, 1:4))
  L <- rbindlist(lapply(seq_along(runs), function(k) { d <- fread(runs[k]); d[, run := k - 1L]; d }))
  agg <- L[, .(RSS = mean(RSS), n_runs = uniqueN(run)), by = .(group, regulon)]
  agg[, TF := sub("\\([+-]\\)$", "", regulon)]
  stab <- fread(file.path(C4, "bc28/out/c4_bc28_regulon_stability.tsv"))
  agg[, n_runs_regulon := stab$n_runs_regulon[match(TF, stab$TF)]][is.na(n_runs_regulon), n_runs_regulon := 0L]
  topr <- agg[n_runs_regulon >= 4][order(-RSS)][, .SD[1], by = group]
  TOP <- setNames(topr$regulon, topr$group)[ORDER]
  stopifnot(!anyNA(TOP))
  oldk <- jsonlite::read_json(file.path(OLD, "panel_checks.json"))$k_top_regulon
  stopifnot(identical(unname(TOP), unname(unlist(oldk[ORDER]))))
  regs <- unique(c(unname(TOP), "NR2F2(+)", "TP63(+)"))
  RSSM <- as.matrix(dcast(agg[regulon %in% regs], regulon ~ group, value.var = "RSS"), rownames = "regulon")[regs, ORDER]
  BOX <- outer(regs, ORDER, function(r, g) r == TOP[g])
  rec <- fread(file.path(G3, "g3_virtual_dotplot_heldout.tsv"))[gene %in% c("ROBO1", "SPOCK3")]
  stopifnot(nrow(rec) == 56, !anyDuplicated(rec[, .(gene, lynBC_id)]), setequal(unique(rec$lynBC_id), ORDER),
            all(rec$n_test_donors >= 20 & rec$n_test_donors <= 26))
  RECM <- as.matrix(dcast(rec, gene ~ lynBC_id, value.var = "mean_virtual_bin"), rownames = "gene")[c("ROBO1", "SPOCK3"), ORDER]
  stopifnot(all(apply(RECM, 1, which.max) == match(DB6ID, ORDER)))
  cnt <- fread(file.path(OLD, "2l_subgroup_counts.tsv"))
  CNT <- setNames(cnt$total, cnt$lynBC_id)[ORDER]
  stopifnot(!anyNA(CNT))
  colP <- colorRamp2(seq(-2.5, 2.5, length.out = 5), DIV)
  colR <- colorRamp2(seq(0.15, 0.50, length.out = 5), SCORE)
  colE <- colorRamp2(seq(0, 32, length.out = 5), EXPR)
  RH <- if (V2) 1.65 else 1.8
  gpn <- function(...) gpar(fontsize = 5.0, fontfamily = "Arial", ...)
  splitf <- factor(PW[ORDER], levels = names(PATHCOL))
  ha <- if (V2) HeatmapAnnotation(
    num = anno_text(unname(NUM[ORDER]), rot = 0, just = "centre", location = unit(0.5, "npc"), gp = gpn(col = unname(PATHCOL[PW[ORDER]])), height = unit(2.0, "mm")),
    type = anno_simple(unname(TYP[ORDER]), col = TYPECOL, height = unit(0.8, "mm"), border = FALSE, gp = gpar(col = NA)),
    refc = anno_barplot(log10(AUD$n_cells) - 2.6, ylim = c(0, 2.3), bar_width = 0.40, gp = gpar(fill = unname(SGCOL[ORDER]), col = NA),
                        border = FALSE, height = unit(4.8, "mm"),
                        axis_param = list(side = "right", at = c(0.4, 1.4), labels = c("10³", "10⁴"), gp = gpn(), facing = "outside")),
    donors = anno_barplot(AUD$n_donors, ylim = c(0, 77), bar_width = 0.40, gp = gpar(fill = GREY, col = NA), border = FALSE,
                          height = unit(2.2, "mm"), axis_param = list(side = "right", at = 50, labels = "50", gp = gpn(), facing = "outside")),
    readback = anno_barplot(100 * AUD$loso_cross_study_recall, ylim = c(0, 100), bar_width = 0.40, gp = gpar(fill = EXPR[4], col = NA),
                            border = FALSE, height = unit(2.2, "mm"), axis_param = list(side = "right", at = 80, labels = "80", gp = gpn(), facing = "outside")),
    extc = anno_barplot(log10(pmax(unname(CNT), 10)) - 1.3, ylim = c(0, 2.2), bar_width = 0.40, gp = gpar(fill = unname(SGCOL[ORDER]), col = NA),
                        border = FALSE, height = unit(4.8, "mm"),
                        axis_param = list(side = "right", at = c(0.7, 1.7), labels = c("10²", "10³"), gp = gpn(), facing = "outside")),
    annotation_label = c("", "", "Reference cells", "Donors (of 77)", "Cross-study read-back (%)", "External BC cells"),
    show_annotation_name = c(FALSE, FALSE, TRUE, TRUE, TRUE, TRUE), annotation_name_side = "left", annotation_name_gp = gpn(col = INK),
    gap = unit(c(0.3, 0.8, 0.4, 0.4, 0.4), "mm"), show_legend = FALSE) else HeatmapAnnotation(
    num = anno_text(unname(NUM[ORDER]), rot = 0, just = "centre", location = unit(0.5, "npc"), gp = gpn(col = unname(PATHCOL[PW[ORDER]])), height = unit(2.0, "mm")),
    type = anno_simple(unname(TYP[ORDER]), col = TYPECOL, height = unit(0.8, "mm"), border = FALSE, gp = gpar(col = NA)),
    cells = anno_barplot(log10(pmax(unname(CNT), 10)) - 1, ylim = c(0, 2.5), bar_width = 0.72, gp = gpar(fill = unname(SGCOL[ORDER]), col = NA),
                         border = FALSE, height = unit(4.6, "mm"),
                         axis_param = list(side = "right", at = c(1, 2), labels = c("10²", "10³"), gp = gpn(), facing = "outside")),
    purity = anno_barplot(AUD$published_type_purity, ylim = c(0, 1), bar_width = 0.72, gp = gpar(fill = GREY, col = NA), border = FALSE,
                          axis = FALSE, height = unit(1.7, "mm")),
    readback = anno_barplot(AUD$loso_cross_study_recall, ylim = c(0, 1), bar_width = 0.72, gp = gpar(fill = EXPR[4], col = NA), border = FALSE,
                            axis = FALSE, height = unit(1.7, "mm")),
    annotation_label = c("", "", "GSE221042 cells", "Purity", "Read-back"),
    show_annotation_name = c(FALSE, FALSE, TRUE, TRUE, TRUE), annotation_name_side = "left", annotation_name_gp = gpn(col = INK),
    gap = unit(c(0.3, 0.8, 0.6, 0.4), "mm"), show_legend = FALSE)
  common <- list(cluster_rows = FALSE, cluster_columns = FALSE, show_column_names = FALSE, row_names_side = "left",
                 rect_gp = gpar(col = "#FFFFFF", lwd = 0.36), border = FALSE, use_raster = FALSE, show_heatmap_legend = FALSE)
  hP <- do.call(Heatmap, c(list(PZ, name = "programme", col = colP, height = unit(3 * RH, "mm"), top_annotation = ha,
                                column_split = splitf, column_gap = unit(1.0, "mm"), column_title = NULL,
                                row_names_gp = gpn(col = INK)), common))
  hR <- do.call(Heatmap, c(list(RSSM, name = "rss", col = colR, na_col = "#E4E4E4", height = unit(nrow(RSSM) * RH, "mm"),
                                row_names_gp = gpn(col = ifelse(regs %in% c("NR2F2(+)", "TP63(+)"), DB6DARK, INK),
                                                   fontface = ifelse(regs %in% c("NR2F2(+)", "TP63(+)"), "bold", "plain")),
                                cell_fun = function(j, i, x, y, w, h, fill) if (isTRUE(BOX[i, j])) grid.rect(x, y, w, h, gp = gpar(col = INK, fill = NA, lwd = 0.9))),
                           common))
  hE <- do.call(Heatmap, c(list(RECM, name = "recon", col = colE, height = unit(2 * RH, "mm"), row_names_gp = gpn(col = INK, fontface = "italic")), common))
  lgp <- list(title_gp = gpar(fontsize = 5.2, fontfamily = "Arial", fontface = "plain"), labels_gp = gpn(), direction = "horizontal",
              legend_width = unit(11, "mm"), grid_height = unit(1.6, "mm"), title_position = "topleft", title_gap = unit(0.6, "mm"))
  lg1 <- do.call(Legend, c(list(col_fun = colP, title = "Programme z", at = c(-2, 0, 2), labels = c("−2", "0", "2")), lgp))
  lg2 <- do.call(Legend, c(list(col_fun = colR, title = "Regulon RSS", at = c(0.2, 0.35, 0.5), labels = c("0.2", "0.35", "0.5")), lgp))
  lg3 <- do.call(Legend, c(list(col_fun = colE, title = "Masked reconstruction (bin)", at = c(0, 15, 30), labels = c("0", "15", "30")), lgp))
  lg4 <- Legend(labels = c("top regulon", "DB6"), title = "Boxed", type = "points", pch = 0, size = unit(2.0, "mm"), background = "#FFFFFF",
                legend_gp = gpar(col = c(INK, DB6DARK), lwd = 1.1), title_gp = gpar(fontsize = 5.2, fontfamily = "Arial", fontface = "plain"),
                labels_gp = gpn(), grid_height = unit(2.0, "mm"), grid_width = unit(2.4, "mm"), title_position = "topleft", nrow = 1, title_gap = unit(0.6, "mm"))
  pk <- if (V2) packLegend(lg1, lg2, lg3, lg4, direction = "vertical", row_gap = unit(1.6, "mm")) else
        packLegend(lg1, lg2, lg3, lg4, direction = "horizontal", column_gap = unit(2.6, "mm"))
  LSIDE <- if (V2) "right" else "bottom"
  nk <- sum(PW[ORDER] == "ON cone"); kk <- match(DB6ID, ORDER[PW[ORDER] == "ON cone"]); sl <- match("ON cone", levels(splitf))
  LGW <- NA_real_; LGH <- NA_real_
  draw_i <- function() {
    ht <- draw(hP %v% hR %v% hE, ht_gap = unit(c(0.8, 2.5), "mm"), padding = unit(c(0.8, 0.6, 1.0, 0.8), "mm"),
               annotation_legend_list = pk, annotation_legend_side = LSIDE, show_heatmap_legend = FALSE, legend_gap = unit(if (V2) 3.0 else 1.2, "mm"))
    decorate_heatmap_body("recon", column_slice = sl, {
      grid.rect(x = unit((kk - 0.5) / nk, "npc"), y = unit(0.5, "npc"), width = unit(1 / nk, "npc"), height = unit(1, "npc"),
                gp = gpar(col = DB6DARK, fill = NA, lwd = 1.3))
    })
    decorate_heatmap_body("recon", column_slice = 1, {          # group name of the two reconstruction rows, in the gap above them
      grid.text("Masked reconstruction", x = unit(0, "npc"), y = unit(1, "npc") + unit(0.45, "mm"), just = c("left", "bottom"),
                gp = gpar(fontsize = 5.0, fontfamily = "Arial", col = INK))
    })
    LGW <<- tryCatch(grid::convertWidth(grid::grobWidth(pk@grob), "mm", valueOnly = TRUE), error = function(e) NA_real_)
    LGH <<- tryCatch(grid::convertHeight(grid::grobHeight(pk@grob), "mm", valueOnly = TRUE), error = function(e) NA_real_)
  }
  tf <- tempfile(fileext = ".svg"); svglite::svglite(tf, width = W / 25.4, height = H / 25.4, system_fonts = list(sans = "Arial"))
  draw_i(); invisible(grDevices::dev.off()); unlink(tf)
  lbox <- if (!(is.finite(LGW) && is.finite(LGH))) c(0.6, H - 8.6, W - 0.6, H - 0.5) else if (V2)
            c(W - 0.8 - LGW - 0.3, (H - LGH) / 2 - 0.3, W - 0.8 + 0.1, (H + LGH) / 2 + 0.3) else
            c((W - LGW) / 2 - 0.3, H - 0.6 - LGH - 0.3, (W + LGW) / 2 + 0.3, H - 0.6 + 0.1)
  save_r_panel(draw_i, STEM[["i"]], W, H, OUT, legend_boxes_mm = list(lbox),
               provenance = pv("panel g"))
  CHECKS$i <- list(regulon_rows = regs, top_regulon = as.list(TOP), recon_db6 = RECM[, DB6ID],
                   recon_next = apply(RECM[, setdiff(ORDER, DB6ID)], 1, max), recon_next_id = apply(RECM[, setdiff(ORDER, DB6ID)], 1, function(v) names(v)[which.max(v)]),
                   programme_means = pm, rss_range = range(RSSM, na.rm = TRUE), rss_na = sum(is.na(RSSM)), legend_box_mm = lbox,
                   counts_range = range(CNT), recon_n_test_donors_range = range(rec$n_test_donors),
                   recon_n_test_donors_values = sort(unique(rec$n_test_donors)), recon_db6_n_test_donors = unique(rec[lynBC_id == DB6ID]$n_test_donors),
                   v2_tracks = if (V2) list(reference_cells_audit_n_cells = range(AUD$n_cells), reference_cells_total = sum(AUD$n_cells),
                                            donors_audit_n_donors = range(AUD$n_donors), readback_pct_audit_loso = range(100 * AUD$loso_cross_study_recall),
                                            readback_mean_pct = mean(100 * AUD$loso_cross_study_recall), external_bc_cells_2l_total = range(CNT),
                                            external_total = sum(CNT)) else NULL)
  wt(data.table(row = c(rownames(PZ), regs, rownames(RECM)), block = c(rep("programme_z", 3), rep("regulon_RSS_mean5", length(regs)), rep("reconstructed_bin", 2)),
                rbind(PZ, RSSM, RECM)), "F2i_matrix.tsv")
  flush_json()
}

flush_json()
cat("FIG2 b e g DONE:", paste(names(BLOCK)[BLOCK %in% only], collapse = " "), "\n")
