#!/usr/bin/env Rscript
# Figure 2, panels a, c, d and f.
#   a  UMAP of the bipolar cells, coloured by the 28 subgroups, with outlines of the 14 published types
#   c  programme occlusion: change along the identity direction of each subgroup after the members of a programme are zeroed
#   d  expression per cell of the five top-ranked marker genes of the DB6 subgroup in the 14 published types
#   f  expression differences between the two largest FMB subgroups within donors
options(warn = 1)                              # warnings are printed where they arise
HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(HERE, "..", "common", "lynkeus_common.R"))
OLD <- rel_path("analyses/figure_inputs/Figure2/base/data")
G2 <- rel_path("perturbation_library/targeted_experiments/programme_occlusion")
SRC <- src_path("Fig2"); OUT <- NULL
LET <- c("a", "c", "d", "f"); only <- LET[vapply(LET, want, TRUE)]
SCRIPT <- "fig2/render_fig2_acdf.R"
PW <- list(); PH <- list()
for (k in LET) { s <- panel_size(paste0("Fig2", k)); PW[[k]] <- s[["W"]]; PH[[k]] <- s[["H"]] }
SG <- fread(file.path(OLD, "fig2_subgroups.tsv"), colClasses = list(character = "number"))
stopifnot(nrow(SG) == 28, !anyDuplicated(SG$lynBC_id))
ORDER <- SG$lynBC_id; NUM <- setNames(SG$number, ORDER); TYP <- setNames(SG$type, ORDER); PWY <- setNames(SG$pathway, ORDER); LABS <- setNames(SG$label, ORDER)
stopifnot(all(TYP %in% EYE_BC_TYPE_ORDER), all(unname(PWY) == unname(EYE_BC_TYPE_PATH[TYP])))
SGCOL <- eye_subgroup_colours(TYP, ORDER); TYPECOL <- EYE_BC_TYPE_COL; PATHCOL <- EYE_BC_PATH_COL
UP <- unname(EYE_DIRECTION_COL[["up"]]); DOWN <- unname(EYE_DIRECTION_COL[["down"]])
PROV <- list(); LOG <- list()
panel <- function(id, expr) tryCatch(expr, error = function(e) { cat(sprintf("PANEL %s FAILED: %s\n", id, conditionMessage(e))); LOG[[paste0("failed_", id)]] <<- conditionMessage(e) })
prov <- function(fn) list(script = SCRIPT, panel = fn)
wt <- function(d, n) { tmp <- file.path(SRC, paste0(".", n, ".tmp")); fwrite(d, tmp, sep = "\t", na = "NA"); stopifnot(file.rename(tmp, file.path(SRC, n))) }
lwp <- function(pt) pt / (0.75 * .pt)                                       # ggplot linewidth of a line that is pt points wide
num <- function(v, d = 2) mns(formatC(v, format = "f", digits = d))

# ======================================================================================================================= a
if ("a" %in% only) panel("a", {
  suppressPackageStartupMessages(library(mascarade))
  W <- PW[["a"]]; H <- PH[["a"]]
  d <- fread(file.path(SRC, "Fig2a_bc_umap_all_cells.tsv.gz"), colClasses = list(character = "subgroup_number"))
  stopifnot(nrow(d) == 249983, setequal(unique(d$lynBC_id), ORDER), !anyNA(d$x), !anyNA(d$y))
  d[, type := unname(TYP[lynBC_id])]
  cat(sprintf("column published_type equals the type of the subgroup in %.4f of the cells; subgroup_number equals the table in %.4f\n",
              mean(d$published_type == d$type), mean(d$subgroup_number == unname(NUM[d$lynBC_id]))))
  TYPES <- EYE_BC_TYPE_ORDER[EYE_BC_TYPE_ORDER %in% unique(d$type)]; stopifnot(length(TYPES) == 14)
  DARK <- stats::setNames(blend_hex(TYPECOL[TYPES], 0.72, bg = "#111111"), TYPES)
  # key: three rows (the three palettes | the outline | a number) in a corner that holds no cell; if no corner is free, the map leaves a band under it for the key
  KT <- c(names(PATHCOL), sprintf("Published type (%d)", length(TYPES)), sprintf("Subgroup (%d)", length(ORDER)))
  w3 <- text_w(KT[1:3], 5); x3 <- cumsum(c(0, head(1.6 + w3 + 1.8, -1)))    # left edge of each palette entry: dot at +0.65, text from +1.6
  KW <- max(sum(1.6 + w3) + 2 * 1.8, 5.8 + max(text_w(KT[4:5], 5))) + 0.8; KH <- 3 * 2.7 + 0.6
  cnt <- function(x0, y0) g[x > x0 - 0.4 & x < x0 + KW + 0.4 & y > y0 - 0.4 & y < y0 + KH + 0.4, .N]
  d[, `:=`(ux = x, uy = y)]
  for (band in c(0, KH + 1.0)) {
    m <- fit_map(d$ux, d$uy, c(4.0, 3.0 + band, W - 4.0, H - 5.0)); d[, `:=`(x = m$fx(ux), y = m$fy(uy))]
    g <- print_grid(d, 0.145)
    cand <- data.table(corner = c("bottom right", "top right", "top left"), x0 = c(W - KW - 0.6, W - KW - 0.6, 4.6), y0 = c(0.6, H - KH - 0.6, H - KH - 0.6))
    cand[, n := mapply(cnt, x0, y0)]; n_arrow <- g[x < 13.5 & y < 10, .N]
    cat(sprintf("band %.1f mm under the map: dots under the key %s; under the UMAP arrows %d\n", band, paste(sprintf("%s %d", cand$corner, cand$n), collapse = ", "), n_arrow))
    if (any(cand$n == 0) && n_arrow == 0) break
  }
  if (!(any(cand$n == 0) && n_arrow == 0)) stop("no place without cells for the key or for the UMAP arrows")
  kc <- cand[n == 0][1]
  g[, col := unname(SGCOL[lynBC_id])]
  cat("cells", nrow(d), "dots drawn", nrow(g), "map box (mm)", round(m$box, 1), "\n")
  io <- island_outlines(d$x, d$y, d$type, d$lynBC_id, minSize = 50); msk <- io$mask; SH <- io$share[match(ORDER, sub)]
  cat("subgroups outlined as an island of their own:", paste(unname(LABS[SH[own_cluster == TRUE]$sub]), collapse = ", "), "| smallest share of a subgroup's cells inside the outline of its type:", round(min(SH$inside), 3), "\n")
  stopifnot(setequal(unique(msk$cl), TYPES), all(SH$inside >= 0.5))
  dense <- function(mk, step = 0.12) mk[, { i <- seq_len(.N); j <- c(i[-1], 1L); rbindlist(lapply(i, function(k) { n <- max(2, ceiling(sqrt((x[j[k]] - x[k])^2 + (y[j[k]] - y[k])^2) / step)); t <- seq(0, 1, length.out = n); data.table(x = x[k] + t * (x[j[k]] - x[k]), y = y[k] + t * (y[j[k]] - y[k])) })) }, by = group][, .(x, y)]
  LEG <- data.table(x0 = c(0, 0, kc$x0), y0 = c(H - 4, 0, kc$y0), x1 = c(4, 13.5, kc$x0 + KW), y1 = c(H, 10, kc$y0 + KH))               # panel letter, axis arrows, key
  KO <- dense(msk)
  SINGLE <- TYPES[vapply(TYPES, function(t) sum(TYP[ORDER] == t) == 1, TRUE)]; ONE <- stats::setNames(vapply(SINGLE, function(t) ORDER[TYP[ORDER] == t], ""), SINGLE)
  tl <- data.table(label = ifelse(TYPES %in% SINGLE, paste(NUM[ONE[TYPES]], TYPES), TYPES), island = TYPES)
  MULTI <- ORDER[!(TYP[ORDER] %in% SINGLE)]; sl <- data.table(label = unname(NUM[MULTI]), island = MULTI)
  own_t <- g[, .(x, y, island = type)]; own_s <- g[, .(x, y, island = lynBC_id)]
  # names and numbers share the white between the islands: both orders are tried (names first, numbers first) and the layout with the shorter longest line is kept;
  # the second call goes on from the first (no label on a label or on its line); a line never runs over the dots of another subgroup or type if a place without that exists
  place_all <- function(first) {
    pn <- function(p0 = NULL, s0 = NULL) place_labels(tl, own_t, W, H, boxes = LEG, pt = 5.5, dia = 0.17, pad = 0.7, keep_off = KO, face = "bold", leader_from = 2.4, cross_ok = TRUE, clear = TRUE, placed0 = p0, segs0 = s0)
    ps <- function(p0 = NULL, s0 = NULL) place_labels(sl, own_s, W, H, boxes = LEG, pt = 5, dia = 0.17, pad = 0.35, keep_off = KO, leader_from = 0.9, cross_ok = TRUE, clear = TRUE, placed0 = p0, segs0 = s0)
    if (first == "names") { lt <- pn(); ls <- ps(attr(lt, "placed"), attr(lt, "segs")) } else { ls <- ps(); lt <- pn(attr(ls, "placed"), attr(ls, "segs")) }
    len <- c(lt[leader == TRUE, sqrt((lx - tx)^2 + (ly - ty)^2)], ls[leader == TRUE, sqrt((lx - tx)^2 + (ly - ty)^2)])
    list(first = first, t = lt, s = ls, longest = if (length(len)) max(len) else 0, total = sum(len))
  }
  sols <- Filter(Negate(is.null), lapply(c("names", "numbers"), function(f) tryCatch(place_all(f), error = function(e) { cat("layout with the", f, "first failed:", conditionMessage(e), "\n"); NULL })))
  stopifnot(length(sols) > 0)
  for (z in sols) cat(sprintf("layout with the %s first: longest line %.1f mm, all lines together %.1f mm\n", z$first, z$longest, z$total))
  best <- sols[[which.min(vapply(sols, function(z) z$longest + 0.05 * z$total, 0))]]; lab_t <- best$t; lab_s <- best$s
  nm <- lab_t[!(island %in% SINGLE)]; mg <- lab_t[island %in% SINGLE]
  mg[, `:=`(num = unname(NUM[ONE[island]]), wn = text_w(unname(NUM[ONE[island]]), 5), wname = text_w(island, 5.5, "bold"))]; mg[, tot := wn + 0.8 + wname]   # number in the style of the numbers, name in the style of the names
  stopifnot(all(mg$tot <= text_w(mg$label, 5.5, "bold") + 0.6))
  ky <- kc$y0 + KH - 1.65; kx <- kc$x0 + 0.4
  pa <- mm_canvas(W, H) + dots(g, g$col, 0.17) +
    geom_polygon(data = msk, aes(x, y, group = group), fill = NA, colour = DARK[msk$cl], linewidth = lwp(0.35), linetype = "42") +
    label_layers(lab_s, colour = INK, pt = 5, lead = "#6B7280") +
    (if (any(lab_t$leader)) geom_segment(data = lab_t[leader == TRUE], aes(x = lx, y = ly, xend = tx, yend = ty), colour = "#8C8C8C", linewidth = 0.2)) +
    geom_text(data = nm, aes(x, y, label = label), colour = unname(DARK[nm$island]), family = "Arial", fontface = "bold", size = 5.5 / .pt, vjust = 0.5, hjust = 0.5) +
    geom_text(data = mg, aes(x = x - tot / 2 + wn / 2, y = y, label = num), colour = INK, family = "Arial", size = 5 / .pt, vjust = 0.5, hjust = 0.5) +
    geom_text(data = mg, aes(x = x + tot / 2 - wname / 2, y = y, label = island), colour = unname(DARK[mg$island]), family = "Arial", fontface = "bold", size = 5.5 / .pt, vjust = 0.5, hjust = 0.5) +
    umap_arrows(names = c("UMAP 1", "UMAP 2")) +
    annotate("point", x = kx + x3 + 0.65, y = ky, colour = unname(PATHCOL), size = pt_mm(1.3), stroke = 0, shape = 16) +
    annotate("text", x = kx + x3 + 1.6, y = ky, label = KT[1:3], hjust = 0, vjust = 0.5, family = "Arial", size = 5 / .pt, colour = "#222222") +
    annotate("segment", x = kx, xend = kx + 4.6, y = ky - 2.7, yend = ky - 2.7, colour = "#555555", linewidth = lwp(0.35), linetype = "42") +
    annotate("text", x = kx + 2.3, y = ky - 5.4, label = "00", hjust = 0.5, vjust = 0.5, family = "Arial", size = 5 / .pt, colour = INK) +
    annotate("text", x = kx + 5.8, y = c(ky - 2.7, ky - 5.4), label = KT[4:5], hjust = 0, vjust = 0.5, family = "Arial", size = 5 / .pt, colour = "#222222")
  n_sg <- d[, .N, by = lynBC_id][match(ORDER, lynBC_id)]; n_dot <- g[, .N, by = lynBC_id][match(ORDER, lynBC_id)]
  NP <- rbind(lab_s[, .(island, x, y, leader)], mg[, .(island = unname(ONE[island]), x = x - tot / 2 + wn / 2, y, leader)])[match(ORDER, island)]; stopifnot(!anyNA(NP$x))
  wt(data.table(lynBC_id = ORDER, number = unname(NUM[ORDER]), published_type = unname(TYP[ORDER]), pathway = unname(PWY[ORDER]), cells = n_sg$N, dots = n_dot$N, colour = unname(SGCOL[ORDER]),
                number_x_mm = round(NP$x, 2), number_y_mm = round(NP$y, 2), number_has_line = NP$leader, number_stands_with_the_type_name = ORDER %in% ONE,
                share_of_cells_inside_the_outline_of_the_type = round(SH$inside, 4), outlined_as_an_island_of_its_own = SH$own_cluster), "Fig2a_subgroups.tsv")
  wt(data.table(published_type = TYPES, cells = d[, .N, by = type][match(TYPES, type)]$N, name_x_mm = round(lab_t$x[match(TYPES, lab_t$island)], 2), name_y_mm = round(lab_t$y[match(TYPES, lab_t$island)], 2),
                name_has_line = lab_t$leader[match(TYPES, lab_t$island)], outline_parts = msk[, uniqueN(group), by = cl][match(TYPES, cl)]$V1), "Fig2a_types.tsv")
  PROV$a <- prov("panel a")
  save_r_panel(pa, "Fig2a", W, H, OUT, legend_boxes_mm = list(legend_box(kc$x0, kc$y0, kc$x0 + KW, kc$y0 + KH, H)), provenance = PROV$a)
  LOG$a <- list(cells = nrow(d), dots = nrow(g), key_corner = as.list(kc), numbers_with_line = sum(lab_s$leader), names_with_line = sum(lab_t$leader), placed_first = best$first, longest_line_mm = best$longest)
})

if ("c" %in% only) panel("c", {
  W <- PW[["c"]]; H <- PH[["c"]]
  man <- jsonlite::read_json(file.path(G2, "g2_fig_tables_manifest.json"))
  o <- fread(file.path(G2, "g2_fig2c_occlusion.tsv"))
  PROGS <- c("ON_BP_signalplex", "ON_BP_effector", "OFF_BP_glutamate", "oxidative_stress")
  PC <- eye_set("bc_programme"); PLAB <- eye_labels("bc_programme"); stopifnot(identical(names(PC), PROGS))
  o[, `:=`(ok = status == "OK", val = as.character(validated) %in% c("True", "TRUE"), opp = as.character(opposes_identity_significant) %in% c("True", "TRUE"))]
  stopifnot(nrow(o) == 112, man$rows[["2c"]] == 112, sum(o$ok) == 106, man$rows[["2c_encoded"]] == 106, setequal(o$program, PROGS), setequal(o$lynBC_id, ORDER),
            sum(o$val) == 5, man$n_validated == 5, sum(o$opp) == 5, !any(o$val & o$opp), all(o[ok == FALSE, is.na(fold_over_null)]),
            all(o[ok == TRUE, abs(abs(signed_fold_over_null) - fold_over_null) < 1e-12]), all(o[ok == TRUE, sign(signed_fold_over_null) == sign(identity_loss_donor_mean)]),
            all(o[val == TRUE]$signed_fold_over_null > 1), all(o[opp == TRUE]$signed_fold_over_null < -1))
  o[, mark := fifelse(val, "away, all criteria", fifelse(opp, "toward, all criteria", fifelse(ok, "none", "not evaluable")))]
  tf <- function(v) sign(v) * log2(1 + abs(v)); TK <- c(-8, -3, -1, 0, 1, 3)                    # the axis is linear in log2(1 + fold), signed
  pth <- unique(unname(PWY[ORDER])); stopifnot(identical(pth, names(PATHCOL)))
  o[, xi := match(lynBC_id, ORDER)]; o[, xb := xi + c(0, 0.9, 1.8)[match(unname(PWY[lynBC_id]), pth)]]
  o[, x := xb + c(-0.27, -0.09, 0.09, 0.27)[match(program, PROGS)]]; o[, y := tf(signed_fold_over_null)]
  ax <- unique(o[, .(lynBC_id, xb)])[order(xb)]; ax[, `:=`(label = unname(LABS[lynBC_id]), type = unname(TYP[lynBC_id]), path = unname(PWY[lynBC_id]))]
  ax[, band := (cumsum(c(1, head(type, -1) != tail(type, -1))) %% 2) == 0]                       # a light band under every second published type
  top <- ax[, .(x0 = min(xb) - 0.42, x1 = max(xb) + 0.42, x = mean(range(xb))), by = path]
  YM <- max(abs(o$y), na.rm = TRUE) * 1.10; YH <- YM * 1.30; SLATE <- "#334155"; KW <- 27.0     # KW: width of the key column at the right (mm)
  XL <- c(min(ax$xb) - 0.75, max(ax$xb) + 0.75)
  base_c <- ggplot() +
    geom_rect(data = ax[band == TRUE], aes(xmin = xb - 0.5, xmax = xb + 0.5, ymin = -YM, ymax = YM), fill = "#F3F5F8") +
    geom_hline(yintercept = 0, colour = "#475569", linewidth = 0.3) + geom_hline(yintercept = tf(c(-1, 1)), linetype = "22", colour = "#94A3B8", linewidth = 0.25) +
    geom_point(data = o[ok == FALSE], aes(x, 0), shape = 4, colour = "#8A93A0", size = 0.7, stroke = 0.3) +
    geom_point(data = o[mark == "none"], aes(x, y, colour = I(unname(PC[program]))), size = 0.8, stroke = 0) +
    geom_point(data = o[opp == TRUE], aes(x, y, colour = I(unname(PC[program]))), shape = 21, fill = "#FFFFFF", size = 1.6, stroke = 0.6) +
    geom_point(data = o[val == TRUE], aes(x, y, fill = I(unname(PC[program]))), shape = 21, colour = "#111111", size = 2.0, stroke = 0.5) +
    geom_segment(data = top, aes(x = x0, xend = x1, y = YH * 0.985, yend = YH * 0.985), colour = SLATE, linewidth = 0.3) +
    geom_text(data = top, aes(x = x, y = YH * 0.93, label = path), colour = SLATE, vjust = 1, size = 5.2 / .pt, family = "Arial") +
    scale_x_continuous(breaks = ax$xb, labels = ax$label, expand = c(0, 0)) +
    scale_y_continuous(breaks = tf(TK), labels = as.character(abs(TK)), expand = c(0, 0)) +
    coord_cartesian(xlim = XL, ylim = c(-YM, YH), clip = "off") +
    labs(x = NULL, y = "Fold over the matched null") +
    theme_eye() + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 5.2), axis.text.y = element_text(size = 5.2), axis.title.y = element_text(size = 5.6),
                        plot.margin = margin(3.0, KW + 0.4, 0.6, 0.6, "mm"))
  pm <- facet_mm(base_c, W, H); ux <- diff(XL) / pm[1]; uy <- (YH + YM) / pm[2]               # data units per mm
  kx <- XL[2] + 2.0 * ux; ky <- function(row) YH - (0.9 + (row - 0.5) * 2.45) * uy            # key column: rows from the top of the plot area
  rows <- c("↑ away from own identity", unname(PLAB[PROGS]), "away, all criteria", "toward, all criteria", "not evaluable", "↓ toward own identity")
  yy <- c(ky(1), ky(2.3 + 0:3), ky(6.9 + 0:2), -YM + 0.9 * uy)
  pc <- base_c +
    annotate("text", x = kx, y = yy[c(1, 9)], label = rows[c(1, 9)], hjust = 0, vjust = 0.5, size = 5 / .pt, family = "Arial", colour = "#64748B") +
    annotate("point", x = kx + 0.9 * ux, y = yy[2:5], colour = unname(PC[PROGS]), size = 1.3, stroke = 0) +
    annotate("point", x = kx + 0.9 * ux, y = yy[6], shape = 21, fill = "#64748B", colour = "#111111", size = 2.0, stroke = 0.5) +
    annotate("point", x = kx + 0.9 * ux, y = yy[7], shape = 21, fill = "#FFFFFF", colour = "#64748B", size = 1.6, stroke = 0.6) +
    annotate("point", x = kx + 0.9 * ux, y = yy[8], shape = 4, colour = "#8A93A0", size = 0.7, stroke = 0.3) +
    annotate("text", x = kx + 2.6 * ux, y = yy[2:8], label = rows[2:8], hjust = 0, vjust = 0.5, size = 5 / .pt, family = "Arial", colour = "#222222")
  g0 <- ggplotGrob(base_c); wsm <- .eye_units_mm(g0$widths, W, TRUE); hsm <- .eye_units_mm(g0$heights, H, FALSE); Lp <- g0$layout[grepl("^panel", g0$layout$name), ][1, ]
  px1 <- sum(wsm[seq_len(Lp$r)]); py0 <- sum(hsm[seq_len(Lp$t - 1)]); py1 <- sum(hsm[seq_len(Lp$b)])
  wt(o[order(xi, match(program, PROGS)), .(lynBC_id, label = unname(LABS[lynBC_id]), pathway = unname(PWY[lynBC_id]), program, programme_label = unname(PLAB[program]), status, identity_loss_x1e5,
       fold_over_null, signed_fold_over_null, ci_low, ci_high, BH_FDR, mark, x_position = round(x, 3), y_position = round(y, 5), colour = unname(PC[program]))], "Fig2c_occlusion_points.tsv")
  vv <- o[val == TRUE]; oo <- o[opp == TRUE]; nn <- o[ok == TRUE & BH_FDR < 0.05 & val == FALSE & opp == FALSE]
  PROV$c <- prov("panel c")
  save_r_panel(pc, "Fig2c", W, H, OUT, legend_boxes_mm = list(c(px1 + 1.4, py0, W - 0.3, py1)), provenance = PROV$c)
  LOG$c <- list(validated = nrow(vv), toward_own = nrow(oo), not_evaluable = sum(!o$ok), bh_below_005_without_ring = nrow(nn), y_limit = YM)
})

# ======================================================================================================================= d
if ("d" %in% only) panel("d", {
  W <- PW[["d"]]; H <- PH[["d"]]
  x <- fread(file.path(SRC, "Fig2d_db6_markers_by_cell.tsv.gz")); bt <- fread(file.path(SRC, "Fig2d_db6_markers_by_type.tsv"))
  GENES <- c("ROBO1", "RASGEF1B", "SPOCK3", "PTPRM", "LRRC4C"); TYPES <- EYE_BC_TYPE_ORDER
  stopifnot(nrow(x) == 519173, setequal(unique(x$published_type), TYPES), all(GENES %in% names(x)), nrow(bt) == 70)
  vd <- melt(x, id.vars = "published_type", measure.vars = GENES, variable.name = "gene", value.name = "value")
  vd[, `:=`(type_f = factor(published_type, levels = TYPES), gene_f = factor(gene, levels = GENES))]
  FS <- 5.2
  pd_ <- ggplot(vd, aes(x = type_f, y = value, fill = published_type)) +
    geom_violin(scale = "width", trim = TRUE, colour = INK, linewidth = 0.18, width = 0.9, show.legend = FALSE) +
    facet_grid(gene_f ~ ., scales = "free_y", switch = "y") +
    scale_fill_manual(values = TYPECOL) +
    scale_y_continuous(breaks = NULL) +
    labs(x = NULL, y = "Expression,\nln(1 + CP10K)") +
    theme_eye() +
    theme(strip.text.y.left = element_text(size = FS, face = "italic", angle = 0, hjust = 1, colour = INK, margin = margin(r = 0.8, unit = "mm")), strip.background = element_blank(),
          strip.placement = "outside", strip.clip = "off", panel.spacing.y = unit(0.25, "mm"), axis.line.y = element_blank(),
          axis.text.x = element_text(size = FS, colour = INK, angle = 90, hjust = 1, vjust = 0.5), axis.title.y = element_text(size = 5.4),
          plot.margin = margin(3.0, 0.8, 0.6, 0.6, "mm"))
  db6 <- bt[published_type == "DB6"]; oth <- bt[published_type != "DB6", .(next_mean = max(mean_log1p_cp10k), next_type = published_type[which.max(mean_log1p_cp10k)]), by = gene]
  nt <- x[, .N, by = published_type][match(TYPES, published_type)]
  PROV$d <- prov("panel d")
  save_r_panel(pd_, "Fig2d", W, H, OUT, legend_boxes_mm = list(), provenance = PROV$d)
  LOG$d <- list(cells = nrow(x), db6_is_highest = all(db6$mean_log1p_cp10k > oth$next_mean[match(db6$gene, oth$gene)]))
})

# ======================================================================================================================= f
if ("f" %in% only) panel("f", {
  suppressPackageStartupMessages(library(ggdist))
  W <- PW[["f"]]; H <- PH[["f"]]
  res <- fread(file.path(OLD, "2j_results.tsv")); dd <- fread(file.path(OLD, "2j_donor_deltas.tsv"))
  GENES <- c("GRIK1", "GRID2", "DLG2", "TAFA4")
  stopifnot(nrow(dd) == 70, all(res$n_donors == 70), uniqueN(res$pair) == 1, res$pair[1] == "lynBC_03_minus_lynBC_00", all(paste0(c("mean__", "detect__"), rep(GENES, each = 2)) %in% res$feature))
  long <- melt(dd, id.vars = "donor_code", measure.vars = paste0("mean__", GENES), variable.name = "feature", value.name = "v")
  long[, gene := sub("^mean__", "", feature)]; long[, pos := match(gene, GENES)]
  est <- res[match(paste0("mean__", GENES), feature)]; est[, `:=`(gene = GENES, pos = seq_along(GENES))]
  det <- res[match(paste0("detect__", GENES), feature)]; det[, `:=`(gene = GENES, pos = seq_along(GENES))]
  stopifnot(!anyNA(long$v), max(abs(long[, mean(v), by = gene][match(GENES, gene)]$V1 - est$estimate)) < 1e-6)                          # the estimate is the mean of the donor values
  lo <- min(quantile(long$v, 0.02, names = FALSE), min(est$ci_low)); hi <- max(quantile(long$v, 0.98, names = FALSE), max(est$ci_high))
  span <- hi - lo; cl <- c(lo - 0.08 * span, hi + 0.08 * span); yl <- c(cl[1] - 0.04 * diff(cl), cl[2] + 0.04 * diff(cl))
  long[, `:=`(out = v < cl[1] | v > cl[2], vc = pmin(pmax(v, cl[1]), cl[2]))]
  set.seed(3); long[, xj := pos - 0.27 + runif(.N, -0.10, 0.10)]
  PT <- EYE_EXPR_HEX[3]; EST <- EYE_EXPR_HEX[5]; FS <- 5.2
  br <- pretty(cl, 4); br <- br[br >= cl[1] & br <= cl[2]]
  est[, lab := sprintf("%s [%s, %s]", num(estimate), num(ci_low), num(ci_high))]
  det[, lab := sprintf("%s [%s, %s]", num(100 * estimate), num(100 * ci_low), num(100 * ci_high))]
  xlab2 <- sprintf("<i>%s</i><br><span style='color:#555555'>%s</span>", est$gene, det$lab)
  pf <- ggplot() +
    geom_hline(yintercept = 0, linetype = "22", colour = "#888888", linewidth = lwp(0.3)) +
    ggdist::stat_slab(data = long, aes(x = pos + 0.04, y = v, group = gene), orientation = "vertical", side = "right", normalize = "groups", scale = 0.40, adjust = 0.85,               # the cloud of a gene is cut by the plot area where its donors lie beyond the axis
                      slab_colour = INK, slab_linewidth = 0.24, fill = blend_hex(PT, 0.45)) +
    geom_point(data = long[out == FALSE], aes(x = xj, y = vc), colour = PT, size = pt_mm(0.5), stroke = 0, shape = 16) +
    geom_point(data = long[out == TRUE], aes(x = xj, y = vc), colour = PT, fill = "#FFFFFF", size = pt_mm(0.62), stroke = 0.2, shape = 21) +
    geom_segment(data = est, aes(x = pos - 0.06, xend = pos - 0.06, y = ci_low, yend = ci_high), colour = EST, linewidth = lwp(0.8)) +
    geom_point(data = est, aes(x = pos - 0.06, y = estimate), shape = 21, fill = "#FFFFFF", colour = EST, size = pt_mm(1.1), stroke = 0.33) +
    scale_x_continuous(breaks = est$pos, labels = xlab2, expand = c(0, 0), sec.axis = dup_axis(labels = est$lab, name = "Mean difference [95% CI]")) +
    scale_y_continuous(breaks = br, labels = mns(format(br, trim = TRUE, drop0trailing = TRUE)), expand = c(0, 0)) +
    coord_cartesian(ylim = yl, xlim = c(0.45, length(GENES) + 0.55), clip = "on") +
    labs(x = "Under each gene: detection difference, percentage points [95% CI]", y = "03 − 00 FMB, mean\nln(1 + CP10K)") +
    theme_eye() +
    theme(axis.line.x = element_blank(), axis.ticks.x = element_blank(), axis.line.x.top = element_blank(), axis.ticks.x.top = element_blank(),
          axis.text.x.bottom = ggtext::element_markdown(size = FS, colour = INK, family = "Arial", lineheight = 1.1, margin = margin(t = 0.8, unit = "mm")),
          axis.text.x.top = element_text(size = 5.0, colour = "#222222", margin = margin(b = 0.4, unit = "mm")),
          axis.title.x.bottom = element_text(size = 5.0, colour = "#333333"), axis.title.x.top = element_text(size = 5.0, colour = "#333333", margin = margin(b = 0.3, unit = "mm")),
          axis.text.y = element_text(size = FS), axis.title.y = element_text(size = 5.2, lineheight = 0.95), plot.margin = margin(3.0, 0.6, 0.6, 0.6, "mm"))
  wt(long[, .(donor_code, gene, difference_mean_ln1p_cp10k = v, beyond_the_axis = out)], "Fig2f_donor_differences.tsv")
  wt(rbind(est[, .(gene, measure = "mean ln(1 + CP10K)", estimate, ci_low, ci_high, n_donors, n_donors_positive)], det[, .(gene, measure = "detection fraction", estimate, ci_low, ci_high, n_donors, n_donors_positive)]), "Fig2f_summary.tsv")
  PROV$f <- prov("panel f")
  save_r_panel(pf, "Fig2f", W, H, OUT, legend_boxes_mm = list(), provenance = PROV$f)
  LOG$f <- list(axis = cl, beyond = sum(long$out))
})

lg <- file.path(SRC, sprintf("Fig2_log_%s.json", paste(only, collapse = ""))); tmp <- paste0(lg, ".tmp", Sys.getpid())
jsonlite::write_json(LOG, tmp, auto_unbox = TRUE, pretty = TRUE, digits = NA, null = "null"); stopifnot(file.rename(tmp, lg))
cat("FIG2 a c d f DONE:", paste(names(PROV), collapse = " "), "\n")
if (any(grepl("^failed_", names(LOG)))) { cat("FAILED PANELS:", paste(sub("^failed_", "", grep("^failed_", names(LOG), value = TRUE)), collapse = " "), "\n"); quit(status = 1) }
