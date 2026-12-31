#!/usr/bin/env Rscript
# Figure 1, panels c, d and e.
#   c  scores of the 19 functional programmes in each major class
#   d  expression per cell of genes of the visual cycle and of aqueous humour dynamics in the cell types that carry them
#   e  major-class readout of the 25 sealed donors as a chord diagram
options(warn = 1)
HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(HERE, "..", "common", "lynkeus_common.R"))
suppressPackageStartupMessages({ library(grid); library(circlize) })
SRC <- src_path("Fig1"); OUT <- NULL
LET <- c("c", "d", "e"); only <- LET[vapply(LET, want, TRUE)]
SCRIPT <- "fig1/render_fig1_cde.R"
PW <- list(); PH <- list()
for (k in LET) { s <- panel_size(paste0("Fig1", k)); PW[[k]] <- s[["W"]]; PH[[k]] <- s[["H"]] }
ORD <- EYE_BROAD19_ORDER; B19 <- EYE_BROAD19_COL; BLAB <- EYE_BROAD19_LABEL
lwp <- function(pt) pt / (0.75 * .pt)                                       # ggplot linewidth of a line that is pt points wide
PROV <- list(); LOG <- list()
panel <- function(id, expr) tryCatch(expr, error = function(e) { cat(sprintf("PANEL %s FAILED: %s\n", id, conditionMessage(e))); LOG[[paste0("failed_", id)]] <<- conditionMessage(e) })
prov <- function(fn) list(script = SCRIPT, panel = fn)
wt <- function(d, n) { dir.create(SRC, showWarnings = FALSE, recursive = TRUE); tmp <- file.path(SRC, paste0(".", n, ".tmp")); fwrite(d, tmp, sep = "\t", na = "NA"); stopifnot(file.rename(tmp, file.path(SRC, n))) }
fmt <- function(v) format(v, big.mark = ",", trim = TRUE)

if ("c" %in% only) panel("c", {
  suppressPackageStartupMessages(library(ggtext))
  W <- PW[["c"]]; H <- PH[["c"]]
  d <- fread(file.path(SRC, "Fig1c_programme_by_class.tsv"))
  AX <- unique(d$axis_id)
  stopifnot(length(AX) == 19, nrow(d) == 361, setequal(d$class, ORD), setequal(programme_id(AX), names(EYE_PROGRAMME_LABEL)), !anyNA(d$mean_score), min(d$mean_score) > 0, !anyNA(d$row_z),
            identical(ORD[11], "CB_NPCE"), !anyDuplicated(d[, .(axis_id, class)]))
  smax <- max(d$mean_score); zl <- c(-1, 3); FS <- 5; AMAX <- 30
  area <- function(v) AMAX * sqrt(pmax(v, 0) / smax) + 0.4
  dia <- function(v) 2 * sqrt(area(v) / pi) * 25.4 / 72                     # diameter in mm
  zc <- function(v) pmin(pmax(v, zl[1]), zl[2])
  DARK <- stats::setNames(blend_hex(unname(B19), 0.72, bg = "#111111"), names(B19))
  COOL <- c("#FFFFD9", "#C7E9B4", "#41B6C4", "#225EA8", "#081D58")           # yellow-green-blue, light to dark (ColorBrewer YlGnBu, five of its nine steps)
  PN <- unname(EYE_PROGRAMME_LABEL[programme_id(AX)])
  d[, `:=`(prog = factor(unname(EYE_PROGRAMME_LABEL[programme_id(axis_id)]), levels = rev(PN)), cls = factor(class, levels = ORD),
           seg = factor(ifelse(match(class, ORD) <= 10, "Retina", "Anterior segment"), levels = c("Retina", "Anterior segment")), dmm = dia(mean_score), zs = zc(row_z))]
  xlab <- stats::setNames(sprintf("<span style='color:%s'>%s</span>", DARK[ORD], BLAB[ORD]), ORD)
  vals <- sort(unique(pmax(round(stats::quantile(d$mean_score, c(0.5, 0.9, 1.0), names = FALSE), 1), 0.1))); stopifnot(length(vals) == 3)
  pc <- ggplot(d, aes(cls, prog)) +
    geom_point(aes(size = pt_mm(dmm), colour = zs), shape = 16, stroke = 0) +
    facet_grid(. ~ seg, scales = "free_x", space = "free_x") +
    scale_size_identity(guide = guide_legend(order = 2, title.position = "top", nrow = 1, override.aes = list(colour = "#777777")), breaks = pt_mm(dia(vals)), labels = ticks(vals), limits = c(0, pt_mm(dia(max(vals, smax))) * 1.001), name = "Mean score") +
    scale_colour_gradientn(colours = COOL, limits = zl, breaks = -1:3, labels = mns(as.character(-1:3)), name = "z-score across major classes",
                           guide = guide_colourbar(order = 1, direction = "horizontal", title.position = "top", barwidth = unit(21, "mm"), barheight = unit(1.4, "mm"))) +
    scale_x_discrete(position = "top", labels = xlab, expand = expansion(add = 0.6)) + scale_y_discrete(expand = expansion(add = 0.6)) +
    labs(x = NULL, y = NULL) + theme_eye() +
    theme(panel.border = element_rect(fill = NA, colour = "#475569", linewidth = 0.3), panel.grid.major = element_line(colour = "#E2E8F0", linewidth = 0.26), panel.grid.minor = element_blank(),
          axis.line = element_blank(), axis.ticks = element_line(colour = "#475569", linewidth = 0.26), axis.ticks.length = unit(0.5, "mm"),
          axis.text.x.top = ggtext::element_markdown(size = FS, angle = 90, hjust = 0, vjust = 0.5, family = "Arial", face = "bold"), axis.text.y = element_text(size = FS, colour = INK),
          strip.text.x = element_text(size = FS, colour = INK, margin = margin(b = 0.8, unit = "mm")), strip.background = element_blank(), strip.placement = "outside", strip.clip = "off",
          panel.spacing.x = unit(0.9, "mm"), legend.position = "bottom", legend.box = "horizontal", legend.box.just = "top", legend.spacing.x = unit(5, "mm"),
          legend.title = element_text(size = FS, face = "plain"), legend.text = element_text(size = FS), legend.key.size = unit(dia(max(vals)) + 0.6, "mm"), legend.margin = margin(0, 0, 0, 0),
          legend.box.spacing = unit(1.0, "mm"), plot.margin = margin(3.0, 0.8, 0.6, 0.6, "mm"))
  d[, programme_name := unname(EYE_PROGRAMME_LABEL[programme_id(axis_id)])]
  top <- d[, .SD[which.max(mean_score)], by = axis_id][match(AX, axis_id)]
  wt(d[order(match(axis_id, AX), match(class, ORD)), .(axis_id, programme = programme_name, class, class_name = unname(BLAB[class]), mean_score, z_score_across_classes = row_z, circle_diameter_mm = round(dmm, 3), shown_z = zs)], "Fig1c_dots.tsv")
  PROV$c <- prov("panel c")
  save_r_panel(pc, "Fig1c", W, H, OUT, legend_boxes_mm = list(), provenance = PROV$c)
  LOG$c <- list(size_mm = c(W, H), largest_circle_mm = dia(smax), smallest_circle_mm = min(d$dmm), size_key = vals, z_above_3 = sum(d$row_z > 3), z_below_minus1 = sum(d$row_z < -1))
})

if ("d" %in% only) panel("d", {
  W <- PW[["d"]]; H <- PH[["d"]]
  wd <- fread(file.path(SRC, "Fig1d_violin_all_cells.tsv.gz")); bg <- fread(file.path(SRC, "Fig1d_by_group.tsv"))
  GROUPS <- c("MG", "RPE", "CB_NPCE", "TM", "SC")
  GLAB <- c(MG = "MG", RPE = "RPE", CB_NPCE = "NPCE", TM = "TM", SC = "Schlemm's\ncanal")
  GCOL <- c(MG = B19[["MG"]], RPE = B19[["RPE"]], CB_NPCE = B19[["CB_NPCE"]], TM = B19[["Fibroblast"]], SC = B19[["Endothelium"]])
  GENES <- c("RLBP1", "RGR", "RPE65", "LRAT", "ATP1A2", "AQP1", "MYOC", "PECAM1")
  stopifnot(setequal(wd$group, GROUPS), identical(names(wd), c("group", GENES)), nrow(wd) == 351855, nrow(bg) == 40)
  vd <- melt(wd, id.vars = "group", variable.name = "gene", value.name = "value", variable.factor = FALSE)
  vd[, group_f := factor(group, levels = rev(GROUPS))]; vd[, gene_f := factor(gene, levels = GENES)]
  chk <- vd[, .(n = .N, mean = mean(value), share = mean(value > 0)), by = .(group, gene)]; chk <- merge(chk, bg, by = c("group", "gene"))
  stopifnot(nrow(chk) == 40, all(chk$n == chk$n_cells), max(abs(chk$mean - chk$mean_ln1p_cp10k)) < 1e-4, max(abs(chk$share - chk$share_of_cells_with_a_count)) < 1e-7)   # the cells drawn are the cells of the table
  FS <- 5.2
  p0 <- ggplot(vd, aes(x = value, y = group_f, fill = group)) +
    geom_violin(scale = "width", trim = TRUE, colour = INK, linewidth = 0.18, show.legend = FALSE) +
    facet_grid(. ~ gene_f, scales = "free_x") +
    scale_fill_manual(values = GCOL) +
    scale_x_continuous(breaks = NULL) +
    scale_y_discrete(labels = GLAB) +
    labs(x = "Expression per cell, ln(1 + counts per 10,000)", y = NULL) +
    theme_eye() +
    theme(strip.text.x = element_text(size = FS, face = "italic", angle = 65, hjust = 0, vjust = 0.5, margin = margin(b = 1.0, unit = "mm")),
          strip.clip = "off", panel.spacing.x = unit(0.25, "mm"), axis.line.x = element_blank(),
          axis.text.y = element_text(size = FS, colour = INK, lineheight = 0.9), axis.title.x = element_text(size = 5.2, lineheight = 0.95, margin = margin(t = 0.6, unit = "mm")), plot.margin = margin(7.0, 2.6, 0.8, 1.0, "mm"))   # right: the last gene name at 65 degrees ends about 1 mm past its facet
  g <- ggplotGrob(p0)
  pn <- g$layout[grepl("^panel", g$layout$name), ]; pn <- pn[order(pn$l), ]; stopifnot(nrow(pn) == 8)
  ab <- g$layout[grepl("^axis-b", g$layout$name), ]; pos <- max(c(pn$b, ab$b))
  g <- gtable::gtable_add_rows(g, unit(3.1, "mm"), pos = pos)
  fam <- function(lab) grid::grobTree(
    grid::segmentsGrob(x0 = unit(0.03, "npc"), x1 = unit(0.97, "npc"), y0 = unit(2.7, "mm"), y1 = unit(2.7, "mm"), gp = grid::gpar(col = "#6E6E6E", lwd = 0.3 / 0.75, lineend = "butt")),
    grid::textGrob(lab, x = unit(0.5, "npc"), y = unit(2.25, "mm"), vjust = 1, gp = grid::gpar(fontsize = FS, fontfamily = "Arial", col = INK)))
  g <- gtable::gtable_add_grob(g, fam("Visual cycle"), t = pos + 1, l = pn$l[1], r = pn$r[4], clip = "off", name = "family-visual-cycle")
  g <- gtable::gtable_add_grob(g, fam("Aqueous humour"), t = pos + 1, l = pn$l[5], r = pn$r[8], clip = "off", name = "family-aqueous")
  ng <- chk[, .(n = n[1]), by = group][match(GROUPS, group)]
  PROV$d <- prov("panel d")
  save_r_panel(g, "Fig1d", W, H, OUT, legend_boxes_mm = list(), provenance = PROV$d)
  LOG$d <- list(size_mm = c(W, H), cells = as.list(stats::setNames(ng$n, GROUPS)), cells_total = nrow(wd), orientation = "genes along the page")
})

if ("e" %in% only) panel("e", {
  W <- PW[["e"]]; H <- PH[["e"]]
  PANO <- rel_path("analyses/atlas_first_pass/fig1_paneye")
  FS_E <- 5.2; CEX <- FS_E / 6
  tab <- utils::read.delim(file.path(PANO, "fig1e_sealed25_locked5fold_broad_chord.tsv"), check.names = FALSE, stringsAsFactors = FALSE)
  ord <- ORD
  stopifnot(all(tab$true_broad %in% ord), all(tab$pred_broad %in% ord))
  cm <- matrix(0, length(ord), length(ord), dimnames = list(ord, ord))      # rows = reference label, cols = readout
  for (i in seq_len(nrow(tab))) cm[tab$true_broad[i], tab$pred_broad[i]] <- cm[tab$true_broad[i], tab$pred_broad[i]] + tab$n_cells[i]
  summ <- jsonlite::fromJSON(file.path(PANO, "fig1_summary.json"))
  acc <- sum(diag(cm)) / sum(cm)
  stopifnot(abs(acc - summ$sealed25_locked_5fold$broad_19_acc_locked_5fold) < 1e-9, sum(cm) == summ$sealed25_locked_5fold$n_sealed_ident_cells, all(rowSums(cm) > 0))
  recall <- diag(cm) / rowSums(cm)
  cmv <- sweep(cm, 1, rowSums(cm), "/")                                     # P(readout | reference)
  rows <- list()
  for (i in seq_len(nrow(cm))) for (j in seq_len(ncol(cm))) {
    if (cm[i, j] <= 0) next
    rows[[length(rows) + 1L]] <- data.frame(from = paste0("RD.", colnames(cm)[j]), to = paste0("REF.", rownames(cm)[i]), value = cmv[i, j], cls = colnames(cm)[j],
                                            diag = colnames(cm)[j] == rownames(cm)[i], stringsAsFactors = FALSE)
  }
  df <- do.call(rbind, rows)
  sectors <- c(paste0("REF.", ord), paste0("RD.", rev(ord)))
  stopifnot(all(sectors %in% c(df$from, df$to)))
  grid.col <- setNames(B19[sub("^(RD|REF)\\.", "", sectors)], sectors)
  link.col <- ifelse(df$diag, blend_hex(B19[df$cls], 0.80), blend_hex(B19[df$cls], 0.34))
  n <- length(ord)
  cpar <- function(xl, yl) circos.par(start.degree = 90 - 9 / 2, clock.wise = TRUE, canvas.xlim = xl, canvas.ylim = yl,
                                      gap.after = c(rep(0.55, n - 1L), 9, rep(0.55, n - 1L), 9), track.margin = c(0.004, 0.004))
  chord <- function() chordDiagram(df[, c("from", "to", "value")], order = sectors, grid.col = grid.col, col = link.col, transparency = 0, link.sort = TRUE, link.decreasing = TRUE,
                                   link.lwd = 0.4, link.border = "white", annotationTrack = "grid", annotationTrackHeight = mm_h(1.05))
  lab_of <- function(s) unname(BLAB[sub("^(RD|REF)\\.", "", s)])
  hdrL <- "Lynkeus\nreadout"; hdrR <- "Reference\nlabel"
  # ---- dry run on the same device type and size: sector middles, grid-track top radius, name widths (mm)
  tf <- tempfile(fileext = ".svg")
  svglite::svglite(tf, width = W / 25.4, height = H / 25.4, pointsize = 6, bg = "white", fix_text_size = FALSE, system_fonts = list(sans = "Arial", serif = "Arial", mono = "Arial"))
  par(mar = c(0, 0, 0, 0), family = "Arial", xpd = NA, ps = 6)
  circos.clear(); cpar(c(-1.6, 1.6), c(-1.65, 1.65)); chord()
  secs <- get.all.sector.index()
  mid <- sapply(secs, function(s) {
    a <- get.cell.meta.data("cell.start.degree", sector.index = s, track.index = 1); b <- get.cell.meta.data("cell.end.degree", sector.index = s, track.index = 1)
    if (b > a) b <- b - 360
    ((a + b) / 2) %% 360
  })
  rtop <- get.cell.meta.data("cell.top.radius", sector.index = secs[1], track.index = 1)
  circos.clear()
  Lmm <- strwidth(lab_of(secs), units = "inches", cex = CEX) * 25.4
  Hmm <- strheight("Mg", units = "inches", cex = CEX) * 25.4 * 1.35
  Whdr <- strwidth(c(hdrL, hdrR), units = "inches", cex = CEX, font = 2) * 25.4; HHDR <- max(strheight(c(hdrL, hdrR), units = "inches", cex = CEX, font = 2)) * 25.4 * 1.12
  invisible(dev.off()); unlink(tf)
  right <- cos(mid * pi / 180) >= 0
  is_ref <- grepl("^REF\\.", secs)
  stopifnot(all(right[is_ref]), all(!right[!is_ref]))                     # reference right, readout left
  GAPMM <- 1.1; PAD <- 0.9
  boxes <- function(s) {                                                   # name boxes in mm around the circle centre
    th <- mid * pi / 180; ux <- cos(th); uy <- sin(th); vx <- -uy; vy <- ux
    a0 <- rtop * s + GAPMM; a1 <- a0 + Lmm
    X <- cbind(a0 * ux + Hmm / 2 * vx, a0 * ux - Hmm / 2 * vx, a1 * ux + Hmm / 2 * vx, a1 * ux - Hmm / 2 * vx)
    Y <- cbind(a0 * uy + Hmm / 2 * vy, a0 * uy - Hmm / 2 * vy, a1 * uy + Hmm / 2 * vy, a1 * uy - Hmm / 2 * vy)
    cbind(apply(X, 1, min), apply(Y, 1, min), apply(X, 1, max), apply(Y, 1, max))
  }
  fits <- function(s) {
    B <- boxes(s)
    if (max(abs(c(B[, 1], B[, 3]))) > W / 2 - PAD) return(NULL)
    yt <- max(B[, 4], rtop * s); yb <- min(B[, 2], -rtop * s)
    if (yt - yb > H - 2 * PAD) return(NULL)
    CY <- PAD - yb + (H - 2 * PAD - (yt - yb)) / 2
    Bp <- cbind(B[, 1] + W / 2, B[, 2] + CY, B[, 3] + W / 2, B[, 4] + CY)
    HB <- rbind(c(5.0, H - PAD - HHDR - 0.5, 5.0 + Whdr[1] + 0.7, H), c(W - PAD - Whdr[2] - 0.7, H - PAD - HHDR - 0.5, W, H), c(0, H - 4.8, 5.4, H))     # the two captions with 0.7 mm (sideways) and 0.5 mm (below) of air, and the panel letter
    for (k in seq_len(nrow(HB))) if (any(Bp[, 1] < HB[k, 3] & Bp[, 3] > HB[k, 1] & Bp[, 2] < HB[k, 4] & Bp[, 4] > HB[k, 2])) return(NULL)
    list(CY = CY, B = Bp)
  }
  lo <- 4; hi <- 40
  stopifnot(!is.null(fits(lo)))
  for (it in 1:60) { m <- (lo + hi) / 2; if (is.null(fits(m))) hi <- m else lo <- m }
  s <- lo; fz <- fits(s); CY <- fz$CY
  xl <- c(-W / 2 / s, W / 2 / s); yl <- c(-CY / s, (H - CY) / s)
  draw_e <- function() {
    par(mar = c(0, 0, 0, 0), family = "Arial", xpd = NA, ps = 6)
    circos.clear(); cpar(xl, yl); chord()
    stopifnot(identical(get.all.sector.index(), secs))
    circos.clear()
    th <- mid * pi / 180; ra <- rtop + GAPMM / s
    for (i in seq_along(secs)) {
      if (right[i]) {
        text(ra * cos(th[i]), ra * sin(th[i]), lab_of(secs[i]), srt = ((mid[i] + 180) %% 360) - 180, adj = c(0, 0.5), cex = CEX, col = INK)
      } else {
        text(ra * cos(th[i]), ra * sin(th[i]), lab_of(secs[i]), srt = mid[i] - 180, adj = c(1, 0.5), cex = CEX, col = INK)
      }
    }
    text((5.0 - W / 2) / s, (H - PAD - CY) / s, hdrL, adj = c(0, 1), cex = CEX, font = 2, col = "#404040")
    text((W / 2 - PAD) / s, (H - PAD - CY) / s, hdrR, adj = c(1, 1), cex = CEX, font = 2, col = "#404040")
  }
  worst <- names(sort(recall))[1:3]
  wt(data.table(class = ord, class_name = unname(BLAB[ord]), cells_of_the_reference_class = as.integer(rowSums(cm)), read_as_the_same_class = as.integer(diag(cm)), recall = as.numeric(recall)), "Fig1e_recall_by_class.tsv")
  PROV$e <- prov("panel e")
  save_r_panel(draw_e, "Fig1e", W, H, OUT, pointsize = 6, provenance = PROV$e)
  LOG$e <- list(size_mm = c(W, H), scale_mm_per_unit = s, circle_radius_mm = rtop * s, accuracy = acc, macro_recall = mean(recall), cells = as.integer(sum(cm)), n_links = nrow(df))
})

lg <- file.path(SRC, sprintf("Fig1_log_%s.json", paste(only, collapse = ""))); dir.create(SRC, showWarnings = FALSE, recursive = TRUE); tmp <- paste0(lg, ".tmp", Sys.getpid())
jsonlite::write_json(LOG, tmp, auto_unbox = TRUE, pretty = TRUE, digits = NA, null = "null"); stopifnot(file.rename(tmp, lg))
cat("FIG1 c d e DONE:", paste(names(PROV), collapse = " "), "\n")
if (any(grepl("^failed_", names(LOG)))) { cat("FAILED PANELS:", paste(sub("^failed_", "", grep("^failed_", names(LOG), value = TRUE)), collapse = " "), "\n"); quit(status = 1) }
