#!/usr/bin/env Rscript
# Figure 3, panels a, c, g and h.
#   a  input bin of GRM6 and the responses to its edits in rod bipolar cells, one sector per cell
#   c  scope of the perturbation library: the 367 units from eye segment to major class to unit level
#   g  context increment of the zeroing responses per calibration donor and published bipolar type
#   h  excess displacement beyond same-bin genes after zeroing OTX2 in eight cellular contexts

HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(HERE, "..", "common", "lynkeus_common.R"))
F3 <- rel_path("analyses/perturbation_figure_inputs"); OLD <- rel_path("analyses/figure_inputs/Figure3/base")
SRC <- src_path("Fig3"); dir.create(SRC, showWarnings = FALSE, recursive = TRUE); OUT <- NULL
LET <- c("a", "c", "g", "h"); only <- LET[vapply(LET, want, TRUE)]
SCRIPT <- "fig3/render_fig3_acgh.R"
PW <- list(); PH <- list()
for (k in LET) { s <- panel_size(paste0("Fig3", k)); PW[[k]] <- s[["W"]]; PH[[k]] <- s[["H"]] }
PROV <- list(); LOG <- list()
panel <- function(id, expr) tryCatch(expr, error = function(e) { cat(sprintf("PANEL %s FAILED: %s\n", id, conditionMessage(e))); LOG[[paste0("failed_", id)]] <<- conditionMessage(e) })
prov <- function(fn) list(script = SCRIPT, panel = fn)
wt <- function(d, n) { tmp <- file.path(SRC, paste0(".", n, ".tmp")); fwrite(d, tmp, sep = "\t", na = "NA"); stopifnot(file.rename(tmp, file.path(SRC, n))) }
mns <- function(s) gsub("-", "−", s, fixed = TRUE)
lwp <- function(pt) pt / (0.75 * .pt)                                       # ggplot linewidth of a line that is pt points wide
dia <- function(s) 2 * sqrt(s / pi) / 72 * 25.4                             # diameter in mm of a matplotlib scatter marker of area s (points^2)
txt_w_mm <- function(s, pt, italic = FALSE, bold = FALSE) systemfonts::string_width(s, family = "Arial", italic = italic, weight = if (bold) "bold" else "normal", size = pt, res = 72) / 72 * 25.4
pyv <- fromJSON(file.path(OLD, "data/fig3_py_values.json"))
SCORE <- eye_ramp("ramp_score"); EXPR <- eye_ramp("ramp_expression"); DIV <- eye_ramp("ramp_diverging")
OPC <- c(zero = SCORE[5], minus2 = SCORE[3], plus2 = EXPR[4])
NSG <- unname(eye_col("direction", "ns")); GREY <- "#4D4D4D"; AXC <- "#333333"
B19 <- eye_set("broad19"); B19L <- eye_labels("broad19")

# ======================================================================================================================= a
if ("a" %in% only) panel("a", {
  suppressPackageStartupMessages(library(circlize))
  W <- PW[["a"]]; H <- PH[["a"]]
  ex <- fread(file.path(F3, "f3ab.tsv")); rb <- fread(file.path(F3, "f3b.tsv"))
  stopifnot(setequal(ex$op, c("zero", "minus2", "plus2")), all(ex$type_id == "BC::RB"))
  w <- dcast(ex, global_row + donor_id + baseline_bin ~ op, value.var = "edited_bin")
  stopifnot(nrow(w) == 76, uniqueN(ex$global_row) == 76, !anyNA(w[, .(zero, minus2, plus2)]), all(w$zero == 0), all(w$minus2 == w$baseline_bin - 2),
            all(w$plus2 == pmin(50, w$baseline_bin + 2)))
  setorder(w, -baseline_bin, donor_id, global_row); w[, i := seq_len(.N)]
  nd <- uniqueN(w$donor_id); n_cap <- w[plus2 - baseline_bin < 2, .N]; n <- nrow(w)
  stopifnot(n == pyv$a$n_cells, nd == pyv$a$n_donors, n_cap == pyv$a$n_plus2_capped_at_50, identical(as.integer(range(w$baseline_bin)), as.integer(pyv$a$baseline_bin_range)))
  stopifnot(nrow(rb) == 228, setequal(rb$op, c("zero", "minus2", "plus2")), setequal(rb$global_row, w$global_row), all(rb[, .N, by = op]$N == 76),
            !anyNA(rb$identity_v2_within_axis), all(rb$displacement_v2 > 0), !anyDuplicated(rb[, .(global_row, op)]))
  idw <- dcast(rb, global_row ~ op, value.var = "identity_v2_within_axis"); dsw <- dcast(rb, global_row ~ op, value.var = "displacement_v2")
  w <- merge(w, idw[, .(global_row, id_zero = zero * 1e4, id_minus2 = minus2 * 1e4, id_plus2 = plus2 * 1e4)], by = "global_row")
  w <- merge(w, dsw[, .(global_row, ds_zero = zero * 1e3, ds_minus2 = minus2 * 1e3, ds_plus2 = plus2 * 1e3)], by = "global_row")
  setorder(w, i); stopifnot(nrow(w) == n, identical(w$i, seq_len(n)))
  sym_t <- function(x) ifelse(abs(x) <= 10, .6 * x / 10, sign(x) * (.6 + log10(abs(x) / 10)))     # the symlog of panels b and d (x in units of 10^-4: linear within +-10)
  IDV <- c(w$id_zero, w$id_minus2, w$id_plus2); DSV <- c(w$ds_zero, w$ds_minus2, w$ds_plus2)
  IDMAX <- 50; DL <- c(2, 30); stopifnot(max(abs(IDV)) <= IDMAX, min(DSV) >= DL[1], max(DSV) <= DL[2])       # the limits of the two colour scales hold every value
  hexf <- function(m) grDevices::rgb(m[, 1], m[, 2], m[, 3], maxColorValue = 255)
  divf <- grDevices::colorRamp(DIV, space = "Lab"); scf <- grDevices::colorRamp(SCORE[2:5], space = "Lab")
  idcol <- function(v) hexf(divf((sym_t(v) / sym_t(IDMAX) + 1) / 2))
  dscol <- function(v) hexf(scf((log10(v) - log10(DL[1])) / (log10(DL[2]) - log10(DL[1]))))
  R <- 30.0; CANX <- (W / 2) / R; CANY <- (H / 2) / R; CX <- 5 / 6; AXC <- "#333333"; YB <- c(min(w$minus2) - 2.5, 51.2)
  XOFF <- -0.09; YOFF <- 0.045                                                # the ring stands slightly right of and below the middle: the open quarter and the key above it need the room
  FCT <- factor(w$i, levels = w$i)
  draw_a <- function() {
    par(mar = c(0, 0, 0, 0), family = "Arial", ps = 6, xpd = NA)
    circos.clear()
    circos.par(start.degree = 90, clock.wise = TRUE, gap.after = c(rep(0, n - 1), 90), cell.padding = c(0, 0, 0, 0), track.margin = c(0.006, 0.006),
               canvas.xlim = c(-CANX, CANX) + XOFF, canvas.ylim = c(-CANY, CANY) + YOFF, points.overflow.warning = FALSE)
    circos.initialize(factors = FCT, xlim = c(0, 1))
    circos.track(factors = FCT, ylim = YB, track.height = 0.28, bg.border = NA, panel.fun = function(x, y) {
      r <- w[CELL_META$sector.numeric.index]
      for (g in c(35, 40, 45, 50)) circos.lines(c(0, 1), c(g, g), col = "#E5E7EB", lwd = 0.5)
      circos.lines(c(0.5, 0.5), c(YB[1], r$minus2), col = "#B8BEC7", lwd = 0.6)                                      # stem from the foot of the track, as the point-and-line track of the reference
      circos.lines(c(0.5, 0.5), c(r$minus2, r$baseline_bin), col = OPC[["minus2"]], lwd = 0.9)
      if (r$plus2 > r$baseline_bin) circos.lines(c(0.5, 0.5), c(r$baseline_bin, r$plus2), col = OPC[["plus2"]], lwd = 0.9)
      circos.points(0.5, r$minus2, pch = 16, cex = 0.46, col = OPC[["minus2"]]); circos.points(0.5, r$plus2, pch = 16, cex = 0.46, col = OPC[["plus2"]])
      circos.points(0.5, r$baseline_bin, pch = 16, cex = 0.46, col = "#111111")
    })
    tile <- function(v, colf, top = 0.006) circos.track(factors = FCT, ylim = c(0, 1), track.height = 0.060, bg.border = NA, track.margin = c(0.006, top), panel.fun = function(x, y) {
      cc <- colf(v[CELL_META$sector.numeric.index]); circos.rect(0, 0, 1, 1, col = cc, border = cc, lwd = 0.4) })
    tile(w$id_zero, idcol, top = 0.018); tile(w$id_minus2, idcol); tile(w$id_plus2, idcol)
    tile(w$ds_zero, dscol, top = 0.030); tile(w$ds_minus2, dscol); tile(w$ds_plus2, dscol)
    S1 <- as.character(w$i[1])
    rt <- vapply(1:7, function(t) get.cell.meta.data("cell.top.radius", sector.index = S1, track.index = t), 0)
    rbm <- vapply(1:7, function(t) get.cell.meta.data("cell.bottom.radius", sector.index = S1, track.index = t), 0)
    circos.clear()
    rm <- (rt + rbm) / 2; rbin <- function(v) rbm[1] + (v - YB[1]) / diff(YB) * (rt[1] - rbm[1])
    # value axis of the outer track at the first sector (12 o'clock): line, ticks and numbers left of it
    segments(-0.018, rbin(35), -0.018, rbin(50), col = AXC, lwd = 0.6); segments(-0.018, rbin(c(35, 40, 45, 50)), -0.042, rbin(c(35, 40, 45, 50)), col = AXC, lwd = 0.6)
    text(-0.055, rbin(c(35, 40, 45, 50)), c("35", "40", "45", "50"), adj = c(1, 0.5), cex = CX, col = "#222222")
    wg <- strwidth("GRM6", cex = CX, font = 3); wb <- strwidth(" input bin", cex = CX)
    text(-0.175 - wb, rm[1], "GRM6", adj = c(1, 0.5), cex = CX, font = 3, col = "#111111"); text(-0.175, rm[1], " input bin", adj = c(1, 0.5), cex = CX, col = "#111111")
    # key of the outer track, above its name
    ky <- rt[1] + 0.075; kl <- c("before the edit", "+2 bins", "−2 bins"); kc <- c("#111111", OPC[["plus2"]], OPC[["minus2"]])
    kw <- strwidth(kl, cex = CX); x0 <- -0.02 - sum(kw) - 3 * 0.06 - 2 * 0.05; xs <- x0 + c(0, cumsum(kw[-3] + 0.06 + 0.05))
    points(xs + 0.02, rep(ky, 3), pch = 16, cex = 0.6, col = kc); text(xs + 0.06, rep(ky, 3), kl, adj = c(0, 0.5), cex = CX, col = "#222222")
    # names of the six tile tracks and the two colour keys in the open quarter
    text(-0.045, rm[2:7], rep(c("zero", "−2 bins", "+2 bins"), 2), adj = c(1, 0.5), cex = CX, col = "#222222")
    bar <- function(t3, title, cols, at, labs) {            # title beside the first tile row, bar beside the second, numbers beside the third
      xr <- -0.34; xl <- -1.02; nb <- length(cols); xx <- seq(xl, xr, length.out = nb + 1)
      text(xr, rm[t3[1]], title, adj = c(1, 0.5), cex = CX, col = "#111111")
      rect(xx[-(nb + 1)], rm[t3[2]] - 0.022, xx[-1], rm[t3[2]] + 0.022, col = cols, border = cols, lwd = 0.5)
      rect(xl, rm[t3[2]] - 0.022, xr, rm[t3[2]] + 0.022, col = NA, border = "#475569", lwd = 0.5)
      xa <- xl + at * (xr - xl); segments(xa, rm[t3[2]] - 0.022, xa, rm[t3[2]] - 0.036, col = "#475569", lwd = 0.5); text(xa, rm[t3[3]] - 0.004, labs, cex = CX, col = "#222222")
    }
    tk <- c(-40, -10, 0, 10, 40)
    bar(2:4, "Identity readout (×10⁻⁴)", hexf(divf(seq(0, 1, length.out = 64))), (sym_t(tk) / sym_t(IDMAX) + 1) / 2, c("−40", "−10", "0", "10", "40"))
    dk <- c(2, 5, 10, 20)
    bar(5:7, "Overall displacement (×10⁻³)", hexf(scf(seq(0, 1, length.out = 64))), (log10(dk) - log10(DL[1])) / (log10(DL[2]) - log10(DL[1])), c("2", "5", "10", "20"))
    text(0, 0.045, sprintf("%d RB cells", n), cex = CX, col = "#111111"); text(0, -0.045, sprintf("%d donors", nd), cex = CX, col = "#111111")
    text(-0.34, 0.165, "Cells clockwise,", adj = c(1, 0.5), cex = CX, col = "#555555"); text(-0.34, 0.085, "ordered by input bin", adj = c(1, 0.5), cex = CX, col = "#555555")
  }
  wt(w[, .(column = i, global_row, donor_id, baseline_bin, plus2, minus2, zero, identity_zero_x1e4 = id_zero, identity_minus2_x1e4 = id_minus2, identity_plus2_x1e4 = id_plus2,
           displacement_zero_x1e3 = ds_zero, displacement_minus2_x1e3 = ds_minus2, displacement_plus2_x1e3 = ds_plus2)], "Fig3a_cells_drawn.tsv")
  PROV$a <- prov("panel a")
  save_r_panel(draw_a, "Fig3a", W, H, OUT, pointsize = 6, legend_boxes_mm = list(), provenance = PROV$a)
  LOG$a <- list(n_cells = n, n_donors = nd, n_capped = n_cap, identity_scale = c(-IDMAX, IDMAX), displacement_scale = DL)
})

if ("c" %in% only) panel("c", {
  suppressPackageStartupMessages({ library(ggsankeyfier); library(ggnewscale) })
  W <- PW[["c"]]; H <- PH[["c"]]
  uu <- fread(file.path(F3, "f3f.tsv"))[readout == "zero_disp_excess"]; rs <- fread(file.path(F3, "f3c.tsv"))
  stopifnot(nrow(uu) == 367, !anyDuplicated(uu$unit_id), setequal(uu$layer, c("broad", "fine", "subgroup")), all(uu$broad_name %in% names(B19)), all(uu$segment %in% c("posterior", "anterior")),
            nrow(rs) == 126, setequal(rs$unit_id, uu[layer == "fine"]$unit_id), nrow(rs) == pyv$c$n_fine_types, min(rs$n_encoded_genes) == pyv$c$encoded_genes_min, max(rs$n_encoded_genes) == pyv$c$encoded_genes_max)
  ORDER <- names(B19); SEG <- c(posterior = "Retina", anterior = "Anterior segment"); LEV <- c(broad = "Major classes", fine = "Published fine types", subgroup = "Reproducible subgroups")
  N <- uu[, .(n = .N), by = .(segment, cls = broad_name, layer)]
  N[, `:=`(segment = factor(segment, names(SEG)), cls = factor(cls, ORDER), layer = factor(layer, names(LEV)))]; setorder(N, segment, cls, layer)
  CL <- N[, .(n = sum(n), seg = as.character(segment[1])), by = .(cls = as.character(cls))]; SG <- N[, .(n = sum(n), classes = uniqueN(cls)), by = .(seg = as.character(segment))]; LV <- N[, .(n = sum(n)), by = .(layer = as.character(layer))]
  stopifnot(nrow(CL) == 19, sum(CL$n) == 367, identical(CL$seg, rep(c("posterior", "anterior"), c(10, 9))), identical(SG$classes, c(10L, 9L)), identical(LV$n, c(19L, 126L, 222L)), all(N[layer == "broad"]$n == 1),
            sum(CL[seg == "posterior"]$n) == SG$n[1], sum(N[layer == "fine" & segment == "posterior"]$n) == pyv$c$n_posterior, sum(N[layer == "fine" & segment == "anterior"]$n) == pyv$c$n_anterior)
  # names of the nodes as they are written (a node is known to ggsankeyfier by its name)
  seg_lab <- stats::setNames(sprintf("%s\n%d units", c("Retina", "Anterior segment"), SG$n), SG$seg)
  cls_lab <- stats::setNames(sprintf("%s %d", unname(B19L[CL$cls]), CL$n), CL$cls)
  lev_lab <- stats::setNames(c(sprintf("Major\nclasses\n%d", LV$n[1]), sprintf("Published\nfine types\n%d", LV$n[2]), sprintf("Reproducible\nsubgroups\n%d", LV$n[3])), LV$layer)
  SEGC <- c(posterior = "#475569", anterior = "#94A3B8"); LEVC <- c(broad = unname(EXPR[5]), fine = unname(SCORE[2]), subgroup = unname(EXPR[3]))
  NODEC <- c(stats::setNames(SEGC, seg_lab[names(SEGC)]), stats::setNames(unname(B19[CL$cls]), cls_lab), stats::setNames(LEVC, lev_lab[names(LEVC)]))
  STG <- c("Eye segment", "Major class", "Level of the unit")
  NR <- N[.N:1]                                                                  # ggsankeyfier stacks the nodes of a stage from the bottom in the order of the table: the table is given in reverse, so that the retina, the rods and the major classes stand at the top
  w1 <- NR[, .(n = sum(n)), by = .(segment, cls)]; w1 <- data.frame(s1 = seg_lab[as.character(w1$segment)], s2 = cls_lab[as.character(w1$cls)], n = w1$n, stringsAsFactors = FALSE); names(w1)[1:2] <- STG[1:2]
  w2 <- data.frame(s2 = cls_lab[as.character(NR$cls)], s3 = lev_lab[as.character(NR$layer)], n = NR$n, stringsAsFactors = FALSE); names(w2)[1:2] <- STG[2:3]
  d1 <- ggsankeyfier::pivot_stages_longer(w1, stages_from = STG[1:2], values_from = "n"); d2 <- ggsankeyfier::pivot_stages_longer(w2, stages_from = STG[2:3], values_from = "n")
  d1$stage <- factor(as.character(d1$stage), levels = STG); d2$stage <- factor(as.character(d2$stage), levels = STG)
  cat("ggsankeyfier", as.character(utils::packageVersion("ggsankeyfier")), "| columns of the long table:", paste(names(d1), collapse = ", "), "| rows", nrow(d1), nrow(d2), "\n")
  TINT <- 0.58                                                                 # the bands: the colours of their two nodes, mixed with white
  grad <- function(d) lapply(seq_len(nrow(d)), function(i) { e <- d[d$edge_id == d$edge_id[i], ]; a <- as.character(e$node[e$connector == "from"]); b <- as.character(e$node[e$connector == "to"])
    grid::linearGradient(colours = c(blend_hex(NODEC[[a]], TINT), blend_hex(NODEC[[b]], TINT)), stops = c(0, 1), x1 = 0, y1 = 0.5, x2 = 1, y2 = 0.5, group = FALSE) })
  pat1 <- grad(d1); pat2 <- grad(d2)
  VS <- 14                                                                     # space between two nodes of a stage, in units: the smallest two classes (5 and 6 units) keep a line of text each
  WB <- 1.6; PWD <- W - 1.4; LANE <- 0.7 + max(text_w(cls_lab, 5)) + 0.7; LW3 <- 0.7 + max(text_w(unlist(strsplit(lev_lab, "\n", fixed = TRUE)), 5)) + 0.3
  X1 <- 4.1 + WB / 2; X3 <- PWD - LW3 - WB / 2; FL <- (X3 - WB / 2) - (X1 + WB / 2) - WB - LANE; stopifnot(FL > 24)                   # FL: length of the two runs of bands together
  X2 <- X1 + WB / 2 + 0.53 * FL + WB / 2; X2B <- X2 + LANE
  d1$xp <- ifelse(d1$stage == STG[1], X1, X2); d2$xp <- ifelse(d2$stage == STG[2], X2B, X3)
  d2$nf <- ifelse(d2$stage == STG[3], unname(NODEC[as.character(d2$node)]), NA_character_); d2$nl <- ifelse(d2$stage == STG[3], "#1F2937", NA_character_)       # the unseen column: no fill, no outline
  pos <- ggsankeyfier::position_sankey(width = WB, order = "as_is", v_space = VS, align = "center")
  base_c <- function(extra = NULL) ggplot(d1, aes(x = xp, y = n, group = node, edge_id = edge_id, connector = connector)) +
    ggsankeyfier::geom_sankeyedge(aes(fill = pat1), position = pos) + ggnewscale::new_scale_fill() +
    ggsankeyfier::geom_sankeyedge(data = d2, aes(fill = pat2), position = pos) + ggnewscale::new_scale_fill() +
    extra +
    ggsankeyfier::geom_sankeynode(aes(fill = node), position = pos, colour = "#1F2937", linewidth = 0.2) + scale_fill_manual(values = NODEC, guide = "none") + ggnewscale::new_scale_fill() +
    ggsankeyfier::geom_sankeynode(data = d2, aes(fill = nf, colour = nl), position = pos, linewidth = 0.2) + scale_fill_identity(na.value = NA) + scale_colour_identity(na.value = NA)
  # the places of the nodes, as ggsankeyfier computes them
  b0 <- ggplot_build(base_c()); il <- which(vapply(b0$plot$layers, function(l) inherits(l$geom, "GeomSankeynode"), TRUE)); stopifnot(length(il) == 2)
  n1 <- as.data.table(b0$data[[il[1]]]); n2 <- as.data.table(b0$data[[il[2]]])
  if (!all(c("xmin", "xmax", "ymin", "ymax") %in% names(n1))) stop("columns of the node layer: ", paste(names(n1), collapse = ", "))
  box <- function(d, at_x) { q <- unique(d[abs((xmin + xmax) / 2 - at_x) < 1e-6, .(xmin, xmax, ymin, ymax)]); q[order(-ymax)] }           # the nodes of one column, from the top (at_x: not a column name of the table)
  bs <- box(n1, X1); bc <- box(n1, X2); bo <- box(n2, X2B); bl <- box(n2, X3)
  stopifnot(nrow(bs) == 2, nrow(bc) == 19, nrow(bo) == 19, nrow(bl) == 3, max(abs((bc$ymax - bc$ymin) - CL$n)) < 1e-6, max(abs(bc$ymin - bo$ymin)) < 1e-6, max(abs(bc$ymax - bo$ymax)) < 1e-6,
            max(abs((bs$ymax - bs$ymin) - SG$n)) < 1e-6, max(abs((bl$ymax - bl$ymin) - LV$n)) < 1e-6, max(abs(bc$xmax - (X2 + WB / 2))) < 1e-6, max(abs(bo$xmax - (X2B + WB / 2))) < 1e-6)
  LTINT <- 0.14                                                                # the strip of a class: its colour, this share mixed with white
  UMM <- (H - 3.2 - 3.6 - 3.0) / (diff(range(c(bc$ymin, bc$ymax))) * 1.02); SEGFIT <- (bs$ymax - bs$ymin) * UMM >= vapply(strsplit(unname(seg_lab[SG$seg]), "\n", fixed = TRUE), function(z) max(text_w(z, 5)), 0) + 0.6
  lanes <- data.frame(xmin = bc$xmax, xmax = bo$xmax, ymin = bc$ymin, ymax = bc$ymax, f = blend_hex(unname(B19[CL$cls]), LTINT))
  TW <- text_w(STG, 5.2); TXT <- c(4.4 + TW[1] / 2, (X2 - WB / 2 + X2B + WB / 2) / 2, PWD - TW[3] / 2)                                # the names of the three stages: beside the panel letter, over the classes, and ending at the right edge
  pc <- base_c(geom_rect(data = lanes, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax), inherit.aes = FALSE, fill = lanes$f, colour = NA)) +
    annotate("text", x = bs$xmin - 0.5, y = ifelse(SEGFIT, (bs$ymin + bs$ymax) / 2, bs$ymax), label = unname(seg_lab[SG$seg]), angle = 90, vjust = 0, hjust = ifelse(SEGFIT, 0.5, 1), lineheight = 0.9, family = "Arial", size = 5 / .pt, colour = INK) +      # a name longer than its node begins at the top of the node and runs down beside the white under it
    annotate("text", x = bc$xmax + 0.7, y = (bc$ymin + bc$ymax) / 2, label = unname(cls_lab[CL$cls]), hjust = 0, vjust = 0.5, family = "Arial", size = 5 / .pt, colour = INK) +
    annotate("text", x = bl$xmax + 0.7, y = (bl$ymin + bl$ymax) / 2, label = unname(lev_lab[LV$layer]), hjust = 0, vjust = 0.5, lineheight = 0.9, family = "Arial", size = 5 / .pt, colour = INK) +
    scale_x_continuous(limits = c(0, PWD), expand = c(0, 0), breaks = TXT, labels = STG, position = "top") + scale_y_continuous(expand = expansion(mult = c(0.01, 0.01))) +
    coord_cartesian(clip = "off") + theme_void(base_family = "Arial") +
    theme(axis.text.x.top = element_text(size = 5.2, colour = "#111111", family = "Arial", margin = margin(b = 0.8, unit = "mm")), legend.position = "none",
          plot.background = element_rect(fill = "#FFFFFF", colour = NA), plot.margin = margin(3.2, 0.6, 3.6, 0.8, "mm"))
  GR <- sprintf("%s–%s genes zeroed per fine type", format(min(rs$n_encoded_genes), big.mark = ","), format(max(rs$n_encoded_genes), big.mark = ","))
  draw_c <- function() { print(pc, newpage = TRUE); grid::grid.text(GR, x = unit(W - 0.8, "mm"), y = unit(1.7, "mm"), just = c("right", "centre"), gp = grid::gpar(fontsize = 5, fontfamily = "Arial", col = "#475569")) }
  wt(N[, .(segment = as.character(segment), class = as.character(cls), level = as.character(layer), units = n)], "Fig3c_units_by_class_and_level.tsv")
  wt(rbind(data.table(stage = STG[1], node = SG$seg, name_drawn = gsub("\n", " ", seg_lab[SG$seg]), units = SG$n, colour = unname(SEGC[SG$seg])),
           data.table(stage = STG[2], node = CL$cls, name_drawn = unname(cls_lab[CL$cls]), units = CL$n, colour = unname(B19[CL$cls])),
           data.table(stage = STG[3], node = LV$layer, name_drawn = gsub("\n", " ", lev_lab[LV$layer]), units = LV$n, colour = unname(LEVC[LV$layer]))), "Fig3c_nodes.tsv")
  PROV$c <- prov("panel c")
  save_r_panel(draw_c, "Fig3c", W, H, OUT, legend_boxes_mm = list(), provenance = PROV$c)
  LOG$c <- list(n_units = sum(LV$n), per_level = stats::setNames(as.list(LV$n), LV$layer), per_class = stats::setNames(as.list(CL$n), CL$cls), node_space_units = VS, ggsankeyfier = as.character(utils::packageVersion("ggsankeyfier")))
})

if ("g" %in% only) panel("g", {
  suppressPackageStartupMessages({ library(ComplexHeatmap); library(circlize) })
  W <- PW[["g"]]; H <- PH[["g"]]
  d0 <- fread(file.path(F3, "f3g.tsv")); d <- d0[scope == "within_BC" & is.finite(delta_rho)]
  TC <- eye_set("bc_type")
  stopifnot(!anyDuplicated(d[, .(short_name, cal_donor_code)]), all(d$short_name %in% names(TC)))
  tm <- d[, .(m = mean(delta_rho)), by = short_name][order(-m)]; dm <- d[, .(m = mean(delta_rho)), by = cal_donor_code][order(-m)]
  M <- matrix(NA_real_, nrow(dm), nrow(tm), dimnames = list(as.character(dm$cal_donor_code), tm$short_name))
  M[cbind(match(d$cal_donor_code, dm$cal_donor_code), match(d$short_name, tm$short_name))] <- d$delta_rho
  v <- ceiling(max(abs(M), na.rm = TRUE) * 10) / 10
  stopifnot(ncol(M) == pyv$g$n_types, nrow(M) == pyv$g$n_donors, sum(is.na(M)) == pyv$g$n_missing, abs(v - pyv$g$vmax) < 1e-9, identical(as.integer(dm$cal_donor_code), as.integer(pyv$g$donor_codes_in_row_order)),
            sum(M > 0, na.rm = TRUE) == pyv$g$n_positive, sum(M < 0, na.rm = TRUE) == pyv$g$n_negative, abs(mean(M, na.rm = TRUE) - pyv$g$grand_mean) < 1e-4)
  rownames(M) <- seq_len(nrow(M))
  up <- function(x) ceiling(x * 10) / 10; dn <- function(x) min(0, floor(x * 10) / 10)
  gp5 <- gpar(fontsize = 5.0, fontfamily = "Arial", col = "#222222")
  ta <- HeatmapAnnotation(tm = anno_barplot(tm$m, gp = gpar(fill = unname(TC[tm$short_name]), col = NA), bar_width = 0.75, border = FALSE, ylim = c(dn(min(tm$m)), up(max(tm$m))), height = unit(6.2, "mm"),
                                            axis_param = list(side = "left", at = c(0, up(max(tm$m))), labels = c("0", sprintf("%g", up(max(tm$m)))), gp = gp5)),
                          show_annotation_name = FALSE, gap = unit(0.8, "mm"))
  ra <- rowAnnotation(dm = anno_barplot(dm$m, gp = gpar(fill = unname(eye_col("broad19", "BC")), col = NA), bar_width = 0.75, border = FALSE, ylim = c(dn(min(dm$m)), up(max(dm$m))), width = unit(6.2, "mm"),
                                        axis_param = list(side = "bottom", at = c(0, up(max(dm$m))), labels = c("0", sprintf("%g", up(max(dm$m)))), labels_rot = 0, gp = gp5)),
                      show_annotation_name = FALSE, gap = unit(0.8, "mm"))
  ht <- Heatmap(M, name = "drho", col = colorRamp2(seq(-v, v, length.out = length(DIV)), DIV), na_col = "#F0F0F0", cluster_rows = FALSE, cluster_columns = FALSE, use_raster = FALSE, border = FALSE,
                top_annotation = ta, right_annotation = ra, row_names_side = "left", row_names_gp = gp5, row_title = "Calibration donor", row_title_side = "left",
                row_title_gp = gpar(fontsize = 5.4, fontfamily = "Arial", col = "#111111"),
                column_names_side = "bottom", column_names_rot = 90, column_names_gp = gpar(fontsize = 5.0, fontfamily = "Arial", col = unname(TC[colnames(M)])),
                heatmap_legend_param = list(title = "Δρ", at = c(-v, 0, v), labels = c(mns(sprintf("%g", -v)), "0", sprintf("%g", v)), legend_height = unit(14, "mm"), grid_width = unit(1.3, "mm"),
                                            title_gp = gpar(fontsize = 5.2, fontfamily = "Arial", fontface = "plain"), labels_gp = gp5, border = NA))
  draw_g <- function() {
    draw(ht, heatmap_legend_side = "right", padding = unit(c(0.6, 0.6, 5.4, 0.6), "mm"))
    decorate_annotation("tm", grid.text("Type mean", x = unit(0.5, "npc"), y = unit(1, "npc") + unit(1.5, "mm"), just = c("centre", "centre"), gp = gpar(fontsize = 5.0, fontfamily = "Arial", col = GREY)))
    decorate_annotation("dm", grid.text("Donor\nmean", x = unit(0.5, "npc"), y = unit(1, "npc") + unit(4.4, "mm"), just = c("centre", "centre"), gp = gpar(fontsize = 5.0, fontfamily = "Arial", col = GREY, lineheight = 0.95)))
  }
  L <- as.data.table(as.table(M)); setnames(L, c("calibration_donor", "bc_type", "delta_rho"))
  L[, calibration_donor_code := dm$cal_donor_code[as.integer(as.character(calibration_donor))]]
  wt(L[, .(calibration_donor, calibration_donor_code, bc_type, delta_rho)], "Fig3g_matrix.tsv")
  PROV$g <- prov("panel g")
  save_r_panel(draw_g, "Fig3g", W, H, OUT, legend_boxes_mm = list(), provenance = PROV$g)
  LOG$g <- list(types = tm$short_name, vmax = v, donor_codes = dm$cal_donor_code)
})

if ("h" %in% only) panel("h", {
  suppressPackageStartupMessages({ library(ggtext); library(ggbeeswarm) })
  W <- PW[["h"]]; H <- PH[["h"]]
  s <- fread(file.path(F3, "f3h.tsv")); dl <- fread(file.path(F3, "f3h_donor_level.tsv"))
  CTX <- data.table(context = c("BC::BB", "BC::RB", "Rod::Rod", "Cone", "Cone::ML_Cone", "Cone::S_Cone", "RPE::RPE", "MG"), lab = c("BB", "RB", "Rod", "All cones", "L/M cone", "S cone", "RPE", "MG"),
                    mc = c("BC", "BC", "Rod", "Cone", "Cone", "Cone", "RPE", "MG"))
  stopifnot(setequal(CTX$context, s$context), setequal(CTX$context, dl$context))
  n <- nrow(CTX); CTX[, col := unname(B19[mc])]
  CTX <- merge(CTX, s[, .(context, n_donors, n_cells, mean = excess_disp_donor_mean * 1e3, ci_low = ci_low * 1e3, ci_high = ci_high * 1e3, fpos = fraction_donors_positive, flag)], by = "context")
  CTX[, few := !is.na(flag) & nzchar(trimws(flag))]
  dl <- merge(dl[, .(context, donor_id, v = excess_disp * 1e3)], CTX[, .(context, lab)], by = "context")
  Q <- dl[, { b <- grDevices::boxplot.stats(v)$stats; .(nd = .N, lo = b[1], q1 = b[2], q2 = b[3], q3 = b[4], hi = b[5]) }, by = context]
  CTX <- merge(CTX, Q, by = "context"); stopifnot(all(CTX$nd == CTX$n_donors), identical(CTX[few == TRUE]$lab, "MG"))
  for (k in seq_len(n)) { o <- pyv$h[[CTX$lab[k]]]; stopifnot(o$n_donors == CTX$nd[k], abs(o$excess_mean_x1e3 - CTX$mean[k]) < 6e-4, abs(o$donor_median_x1e3 - stats::median(dl[context == CTX$context[k]]$v)) < 6e-4,
                                                               abs(o$fraction_donors_positive - CTX$fpos[k]) < 6e-4) }
  CTX[, med := vapply(context, function(cc) stats::median(dl[context == cc]$v), 0)]
  lev <- CTX[order(med)]$lab; dl[, lab := factor(lab, lev)]; CTX[, lab := factor(lab, lev)]; setorder(CTX, lab)
  XL <- c(floor(min(dl$v)) - 0.3, ceiling(max(dl$v)) + 0.3)
  darker <- function(hex, f = 0.78) { v <- grDevices::col2rgb(hex) * f / 255; grDevices::rgb(v[1, ], v[2, ], v[3, ]) }
  fl <- stats::setNames(blend_hex(CTX$col, 0.30), as.character(CTX$lab)); pc <- stats::setNames(darker(CTX$col), as.character(CTX$lab))
  CW <- c(pos = txt_w_mm("> 0 (%)", 5.2)); RM <- 1.8 + CW[["pos"]] + 0.6; CTX[, ylab := sprintf("%s (%d)", as.character(lab), nd)]            # the number of donors follows the row name, as "(n)" in panels 4d and 6g
  base_h <- ggplot(dl, aes(x = v, y = lab)) +
    geom_vline(xintercept = 0, colour = "#999999", linewidth = lwp(0.4), linetype = "22") +
    geom_boxplot(aes(fill = lab), outlier.shape = NA, linewidth = 0.3, width = 0.7, colour = "#444444") +
    ggbeeswarm::geom_quasirandom(aes(colour = lab), orientation = "y", width = 0.3, size = 0.55, stroke = 0) +
    geom_point(data = CTX, aes(x = mean, y = lab), shape = 23, fill = "#FFFFFF", colour = "#111111", size = 1.25, stroke = 0.4) +
    scale_fill_manual(values = fl, guide = "none") + scale_colour_manual(values = pc, guide = "none") +
    scale_x_continuous(breaks = seq(0, 16, 4), expand = c(0, 0)) + scale_y_discrete(labels = stats::setNames(CTX$ylab, as.character(CTX$lab)), expand = expansion(add = 0.65)) +
    labs(x = "*OTX2* excess displacement<br>after zeroing (×10⁻³)", y = NULL) +
    coord_cartesian(xlim = XL, clip = "off") +
    theme_eye() + theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(), axis.text.y = element_text(size = 5.4, colour = CTX$col), axis.text.x = element_text(size = 5.2),
                        axis.title.x = ggtext::element_markdown(size = 5.4, lineheight = 1.05, hjust = 0.5), plot.margin = margin(3.0 + 2.6, RM, 0.6, 0.8, "mm"))
  pm <- facet_mm(base_h, W, H); ux <- diff(XL) / pm[1]
  xc2 <- XL[2] + (1.8 + CW[["pos"]] / 2) * ux; hy <- n + 0.65 + 1.8 * (n + 0.3) / pm[2]
  ph <- base_h +
    annotate("text", x = xc2, y = seq_len(n), label = sprintf("%.0f", CTX$fpos * 100), hjust = 0.5, vjust = 0.5, family = "Arial", size = 5.0 / .pt, colour = "#111111") +
    annotate("text", x = xc2, y = hy, label = "> 0 (%)", hjust = 0.5, vjust = 0.5, family = "Arial", size = 5.0 / .pt, colour = "#111111") +
    annotate("text", x = XL[1] - 1.0 * ux, y = hy, label = "(n), donors", hjust = 1, vjust = 0.5, family = "Arial", size = 5.0 / .pt, colour = "#555555")
  wt(dl[, .(context, label = as.character(lab), donor_id, excess_displacement_x1e3 = v)], "Fig3h_donor_values.tsv")
  wt(CTX[, .(context, label = as.character(lab), row_from_bottom = as.integer(lab), donors = nd, cells = n_cells, mean_x1e3 = mean, ci_low_x1e3 = ci_low, ci_high_x1e3 = ci_high,
             whisker_low_x1e3 = lo, q1_x1e3 = q1, median_x1e3 = q2, q3_x1e3 = q3, whisker_high_x1e3 = hi, fraction_donors_positive = fpos, few_cells = few)], "Fig3h_contexts.tsv")
  PROV$h <- prov("panel h")
  save_r_panel(ph, "Fig3h", W, H, OUT, legend_boxes_mm = list(), provenance = PROV$h)
  LOG$h <- list(contexts = as.character(CTX$lab), xlim = XL)
})

cat("FIG3 a c g h DONE:", paste(names(PROV), collapse = " "), "\n")
if (any(grepl("^failed_", names(LOG)))) { cat("FAILED PANELS:", paste(sub("^failed_", "", grep("^failed_", names(LOG), value = TRUE)), collapse = " "), "\n"); quit(status = 1) }
