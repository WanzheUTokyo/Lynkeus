#!/usr/bin/env Rscript
# Figure 4, panels c, f and g.
#   c  relative composition of cells scored high in the three states, in the four fibroblast types of the outflow pathway
#   f  change of the three readouts per bin of input for 38 genes of the outflow pathway or of glaucoma
#   g  dose-response curves of six representative genes

HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(HERE, "..", "common", "lynkeus_common.R"))
D <- rel_path("analyses/figure_inputs/Figure4/base/data")
SRC <- src_path("Fig4"); dir.create(SRC, showWarnings = FALSE, recursive = TRUE); OUT <- NULL
SCRIPT <- "fig4/render_fig4_cfg.R"
prov <- function(fn) list(script = SCRIPT, panel = fn)
only <- c("c", "f", "g")[vapply(c("c", "f", "g"), want, TRUE)]
C_W <- panel_size("Fig4c")[["W"]]; C_H <- panel_size("Fig4c")[["H"]]
F_W <- panel_size("Fig4f")[["W"]]; F_H <- panel_size("Fig4f")[["H"]]
G_W <- panel_size("Fig4g")[["W"]]; G_H <- panel_size("Fig4g")[["H"]]
th <- theme_eye() + theme(axis.line = element_line(linewidth = .3), axis.ticks = element_line(linewidth = .25),
                          axis.text = element_text(size = 5.5, colour = "#292929"), axis.title = element_text(size = 6),
                          legend.text = element_text(size = 5.2), legend.title = element_text(size = 5.5), plot.margin = margin(9, 3, 2, 2))
FIB <- c("Fibroblast::JCT", "Fibroblast::BeamA", "Fibroblast::BeamB", "Fibroblast::CB_Fibro")
FIB_LAB <- c("Fibroblast::JCT" = "JCT", "Fibroblast::BeamA" = "Beam A", "Fibroblast::BeamB" = "Beam B", "Fibroblast::CB_Fibro" = "CB fibroblast")
fib_col <- eye_col("anterior_subtype", FIB)
names(fib_col) <- FIB_LAB[FIB]
fib_shape <- stats::setNames(c(21, 22, 24, 23), FIB_LAB[FIB])
DIV <- eye_ramp("ramp_diverging")
log <- list()

if ("c" %in% only) {
  C_STEM <- "Fig4c"
  suppressPackageStartupMessages(library(ggtern))
  lev <- fread(file.path(D, "4c_levels_donor.tsv"))
  wd <- dcast(lev[subtype %in% FIB & state %in% c("DEX", "CONTRACTILE", "ECM")], subtype + donor ~ state, value.var = "f_high")
  wd <- wd[complete.cases(wd)]
  wd[, sub := factor(FIB_LAB[subtype], levels = FIB_LAB[FIB])]
  tot <- wd$DEX + wd$CONTRACTILE + wd$ECM
  stopifnot(all(tot > 0), nrow(wd) >= 100)
  cen <- wd[, .(DEX = mean(DEX / (DEX + CONTRACTILE + ECM)), CONTRACTILE = mean(CONTRACTILE / (DEX + CONTRACTILE + ECM)),
                ECM = mean(ECM / (DEX + CONTRACTILE + ECM)), n_donors = .N), by = sub]
  pc <- ggtern(data = wd[order(sub)], aes(x = DEX, y = CONTRACTILE, z = ECM, fill = sub, shape = sub)) +
    geom_point(size = 1.15, stroke = .2, colour = "#FFFFFF") +
    geom_point(data = cen, size = 2.8, stroke = .5, colour = "#111111") +
    labs(x = "", y = "Contractile tone", z = "") +      # the two lower vertex titles are written by hand below (ggtern clips them at this size)
    scale_fill_manual(values = fib_col, name = NULL) + scale_shape_manual(values = fib_shape, name = NULL) +
    theme_bw(base_size = 6, base_family = "Arial") +
    theme(tern.panel.grid.major = element_line(linewidth = .25, colour = "#DDDDDD"), tern.panel.grid.minor = element_blank(),
          tern.axis.line = element_line(linewidth = .3, colour = "#333333"), tern.axis.arrow.show = FALSE,
          tern.axis.text = element_text(size = 5.0, colour = "#333333"), tern.axis.title = element_text(size = 5.6, colour = "#111111", lineheight = .9),
          tern.axis.ticks = element_line(linewidth = .42, colour = "#333333"), tern.axis.ticks.major = element_line(linewidth = .42, colour = "#333333"),   # ggtern draws ticks at 0.75 pt per unit: .42 -> 0.32 pt
          tern.axis.ticks.minor = element_blank(),
          panel.border = element_blank(), plot.background = element_rect(fill = "#FFFFFF", colour = NA),
          legend.position = "inside", legend.position.inside = c(1.0, 1.0), legend.justification = c(1, 1), legend.text = element_text(size = 5.2), legend.key.size = unit(2.6, "mm"),
          legend.key = element_blank(), legend.background = element_blank(), legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(.5, "mm"),
          plot.margin = margin(7, 1, 6, 1)) +
    guides(fill = guide_legend(override.aes = list(size = 1.8, stroke = .3)))
  draw_c <- function() { print(pc)
    grid.text("Glucocorticoid\nresponse", x = unit(1.2, "mm"), y = unit(1.4, "mm"), just = c("left", "bottom"), gp = gpar(fontsize = 5.6, fontfamily = "Arial", col = "#111111", lineheight = .9))
    grid.text("Matrix\nremodelling", x = unit(1, "npc") - unit(1.2, "mm"), y = unit(1.4, "mm"), just = c("right", "bottom"), gp = gpar(fontsize = 5.6, fontfamily = "Arial", col = "#111111", lineheight = .9)) }
  save_r_panel(draw_c, C_STEM, C_W, C_H, OUT,
               provenance = prov("panel c"))
  fwrite(cen, file.path(SRC, "Fig4c_centroids.tsv"), sep = "\t")
  log$c <- list(n_points = nrow(wd), donors_by_subtype = as.list(table(wd$sub)), centroids = cen)
}

if ("f" %in% only) {
  suppressPackageStartupMessages({library(ComplexHeatmap); library(circlize)})

  sl <- fread(file.path(D, "4f_slopes.tsv"))
  CTX <- c("Fibroblast::JCT", "Fibroblast::BeamA", "Fibroblast::BeamB", "Fibroblast::CB_Fibro", "Pericyte::Pericyte1")
  CTX_LAB <- c("JCT", "Beam A", "Beam B", "CB fibroblast", "Pericyte")
  AX <- c("DEX", "CONTRACTILE", "ECM"); AX_LAB <- c(DEX = "Glucocorticoid\nresponse", CONTRACTILE = "Contractile\ntone", ECM = "Matrix\nremodelling")
  stopifnot(setequal(sl$context, CTX), setequal(sl$axis, AX), uniqueN(sl$gene) == 38, nrow(sl) == 3 * 5 * 38)
  ga <- unique(sl[, .(gene, relation, programme)])
  nsig <- sl[evaluated == TRUE, .(n_sig = sum(q_BH < .05, na.rm = TRUE), tmax = max(abs(t), na.rm = TRUE)), by = gene]
  ga <- merge(ga, nsig, by = "gene", all.x = TRUE); ga[is.na(n_sig), `:=`(n_sig = 0L, tmax = 0)]
  ga[, rel_ord := match(relation, c("label gene", "held-out gene", "dropped candidate", "other"))]
  ga[, prog_ord := fifelse(programme == "", 9L, match(programme, AX))]
  # column order: programme genes by use in the labels and programme (alphabetical inside); the other genes by the number of
  # significant cells (descending), ties by the largest |t|
  setorder(ga, rel_ord, prog_ord, gene)
  ga_other <- ga[relation == "other"][order(-n_sig, -tmax)]
  ga <- rbind(ga[relation != "other"], ga_other)
  genes <- ga$gene
  key <- function(a, cx) paste(a, cx, sep = "|")
  rows <- as.vector(outer(CTX, AX, function(cx, a) key(a, cx)))                      # axis blocks, subtypes inside
  mk <- function(v) { m <- dcast(sl[, .(r = key(axis, context), gene, v = get(v))], r ~ gene, value.var = "v"); M <- as.matrix(m[, -1]); rownames(M) <- m$r; M[rows, genes] }
  S <- mk("slope_mean"); Q <- mk("q_BH"); EV <- mk("evaluated")
  C0 <- 5e-5; tr <- function(x) sign(x) * log10(1 + abs(x) / C0)
  M <- tr(S); M[!EV] <- NA
  LIM <- tr(1e-2); stopifnot(max(abs(S), na.rm = TRUE) < 3e-2)
  M[which(M > LIM)] <- LIM; M[which(M < -LIM)] <- -LIM
  colf <- colorRamp2(seq(-LIM, LIM, length.out = length(DIV)), DIV)
  own <- outer(rows, genes, function(r, g) sub("\\|.*$", "", r) == ga$programme[match(g, ga$gene)])
  PCH <- c("label gene" = 15, "held-out gene" = 0, "dropped candidate" = 4, "other" = NA)
  top <- HeatmapAnnotation(use = anno_simple(rep("x", length(genes)), col = c(x = "white"), pch = unname(PCH[ga$relation]), pt_size = unit(1.25, "mm"),
                                             pt_gp = gpar(col = "#111111", lwd = .6), height = unit(2.4, "mm"), border = FALSE),
                           show_annotation_name = FALSE)
  cw <- 2.15; rh <- 2.5 + (F_H - 57) / 15
  ht <- Heatmap(M, name = "slope", col = colf, na_col = "#E4E4E4", cluster_rows = FALSE, cluster_columns = FALSE, use_raster = FALSE,
                row_split = factor(sub("\\|.*$", "", rows), levels = AX), row_title = AX_LAB[AX], row_title_rot = 90,
                row_title_gp = gpar(fontsize = 5.4, fontfamily = "Arial", lineheight = .9), row_gap = unit(1.1, "mm"),
                column_split = factor(ifelse(ga$relation == "other", "Other outflow and glaucoma genes", "Genes of the three programmes"),
                                      levels = c("Genes of the three programmes", "Other outflow and glaucoma genes")),
                column_title_gp = gpar(fontsize = 5.4, fontfamily = "Arial"), column_gap = unit(1.1, "mm"),
                row_labels = rep(CTX_LAB, 3), row_names_side = "right", row_names_gp = gpar(fontsize = 5.1, fontfamily = "Arial"),
                column_names_gp = gpar(fontsize = 5.0, fontfamily = "Arial", fontface = "italic"), column_names_rot = 90,
                top_annotation = top, rect_gp = gpar(col = "white", lwd = .35), border = FALSE,
                width = unit(cw * length(genes), "mm"), height = unit(rh * length(rows), "mm"), show_heatmap_legend = FALSE,
                cell_fun = function(j, i, x, y, w, h, fill) {
                  ri <- rows[i]; gj <- genes[j]
                  if (isTRUE(own[i, j])) grid.rect(x, y, w, h, gp = gpar(col = "#111111", fill = NA, lwd = .55))
                  if (isTRUE(EV[ri, gj]) && isTRUE(Q[ri, gj] < .05)) grid.points(x, y, pch = 16, size = unit(.62, "mm"), gp = gpar(col = "#111111"))
                })
  at <- c(-1e-2, -1e-3, -1e-4, 0, 1e-4, 1e-3, 1e-2)
  lg1 <- Legend(col_fun = colf, at = tr(at), labels = c("−10⁻²", "−10⁻³", "−10⁻⁴", "0", "10⁻⁴", "10⁻³", "10⁻²"), title = "Readout change\nper expression bin",
                title_gp = gpar(fontsize = 5.4, fontfamily = "Arial", fontface = "plain", lineheight = .9), labels_gp = gpar(fontsize = 5.0, fontfamily = "Arial"),
                legend_height = unit(22, "mm"), grid_width = unit(1.9, "mm"))
  lg2 <- Legend(labels = c("label gene", "held-out member", "dropped candidate"), type = "points", pch = c(15, 0, 4), size = unit(1.25, "mm"), background = "white",
                legend_gp = gpar(col = "#111111", lwd = .6), labels_gp = gpar(fontsize = 5.0, fontfamily = "Arial"), grid_height = unit(2.3, "mm"), grid_width = unit(2.3, "mm"),
                title = "Use in the labels", title_gp = gpar(fontsize = 5.4, fontfamily = "Arial", fontface = "plain"))
  lg3 <- Legend(labels = c("q < 0.05", "own programme", "not evaluable"), type = "points", pch = c(16, 0, 15), size = unit(c(.62, 1.5, 1.6), "mm"), background = "white",
                legend_gp = gpar(col = c("#111111", "#111111", "#E4E4E4"), lwd = .55), labels_gp = gpar(fontsize = 5.0, fontfamily = "Arial"),
                grid_height = unit(2.3, "mm"), grid_width = unit(2.3, "mm"))
  pk <- packLegend(lg1, lg2, lg3, direction = "vertical", gap = unit(1.6, "mm"))
  save_r_panel(function() draw(ht, padding = unit(c(1, 1.2, 1.6, 1), "mm"), annotation_legend_list = pk, annotation_legend_side = "right", legend_gap = unit(2, "mm")),
               "Fig4f", F_W, F_H, OUT, provenance = prov("panel f"))
  wt <- function(d, n) { n <- sub("^4", "Fig4", n); tmp <- file.path(SRC, paste0(".", n, ".tmp")); fwrite(d, tmp, sep = "\t"); stopifnot(file.rename(tmp, file.path(SRC, n))) }
  wt(ga[, .(column = seq_len(.N), gene, relation, programme, n_sig, tmax)], "4f_column_order.tsv")
  log$f <- list(n_genes = length(genes), n_rows = length(rows), n_evaluated = sum(EV), n_q05 = sum(Q < .05 & EV, na.rm = TRUE), n_not_evaluable = sum(!EV),
                colour_transform = sprintf("sign(x) * log10(1 + |x| / %g), limits +-%g", C0, 1e-2), gene_order = genes,
                q05_own_axis = sum(Q < .05 & EV & own, na.rm = TRUE), own_axis_evaluated = sum(EV & own))
}

if ("g" %in% only) {
  suppressPackageStartupMessages(library(ggh4x))

  cu <- fread(file.path(D, "4g_curves.tsv"))
  CTX <- c("Fibroblast::JCT", "Fibroblast::BeamA", "Fibroblast::BeamB", "Fibroblast::CB_Fibro", "Pericyte::Pericyte1")
  CTX_LAB <- c("JCT", "Beam A", "Beam B", "CB fibroblast", "Pericyte")
  AX <- c("DEX", "CONTRACTILE", "ECM"); AX_ROW <- c(DEX = "Glucocorticoid", CONTRACTILE = "Contractile", ECM = "Matrix")
  stopifnot(all(cu$context %in% CTX), uniqueN(cu$gene) == 6, setequal(cu$axis, AX))
  cu <- cu[zero_reference == TRUE | (dose_usable == TRUE & n_donors >= 5)]
  cu[zero_reference == TRUE, `:=`(value = 0, ci_low = 0, ci_high = 0)]
  ok <- cu[zero_reference == FALSE, .N, by = .(gene, context)][N >= 3]                 # a subtype is drawn for a gene when >= 3 dose levels are usable
  cu <- cu[ok[, .(gene, context)], on = c("gene", "context")]
  cu[, sub := factor(CTX_LAB[match(context, CTX)], levels = CTX_LAB)]
  cu[, is_label := relation == "label gene"]
  stopifnot(cu[, uniqueN(gene), by = .(axis, is_label)]$V1 == 1)                        # one label gene and one other gene per axis
  COLS <- c("Label gene (×10⁻³)", "Other gene (×10⁻⁴)")                        # other = not used for the labels (KLF9, FOXC1: in no programme; FN1: held-out member)
  cu[, `:=`(grp = factor(fifelse(is_label, COLS[1], COLS[2]), levels = COLS), axr = factor(AX_ROW[axis], levels = AX_ROW[AX]))]
  cu[, unit := fifelse(is_label, 1e3, 1e4)]
  gl <- unique(cu[, .(grp, axr, gene)])
  scol <- c(fib_col, Pericyte = unname(eye_col("anterior_subtype", "Pericyte::Pericyte1")))
  sshape <- c(fib_shape, Pericyte = 25)
  dg <- position_dodge(width = .7)
  pg <- ggplot(cu, aes(level, value * unit, colour = sub, fill = sub, shape = sub, group = sub)) +
    geom_hline(yintercept = 0, colour = "#AAAAAA", linetype = 2, linewidth = .3) + geom_vline(xintercept = 0, colour = "#D7D7D7", linewidth = .25) +
    geom_errorbar(data = cu[zero_reference == FALSE], aes(ymin = ci_low * unit, ymax = ci_high * unit), width = 0, linewidth = .3, position = dg) +
    geom_line(linewidth = .42, position = dg) + geom_point(data = cu[zero_reference == FALSE], size = .78, stroke = .215, colour = "white", position = dg) +
    geom_text(data = gl, aes(x = -6.6, y = Inf, label = gene), inherit.aes = FALSE, hjust = 0, vjust = 1.25, size = 5.2 / .pt, family = "Arial", fontface = "italic", colour = "#111111") +
    facet_grid2(axr ~ grp, scales = "free_y", independent = "y") +
    scale_colour_manual(values = scol, name = NULL) + scale_fill_manual(values = scol, name = NULL) + scale_shape_manual(values = sshape, name = NULL) +
    scale_x_continuous(breaks = c(-6, -4, -2, 0, 2, 4, 6), labels = function(z) ifelse(z > 0, paste0("+", z), z), limits = c(-6.8, 6.8), expand = expansion(mult = 0)) +
    scale_y_continuous(breaks = scales::breaks_extended(4), expand = expansion(mult = c(.06, .2))) +
    labs(x = "Requested input-bin change", y = "State readout change") + th +
    theme(strip.background = element_blank(), strip.clip = "off", strip.text.x = element_text(size = 5.2, margin = margin(0, 0, 1, 0)),
          strip.text.y = element_text(size = 5.2, angle = 270, margin = margin(0, 1.6, 0, 1.4)),
          axis.text = element_text(size = 5.0), axis.title = element_text(size = 5.5), panel.spacing.x = unit(1.6, "mm"), panel.spacing.y = unit(1.2, "mm"),
          legend.position = "bottom", legend.key.size = unit(2.2, "mm"), legend.text = element_text(size = 5.0, margin = margin(0, 1.2, 0, .3)),
          legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(.6, "mm"), legend.key.spacing.x = unit(.2, "mm"), legend.key.spacing.y = unit(0, "mm"), plot.margin = margin(9, 1.5, 1.2, 2)) +
    guides(colour = guide_legend(nrow = 2, byrow = TRUE, override.aes = list(linewidth = .5, size = 1.0)))
  save_r_panel(pg, "Fig4g", G_W, G_H, OUT, provenance = prov("panel g"))
  log$g <- list(genes = as.character(gl$gene), rows = as.character(gl$axr), columns = as.character(gl$grp), n_lines = uniqueN(cu[, .(gene, context)]), subtypes_by_gene = as.list(table(unique(cu[, .(gene, sub)])$gene)))
}

tmp <- file.path(SRC, sprintf(".Fig4_log_%s.json.tmp", paste(only, collapse = ""))); write_json(log, tmp, auto_unbox = TRUE, pretty = TRUE, digits = NA, null = "null")
stopifnot(file.rename(tmp, file.path(SRC, sprintf("Fig4_log_%s.json", paste(only, collapse = "")))))
cat("FIG4 c f g DONE\n")
