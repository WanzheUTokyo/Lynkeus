#!/usr/bin/env Rscript
# Figure 2, panel h: density of the bipolar cells of the external dataset (GSE221042) over the map of panel a, by sample status.
# The three terrains are images rendered by terrain/render_terrain.R; names and keys are vector text.
options(warn = 1)
HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(HERE, "..", "common", "lynkeus_common.R"))
OLD <- rel_path("analyses/figure_inputs/Figure2/base/data"); SRC <- src_path("Fig2"); TER <- file.path(SRC, "terrain"); OUT <- NULL
SCRIPT <- "fig2/render_fig2_h.R"
if (!want("h")) quit(save = "no", status = 0)
lwp <- function(pt) pt / (0.75 * .pt)
CHK <- jsonlite::read_json(rel_path("analyses/figure_inputs/Figure2/data/v4/fig2_checks.json"))
REC <- jsonlite::read_json(file.path(TER, "Fig2h_terrain_record.json"))
SG <- fread(file.path(OLD, "fig2_subgroups.tsv"), colClasses = list(character = "number")); LABS <- setNames(SG$label, SG$lynBC_id)
s <- panel_size("Fig2h"); W <- s[["W"]]; H <- s[["H"]]
conds <- c("Healthy", "Dry AMD", "Wet AMD"); ftag <- c("Healthy" = "Healthy", "Dry AMD" = "DryAMD", "Wet AMD" = "WetAMD"); pkey <- c("Healthy" = "Healthy", "Dry AMD" = "dAMD", "Wet AMD" = "wAMD")
cw <- REC$crop_size_px[[1]]; ch <- REC$crop_size_px[[2]]
KS <- 4.0; GAPT <- 1.6; iw <- (W - 1.4 - 2 * GAPT) / 3; ih <- iw * ch / cw; TB <- 4.4      # KS: strip of the key above the terrains; tiles start 0.9 mm in and end 0.5 mm before the right edge; title band under the tiles
SC <- iw / CHK$j_tile_mm[[1]]
stopifnot(SC >= 1, abs(ih / SC - CHK$j_tile_mm[[2]]) < 0.01, H >= ih + TB + KS - 0.05, H <= ih + TB + KS + 0.6,
          REC$check_released_ramp$largest_pixel_difference_of_255 <= 2)
x0s <- stats::setNames(0.9 + (0:2) * (iw + GAPT), conds); y0t <- TB
img <- lapply(conds, function(cn) { a <- png::readPNG(file.path(TER, sprintf("Fig2h_%s_tile.png", ftag[[cn]]))); stopifnot(dim(a)[1] == ch, dim(a)[2] == cw); a }); names(img) <- conds
LH <- 2.0
lay <- rbindlist(lapply(conds, function(cn) rbindlist(lapply(names(CHK$j_label_layout_mm[[cn]]), function(id) { v <- CHK$j_label_layout_mm[[cn]][[id]]
  data.table(condition = cn, lynBC_id = id, lx = SC * v$label_mm[[1]], ly = SC * v$label_mm[[2]], fx = SC * v$foot_mm[[1]], fy = SC * v$foot_mm[[2]], white_box = isTRUE(v$white_box)) }))))
lay[, label := unname(LABS[lynBC_id])]
stopifnot(nrow(lay) == 27, !anyNA(lay$label), setequal(unique(lay$label), unlist(CHK$j_labels_final)), sum(lay$white_box) == 3)
lay[, w := text_w(label, 5.2) + 0.6]
lay[, `:=`(ex = pmin(pmax(fx, lx - w / 2), lx + w / 2), ey = pmin(pmax(fy, ly - LH / 2), ly + LH / 2))]                              # the leader ends on the nearest point of the label box
lay[, `:=`(X = x0s[condition] + lx, Y = y0t + ly, FX = x0s[condition] + fx, FY = y0t + fy, EX = x0s[condition] + ex, EY = y0t + ey)]
stopifnot(all(lay$lx - lay$w / 2 > 0.3), all(lay$lx + lay$w / 2 < iw - 0.3), all(lay$ly - LH / 2 > 0.3), all(lay$ly + LH / 2 < ih - 0.2))
# ---- captions: status name (bold, status colour) and counts, side by side at measured widths
cap <- rbindlist(lapply(conds, function(cn) { n_s <- REC$n_samples[[cn]]; n_c <- REC$n_cells[[cn]]; t2 <- sprintf("%d samples, %s cells", n_s, format(n_c, big.mark = ","))
  w1 <- text_w(cn, 5.6, "bold"); w2 <- text_w(t2, 5.2); xs <- x0s[[cn]] + iw / 2 - (w1 + 1.0 + w2) / 2
  data.table(condition = cn, x1 = xs, t1 = cn, x2 = xs + w1 + 1.0, t2 = t2, col = unname(EYE_AMD_COL[[pkey[[cn]]]]), n_samples = n_s, n_cells = n_c) }))
stopifnot(identical(cap$n_cells, c(4140L, 4388L, 5837L)), identical(cap$n_samples, c(6L, 4L, 7L)))
zmax <- REC$zmax; ceil_d <- REC$color_ceiling_density; gam <- REC$gamma; cfr <- REC$cfrac
pal <- eye_ramp_fun("ramp_terrain", 256); stopifnot(identical(toupper(unlist(REC$ramp_stops)), toupper(eye_ramp("ramp_terrain"))))
NS <- 64; de <- seq(0, ceil_d, length.out = NS + 1); dm <- (head(de, -1) + tail(de, -1)) / 2; tt <- pmin(pmax((dm / zmax)^gam / cfr, 0), 1)
# the key lies in the strip above the terrains, at the right: the name on two lines, then the bar with its three values under it
kb_w <- 16.0; kb_t <- 0.9; kx1 <- W - 0.9 - text_w("≥0.03", 5) / 2; kx <- kx1 - kb_w; kb_y1 <- H - 0.6; kb_y0 <- kb_y1 - kb_t; KTK <- 0.4; KLB <- 1.05      # bar from kx to kx1; its upper and lower edge; length of a tick; from the end of a tick to the middle of its value
kb <- data.table(x0 = kx + head(de, -1) / ceil_d * kb_w, x1 = kx + tail(de, -1) / ceil_d * kb_w, f = pal[round(tt * 255) + 1])
top <- floor(ceil_d * 100) / 100; mid <- max(round(ceil_d / 2, 2), 0.01)
tk <- data.table(d = c(0, mid, ceil_d), lab = c("0", format(mid, trim = TRUE), paste0("≥", format(top, trim = TRUE)))); tk[, x := kx + d / ceil_d * kb_w]
KTX <- kx - 1.6; KTW <- max(text_w(c("Probability", "density"), 5))                        # the name of the key ends here; its width
stopifnot(kb_y0 - KTK - KLB - 0.9 >= H - KS - 0.05, KTX - KTW > x0s[[3]] + 0.5 * iw)       # the values under the bar stay inside the strip
stopifnot(identical(tk$lab, unlist(CHK$j_key_ticks)))
ph <- mm_canvas(W, H)
for (cn in conds) ph <- ph + annotation_raster(img[[cn]], xmin = x0s[[cn]], xmax = x0s[[cn]] + iw, ymin = y0t, ymax = y0t + ih, interpolate = TRUE)
ph <- ph +
  geom_segment(data = lay, aes(x = FX, y = FY, xend = EX, yend = EY), colour = "#595959", linewidth = lwp(0.35), lineend = "butt") +
  geom_rect(data = lay[white_box == TRUE], aes(xmin = X - w / 2 + 0.18, xmax = X + w / 2 - 0.18, ymin = Y - LH / 2 + 0.05, ymax = Y + LH / 2 - 0.05), fill = "#FFFFFF", colour = NA) +
  geom_text(data = lay, aes(x = X, y = Y, label = label), family = "Arial", size = 5.2 / .pt, colour = "#111111", hjust = 0.5, vjust = 0.5) +
  geom_text(data = cap, aes(x = x1, y = TB / 2, label = t1), colour = cap$col, family = "Arial", fontface = "bold", size = 5.6 / .pt, hjust = 0, vjust = 0.5) +
  geom_text(data = cap, aes(x = x2, y = TB / 2, label = t2), colour = "#4D4D4D", family = "Arial", size = 5.2 / .pt, hjust = 0, vjust = 0.5) +
  geom_rect(data = kb, aes(xmin = x0, xmax = x1), ymin = kb_y0, ymax = kb_y1, fill = kb$f, colour = kb$f, linewidth = lwp(0.25)) +
  annotate("rect", xmin = kx, xmax = kx1, ymin = kb_y0, ymax = kb_y1, fill = NA, colour = "#475569", linewidth = lwp(0.3)) +
  geom_segment(data = tk, aes(x = x, xend = x), y = kb_y0, yend = kb_y0 - KTK, colour = "#475569", linewidth = lwp(0.3)) +
  geom_text(data = tk, aes(x = x, label = lab), y = kb_y0 - KTK - KLB, family = "Arial", size = 5 / .pt, colour = "#222222", hjust = 0.5, vjust = 0.5) +
  annotate("text", x = KTX, y = H - KS / 2 - 0.1, label = "Probability\ndensity", family = "Arial", size = 5 / .pt, colour = "#111111", hjust = 1, vjust = 0.5, lineheight = 0.95)
tmp <- file.path(SRC, ".Fig2h_labels.tsv.tmp"); fwrite(lay[, .(condition, lynBC_id, label, label_x_mm = round(X, 2), label_y_mm = round(Y, 2), foot_x_mm = round(FX, 2), foot_y_mm = round(FY, 2), white_box)], tmp, sep = "\t"); stopifnot(file.rename(tmp, file.path(SRC, "Fig2h_labels.tsv")))
PROV <- list(script = SCRIPT, panel = "panel h")
save_r_panel(ph, "Fig2h", W, H, OUT, legend_boxes_mm = list(legend_box(KTX - KTW - 0.4, H - KS, W - 0.3, H - 0.2, H)), provenance = PROV,
             raster_allowed = "rayshader 3-D density terrain surfaces (code/fig2/terrain/render_terrain.R, 2,400-px renders); labels, leaders, captions and key are vector")
cat("FIG2 h DONE\n")
