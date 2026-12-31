#!/usr/bin/env Rscript
# Figure 6, panel c: density of the bipolar cells of the macula and of the periphery on the map of Figure 2a, and the log2 ratio of the two densities.
options(warn = 1)
HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(HERE, "..", "common", "lynkeus_common.R"))
SRC <- src_path("Fig6"); F2 <- src_path("Fig2"); OUT <- NULL
SCRIPT <- "fig6/render_fig6c.R"
if (!want("c")) quit(status = 0)
s <- panel_size("Fig6c"); W <- s[["W"]]; H <- s[["H"]]
prov <- function(fn) list(script = SCRIPT, panel = fn)
wt <- function(d, n) { tmp <- file.path(SRC, paste0(".", n, ".tmp")); fwrite(d, tmp, sep = "\t", na = "NA"); stopifnot(file.rename(tmp, file.path(SRC, n))) }
fmt <- function(v) format(v, big.mark = ",", trim = TRUE)
lwp <- function(pt) pt / (0.75 * .pt)
# horizontal colour bar of opaque vector steps at (x, y) mm with tick labels under it and a title above it (code/fig8/render_fig8_abcdef.R bar_h)
bar_h <- function(x, y, w, h, cols, at, labels, title) {
  n <- length(cols); k <- seq_len(n) - 1; d <- data.table(x0 = x + k * w / n, x1 = x + (k + 1) * w / n, f = cols); l <- data.table(x = x + at * w, t = labels)
  list(geom_rect(data = d, aes(xmin = x0, xmax = x1, ymin = y, ymax = y + h), fill = d$f, colour = d$f, linewidth = lwp(0.25)),
       annotate("rect", xmin = x, xmax = x + w, ymin = y, ymax = y + h, fill = NA, colour = "#475569", linewidth = lwp(0.3)),
       geom_segment(data = l, aes(x = x, xend = x, y = y, yend = y - 0.5), colour = "#475569", linewidth = lwp(0.3), inherit.aes = FALSE),
       geom_text(data = l, aes(x = x, y = y - 0.8, label = t), family = "Arial", size = 5 / .pt, colour = "#222222", hjust = 0.5, vjust = 1, inherit.aes = FALSE),
       annotate("text", x = x, y = y + h + 0.8, label = title, family = "Arial", size = 5 / .pt, colour = "#111111", hjust = 0, vjust = 0))
}

g <- fread(file.path(SRC, "Fig6c_density_grid.tsv.gz")); rec <- jsonlite::read_json(file.path(SRC, "Fig6c_record.json")); ty <- fread(file.path(SRC, "Fig6c_types.tsv"))
bc <- fread(file.path(F2, "Fig2a_bc_umap_all_cells.tsv.gz"))
lims <- unlist(rec$limits)
stopifnot(nrow(g) == 90000, rec$grid == 300, nrow(bc) == rec$cells_of_the_map, nrow(bc) == 249983, rec$donors_of_the_drawn_maps == 22, nrow(ty) == 14, setequal(ty$published_type, unique(bc$published_type)),
          all(ty$cells_in_the_map == bc[, .N, by = published_type][match(ty$published_type, published_type)]$N))
py <- 8.6; mh <- H - 3.6 - py; sc <- mh / (lims[4] - lims[3]); mw <- sc * (lims[2] - lims[1]); gap <- (W - 3 * mw) / 3; stopifnot(gap > 1.0); px <- gap / 2 + (0:2) * (mw + gap)
g[, `:=`(x = (x - lims[1]) * sc, y = (y - lims[3]) * sc)]
B <- g[, .(x, y, z = reference)]; lev <- rec$silhouette_level_share_of_max * max(B$z)
A <- g[, .(x, y, z = macula)]; C <- g[, .(x, y, z = periphery)]; R <- g[, .(x, y, r = log2_ratio)]
mx <- max(A$z, C$z); br <- c(mx * 2^(-8:-1), Inf)                            # eight classes, each twice the one before, as in Fig. 8c
rb <- c(-Inf, -1, -0.6, -0.3, -0.12, 0.12, 0.3, 0.6, 1, Inf); rc <- RATIO_COL; rc[5] <- NA
mv <- function(d, k) { d <- copy(d); d[, `:=`(x = x + px[k], y = y + py)]; d }
cls <- function(k, d, breaks, cols, val) { d <- mv(d, k); lapply(which(!is.na(cols)), function(i) geom_contour_filled(data = d, aes(x, y, z = .data[[val]]), breaks = breaks[i + 0:1], fill = cols[i])) }
sil <- function(k) silhouette_layers(mv(B, k), lev); line <- function(k) geom_contour(data = mv(B, k), aes(x, y, z = z), breaks = lev, colour = "#8A97A6", linewidth = 0.2)
NM <- c("Macula", "Periphery", "Macula against periphery")
ttl <- annotate("text", x = px + mw / 2, y = H - 1.9, label = NM, family = "Arial", size = text_pt(5.5), colour = "#111111", vjust = 0.5)
# names on the third map: the published types with at least 10,000 cells in the map whose share of the balanced cells differs between the two regions by
# a factor of at least 2^0.5 (Fig6c_types.tsv), each at its largest island, on white (outside the silhouette); a leader may not cross another island
NAMED <- ty[cells_in_the_map >= 10000 & abs(log2_of_the_two_shares) >= 0.5][order(-cells_in_the_map)]$published_type; stopifnot(setequal(NAMED, c("IMB", "FMB", "RB", "DB3b")))
rr <- bc[, .(x = (x - lims[1]) * sc + px[3], y = (y - lims[3]) * sc + py, island = published_type)]
own <- print_grid(rr, 0.3); ob <- own[, .(x, y)]; own <- own[, .(x, y, island)]
for (k in NAMED) { i <- which(own$island == k); set(own, i = i[!largest_island(own$x[i], own$y[i], cell = 0.6)], j = "island", value = paste0(k, " (other island)")) }
pl <- place_labels(data.table(label = NAMED, island = NAMED), own, W, H, boxes = data.table(x0 = c(0, 0, 0), y0 = c(0, H - 3.6, 0), x1 = c(W, W, px[3] - 0.4), y1 = c(py - 0.2, H, H)),
                   dia = 0.9, keep_off = ob, leader_from = 1.2, margin = 0.4, cross_ok = FALSE, satellite = " (other island)", on_fail = "skip")
skipped <- setdiff(NAMED, pl$label); cat("names placed:", paste(pl$label, collapse = ", "), "| not placed:", paste(skipped, collapse = ", "), "\n")
r1 <- px[1] + mw + gap / 2 - 13; r2 <- px[3] + mw / 2 - 13
pc <- mm_canvas(W, H) + sil(1) + cls(1, A, br, DENSITY_RAMP, "z") + line(1) + sil(2) + cls(2, C, br, DENSITY_RAMP, "z") + line(2) + sil(3) + cls(3, R, rb, rc, "r") + line(3) + ttl +
  label_layers(pl, colour = "#333F4D") +
  bar_h(r1, 3.4, 26, 1.4, c(SILHOUETTE, DENSITY_RAMP), c(0.06, 0.94), c("Low", "High"), "Cell density (each step doubles)") +
  bar_h(r2, 3.4, 26, 1.4, replace(RATIO_COL, 5, SILHOUETTE), c(1 / 9, 0.5, 8 / 9), c("−1", "0", "1"), "log2 (macula / periphery)")
tyo <- ty[order(-log2_of_the_two_shares)]
ap <- rec$all_paired_donors_for_comparison; tk <- rec$taken_per_donor
PROV <- prov("panel c")
save_r_panel(pc, "Fig6c", W, H, OUT, legend_boxes_mm = list(legend_box(r1 - 0.4, 0.6, r1 + 26.4, 7.4, H), legend_box(r2 - 0.4, 0.6, r2 + 26.4, 7.4, H)), provenance = PROV)
wt(data.table(published_type = NAMED, named_on_the_map = NAMED %in% pl$label), "Fig6c_named_types.tsv")
LOG <- list(c = list(map_mm = c(mw, mh), gap_mm = gap, highest_density = mx, ratio_range = range(R$r), names = pl$label, names_not_drawn = skipped))
lg <- file.path(SRC, "Fig6_log_c.json"); tmp <- paste0(lg, ".tmp", Sys.getpid())
jsonlite::write_json(LOG, tmp, auto_unbox = TRUE, pretty = TRUE, digits = NA, null = "null"); stopifnot(file.rename(tmp, lg))
cat("FIG6 c DONE\n")
