#!/usr/bin/env Rscript
# The three density terrains of Figure 2h (healthy, dry AMD, wet AMD), rendered with rayshader and written to the source data of Figure 2.
fig2_rlib <- Sys.getenv("FIG2_R_LIB", "")
if (nzchar(fig2_rlib)) .libPaths(fig2_rlib)
options(rgl.useNULL = TRUE)
suppressMessages({ library(MASS); library(rayshader) })

HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))); CODE <- normalizePath(file.path(HERE, "..", ".."))
folder <- function(variable, default) { v <- Sys.getenv(variable); if (nzchar(v)) v else default }
SOURCE_DATA <- folder("LYNKEUS_SOURCE_DATA", file.path(CODE, "source_data")); REL <- folder("LYNKEUS_DATA", file.path(CODE, "data"))
SD <- file.path(REL, "atlas/umap_coordinates/bipolar_and_anterior/nn15_md0p3/data")
OLDP <- file.path(REL, "analyses/figure_inputs/Figure2/terrain/panels_v4")
META <- jsonlite::fromJSON(file.path(REL, "analyses/figure_inputs/Figure2/terrain/data_v4/F2k_terrain_meta.json"))
OUT <- file.path(SOURCE_DATA, "Fig2", "terrain"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
GRID <- 512L; PEAK <- 95; CFRAC <- 0.40; GAMMA <- 1.30
THETA <- -32; PHI <- 26; ZOOM <- 0.80; SUNAZ <- 315; SUNAL <- 40; LAMBD <- 0.82; RAYD <- 0.5
PX <- 2400L
stopifnot(META$gamma == GAMMA, META$cfrac == CFRAC, META$peak == PEAK, META$theta == THETA, META$phi == PHI, META$zoom == ZOOM, META$px == PX)
OLD_STOPS <- c("#FFFFFF", "#DCEEF6", "#9FC9E2", "#5B9BD5", "#2C6FB0", "#1C3F77", "#241A52", "#7A1620", "#C81E16", "#FF2A1F")
pt <- read.delim(file.path(CODE, "common", "lynkeus_palette.tsv"), quote = "", comment.char = "", stringsAsFactors = FALSE)
pt <- pt[pt$set == "ramp_terrain", ]; NEW_STOPS <- pt$hex[order(pt$order)]
stopifnot(length(NEW_STOPS) == 10, identical(toupper(NEW_STOPS[1:7]), OLD_STOPS[1:7]), identical(toupper(NEW_STOPS[10]), "#A62B2B"))
pal_new <- grDevices::colorRampPalette(NEW_STOPS, bias = 1.5)(256); pal_old <- grDevices::colorRampPalette(OLD_STOPS, bias = 1.5)(256)
ref <- read.delim(gzfile(file.path(SD, "bc_umap_reference78631.tsv.gz")), stringsAsFactors = FALSE)
qry <- read.delim(gzfile(file.path(SD, "N2_gse221042_bc_on_bc.tsv.gz")), stringsAsFactors = FALSE)
stopifnot(nrow(qry) == 14365, nrow(ref) == 78631, all(qry$condition %in% c("Healthy", "Dry AMD", "Wet AMD")))
xr <- range(ref$x) + c(-1, 1) * 0.04 * diff(range(ref$x)); yr <- range(ref$y) + c(-1, 1) * 0.04 * diff(range(ref$y))
BW <- META$BW
stopifnot(max(abs(xr - META$grid_range_x)) < 1e-5, max(abs(yr - META$grid_range_y)) < 1e-5)
groups <- c("Healthy", "Dry AMD", "Wet AMD")
ftag <- c("Healthy" = "Healthy", "Dry AMD" = "DryAMD", "Wet AMD" = "WetAMD")
zl <- lapply(groups, function(g) { m <- qry$condition == g; MASS::kde2d(qry$x[m], qry$y[m], n = GRID, lims = c(xr, yr), h = c(BW, BW))$z })
names(zl) <- groups
zmax <- max(sapply(zl, max))
cat(sprintf("BW %.8f zmax %.8f (released %.8f); peaks %s\n", BW, zmax, META$zmax, paste(sprintf("%s %.7f", groups, sapply(zl, max)), collapse = ", ")))
stopifnot(abs(zmax - META$zmax) < 1e-7, all(abs(sapply(zl, max) - unlist(META$peaks[groups])) < 1e-7),
          all(table(qry$condition)[groups] == unlist(META$n_cells[groups])))
render_one <- function(z, file, pal) {
  hm <- ((z / zmax)^GAMMA) * PEAK
  if (rgl::cur3d() != 0) try(rgl::close3d(), silent = TRUE)
  shaded <- height_shade(pmin(hm, CFRAC * PEAK), texture = pal, range = c(0, CFRAC * PEAK))
  shaded <- add_shadow(shaded, lamb_shade(hm, sunaltitude = SUNAL, sunangle = SUNAZ, zscale = 1), max_darken = LAMBD)
  shaded <- add_shadow(shaded, ray_shade(hm, sunaltitude = SUNAL, sunangle = SUNAZ, zscale = 1, multicore = FALSE), max_darken = RAYD)
  plot_3d(shaded, hm, zscale = 1, solid = FALSE, shadow = FALSE, theta = THETA, phi = PHI, zoom = ZOOM, fov = 30,
          background = "white", windowsize = c(PX, PX))
  tmp <- paste0(file, ".tmp.png")
  render_snapshot(tmp, software_render = TRUE, background = "white")
  try(rgl::close3d(), silent = TRUE)
  stopifnot(file.rename(tmp, file)); cat("[wrote]", basename(file), "\n"); flush(stdout())
}
rd <- function(p) { a <- png::readPNG(p); if (length(dim(a)) == 3 && dim(a)[3] == 4) a <- a[, , 1:3]; a }
chk <- file.path(OUT, "check_Healthy_released_ramp.png")
render_one(zl[["Healthy"]], chk, pal_old)
a <- rd(chk); b <- rd(file.path(OLDP, "F2k_Healthy_none.png"))
stopifnot(identical(dim(a), dim(b)))
dif <- abs(a - b) * 255; maxdiff <- max(dif); n_dif <- sum(apply(dif, c(1, 2), max) > 2)
cat(sprintf("check (Healthy, released ramp against the released render): largest pixel difference %.2f of 255; pixels differing by more than 2: %d of %d\n", maxdiff, n_dif, prod(dim(a)[1:2])))
unlink(chk)
bb <- META$crop_box_px; cs <- META$crop_size_px                                # 1-based inclusive x0 y0 x1 y1 in the 2400-px render
files <- list()
for (g in groups) {
  f <- file.path(OUT, sprintf("Fig2h_%s_render.png", ftag[[g]])); render_one(zl[[g]], f, pal_new)
  im <- rd(f); cr <- im[bb[2]:bb[4], bb[1]:bb[3], ]
  stopifnot(dim(cr)[2] == cs[1], dim(cr)[1] == cs[2])
  fc <- file.path(OUT, sprintf("Fig2h_%s_tile.png", ftag[[g]])); tmp <- paste0(fc, ".tmp"); png::writePNG(cr, tmp, dpi = 600); stopifnot(file.rename(tmp, fc))
  old <- rd(file.path(OLDP, sprintf("F2k_%s_none.png", ftag[[g]])))
  grey_old <- (abs(old[, , 1] - old[, , 2]) < 2 / 255) & (abs(old[, , 2] - old[, , 3]) < 2 / 255)
  files[[g]] <- list(render = basename(f), tile = basename(fc), pixels_grey_in_the_released_render = sum(grey_old),
                     largest_difference_on_those_pixels = max((abs(im - old) * 255)[rep(grey_old, 3)]),
                     share_of_pixels_that_changed = mean(apply(abs(im - old) * 255, c(1, 2), max) > 2))
  cat(sprintf("%s: %.4f of the pixels changed; on the %d grey / white pixels of the released render the largest difference is %.2f\n", g, files[[g]]$share_of_pixels_that_changed,
              files[[g]]$pixels_grey_in_the_released_render, files[[g]]$largest_difference_on_those_pixels))
}
rec <- list(script = "fig2/terrain/render_terrain.R",
            BW = BW, zmax = zmax, color_ceiling_density = META$color_ceiling_density, gamma = GAMMA, cfrac = CFRAC, peak = PEAK, theta = THETA, phi = PHI, zoom = ZOOM, px = PX,
            ramp_stops = NEW_STOPS, ramp_bias = 1.5, released_ramp_stops = OLD_STOPS, n_cells = META$n_cells, n_samples = META$n_samples, peaks = META$peaks,
            crop_box_px = bb, crop_size_px = cs,
            check_released_ramp = list(condition = "Healthy", largest_pixel_difference_of_255 = maxdiff, pixels_differing_by_more_than_2 = n_dif),
            files = files, r = R.version.string, rayshader = as.character(packageVersion("rayshader")))
tmp <- file.path(OUT, ".Fig2h_terrain_record.json.tmp")
writeLines(jsonlite::toJSON(rec, auto_unbox = TRUE, pretty = TRUE, digits = 10), tmp); stopifnot(file.rename(tmp, file.path(OUT, "Fig2h_terrain_record.json")))
cat("[done]\n")
