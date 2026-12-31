#!/usr/bin/env Rscript
# Figure 5, panels h and i.
#   h  the reference panorama with every major class in the colour of its number of age-associated genes
#   i  the cells of the retinal ganglion cell lineage on three UMAP coordinates, coloured by published type
options(warn = 1)
HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(HERE, "..", "common", "lynkeus_common.R"))
C7 <- rel_path("analyses/ageing"); MAPS <- src_path("maps"); SRC <- src_path("Fig5"); LIN <- file.path(src_path("maps_lineage"), "RGC"); OUT <- NULL
LET <- c("h", "i"); only <- LET[vapply(LET, want, TRUE)]
SCRIPT <- "fig5/render_fig5_hi.R"
PW <- list(); PH <- list()
for (k in LET) { s <- panel_size(paste0("Fig5", k)); PW[[k]] <- s[["W"]]; PH[[k]] <- s[["H"]] }
PROV <- list(); LOG <- list()
panel <- function(id, expr) tryCatch(expr, error = function(e) { cat(sprintf("PANEL %s FAILED: %s\n", id, conditionMessage(e))); LOG[[paste0("failed_", id)]] <<- conditionMessage(e) })
prov <- function(fn) list(script = SCRIPT, panel = fn)
wt <- function(d, n) { dir.create(SRC, showWarnings = FALSE, recursive = TRUE); tmp <- file.path(SRC, paste0(".", n, ".tmp")); fwrite(d, tmp, sep = "\t", na = "NA"); stopifnot(file.rename(tmp, file.path(SRC, n))) }
fmt <- function(v) format(v, big.mark = ",", trim = TRUE)
txt_w_mm <- function(s, pt, italic = FALSE, bold = FALSE) systemfonts::string_width(s, family = "Arial", italic = italic, weight = if (bold) "bold" else "normal", size = pt, res = 72) / 72 * 25.4

# ======================================================================================================================= h
if ("h" %in% only) panel("h", {
  W <- PW[["h"]]; H <- PH[["h"]]
  ref <- fread(file.path(MAPS, "panorama_reference.tsv.gz")); cov <- fread(file.path(C7, "c7_class_coverage.tsv")); bars <- fread(file.path(SRC, "Fig5a_bars.tsv"))
  stopifnot(nrow(ref) == 250133, setequal(unique(ref$broad), names(EYE_BROAD19_COL)), nrow(cov) == 19, sum(cov$status == "COMPUTED") == 18, identical(cov[status != "COMPUTED"]$majorclass, "RPE"))
  cov[, n := ifelse(status == "COMPUTED", as.numeric(n_age_genes_q05), NA_real_)]
  ck <- merge(bars, cov[, .(majorclass, n)], by = "majorclass"); stopifnot(nrow(ck) == 18, all(ck$genes_rising_with_age + ck$genes_falling_with_age == ck$n))     # the counts of the outer bars of panel a
  ref[, n := cov$n[match(broad, cov$majorclass)]]
  KEYW <- 21.0; m <- fit_map(ref$x, ref$y, c(8.0, 2.4, W - 12.5, H - 3.6)); ref[, `:=`(x = m$fx(x), y = m$fy(y))]; g <- print_grid(ref, 0.145)      # the names of the classes stand left and right of the map, the key in its lower right corner
  CAP <- 650; stopifnot(max(cov$n, na.rm = TRUE) <= CAP); R5 <- c("#CBD5E1", EYE_SCORE_HEX[2:5]); pal <- scales::col_numeric(R5, c(0, 1)); sc <- function(v) pal(sqrt(pmin(v, CAP) / CAP))
  NOTT <- "#ECEEF1"; g[, col := ifelse(is.na(n), NOTT, sc(ifelse(is.na(n), 0, n)))]
  cat("reference cells", nrow(ref), "dots", nrow(g), "| map box (mm)", round(m$box, 1), "\n")
  KEYS <- names(EYE_BROAD19_COL); NAME <- EYE_BROAD19_LABEL[KEYS]
  LAB <- data.table(island = KEYS, label = ifelse(is.na(cov$n[match(KEYS, cov$majorclass)]), unname(NAME), sprintf("%s %d", NAME, as.integer(cov$n[match(KEYS, cov$majorclass)]))))
  own <- g[, .(x, y, island = broad)]
  for (k in KEYS) { i <- which(own$island == k); il <- island_labels(own$x[i], own$y[i]); best <- as.integer(names(which.max(table(il)))); set(own, i = i[il != best], j = "island", value = paste0(k, " (other island)")) }   # the name of a class stands at its largest island
  bx <- W - KEYW + 1.2; by <- 10.2; LEG <- data.table(x0 = c(0, bx - 0.8), y0 = c(H - 4, by - 6.6), x1 = c(4, W), y1 = c(H, by + 5.0))               # panel letter, key
  under_key <- g[x > bx - 1.0 & y < by + 5.2, .N]; cat("dots under the key:", under_key, "\n"); stopifnot(under_key == 0)                           # the lower right corner of the map holds no cell
  lab <- place_labels(LAB[, .(label, island)], own, W, H, boxes = LEG, pt = 5, dia = 0.17, pad = 0.6, face = "plain", leader_from = 1.8, cross_ok = TRUE, clear = TRUE, satellite = " (other island)", on_fail = "skip")
  skipped <- setdiff(LAB$label, lab$label); if (length(skipped)) cat("NAMES WITHOUT A PLACE (not drawn):", paste(skipped, collapse = ", "), "\n")
  p <- mm_canvas(W, H) + dots(g, g$col, 0.185) + label_layers(lab, colour = "#1F1F1F", face = "plain", lead = "#8C8C8C") + umap_arrows(1.8, 1.8) +
    ramp(bx, by, KEYW - 3.4, 1.5, pal(seq(0.01, 0.99, length.out = 36)), c("0", "100", "400"), sqrt(c(0, 100, 400) / CAP), title = "Age-associated genes") +
    annotate("rect", xmin = bx, xmax = bx + 2.0, ymin = by - 5.6, ymax = by - 4.1, fill = NOTT, colour = "#94A3B8", linewidth = 0.2) +
    annotate("text", x = bx + 2.8, y = by - 4.85, label = "RPE: not tested", family = "Arial", size = text_pt(5), colour = "#222222", hjust = 0, vjust = 0.5)
  tab <- cov[match(KEYS, majorclass), .(majorclass, class_name = unname(NAME), status, age_associated_genes = n, donors = n_donors)]
  tab[, `:=`(cells_in_the_map = ref[, .N, by = broad][match(KEYS, broad)]$N, colour = ifelse(is.na(age_associated_genes), NOTT, sc(ifelse(is.na(age_associated_genes), 0, age_associated_genes))))]
  wt(tab, "Fig5h_classes.tsv")
  o <- tab[!is.na(age_associated_genes)][order(-age_associated_genes)]
  PROV$h <- prov("panel h")
  save_r_panel(p, "Fig5h", W, H, OUT, legend_boxes_mm = list(legend_box(bx - 0.6, by - 6.2, W - 0.6, by + 4.4, H)), provenance = PROV$h)
  LOG$h <- list(dots = nrow(g), map_box_mm = m$box, largest = o$majorclass[1:3], names_with_leader = lab[leader == TRUE]$label, names_not_drawn = skipped)
})

# ======================================================================================================================= i
if ("i" %in% only) panel("i", {
  suppressPackageStartupMessages(library(scatterplot3d))
  W <- PW[["i"]]; H <- PH[["i"]]
  d <- fread(file.path(LIN, "map3d_cells.tsv.gz")); rec <- jsonlite::read_json(file.path(LIN, "map3d_record.json")); m2 <- fread(file.path(LIN, "map_cells.tsv.gz"))
  stopifnot(nrow(d) == 120000, rec$cells == 120000, !anyNA(d$u1), !anyNA(d$u2), !anyNA(d$u3), identical(d$grow, m2$grow), all(grepl("^RGC::", d$fine)))      # the cells of the map of Supplementary Fig. 8, in its order
  RGC_LAB <- c(MG_OFF = "Midget OFF", MG_ON = "Midget ON", PG_OFF = "Parasol OFF", PG_ON = "Parasol ON", HRGC3 = "HRGC3", HRGC4 = "HRGC4", HRGC5 = "HRGC5", HRGC9 = "HRGC9", HRGC10 = "HRGC10",
               HRGC11 = "HRGC11", ipRGC = "ipRGC")
  d[, type := sub("^RGC::", "", fine)]; stopifnot(setequal(unique(d$type), names(RGC_LAB)))
  nt <- d[, .N, by = type][match(names(RGC_LAB), type)]
  TCOL <- stats::setNames(unname(eye_set("subgroup16"))[seq_along(RGC_LAB)], names(RGC_LAB))
  # the view: UMAP 1 along the page, UMAP 2 upward, UMAP 3 into the page; every axis runs over the range of its coordinate (0 to 1 below), as scatterplot3d does
  n01 <- function(v) (v - min(v)) / (max(v) - min(v)); d[, `:=`(ax = n01(u1), ay = n01(u3), az = n01(u2))]
  SPAN <- c(u1 = diff(range(d$u1)), u2 = diff(range(d$u2)), u3 = diff(range(d$u3)))
  CXT <- 5 / 6; KW <- max(txt_w_mm(sprintf("%s (%s)", RGC_LAB, fmt(nt$N)), 5.0)) + 3.4; KS <- 4.0; ND <- NULL; AXC <- "#64748B"; BOXMM <- NULL; SEL <- NULL      # KS: distance between the lines of the key, which stands over the height of its column
  draw_i <- function() {
    par(family = "Arial", ps = 6, xpd = NA); LMM <- par("csi") * 25.4                  # height of one margin line in mm
    s3 <- scatterplot3d::scatterplot3d(x = c(0, 1), y = c(0, 1), z = c(0, 1), type = "n", angle = 40, scale.y = 0.5, box = FALSE, grid = TRUE, col.grid = "#DAE1F1", lty.grid = 1, col.axis = AXC,
                                        xlim = c(0, 1), ylim = c(0, 1), zlim = c(0, 1), lab = c(5, 5), lab.z = 5, xlab = "", ylab = "", zlab = "", tick.marks = FALSE, label.tick.marks = FALSE,
                                        mar = c(4.4, 4.8, 1.2, KW + 2.6) / LMM)
    cv <- s3$xyz.convert
    gk <- seq(0, 1, 0.2); wl <- function(x0, y0, z0, x1, y1, z1) { n <- length(gk); a <- cv(rep_len(x0, n), rep_len(y0, n), rep_len(z0, n)); b <- cv(rep_len(x1, n), rep_len(y1, n), rep_len(z1, n)); segments(a$x, a$y, b$x, b$y, col = "#DAE1F1", lwd = 0.75) }
    wl(gk, 1, 0, gk, 1, 1); wl(0, 1, gk, 1, 1, gk)                            # wall at the far end of UMAP 3
    wl(0, gk, 0, 0, gk, 1); wl(0, 0, gk, 0, 1, gk)                            # wall at the low end of UMAP 1
    mmx <- function(u) grconvertX(u, "user", "inches") * 25.4; mmy <- function(u) grconvertY(u, "user", "inches") * 25.4
    ux <- function(mm) grconvertX(mm / 25.4, "inches", "user"); uy <- function(mm) grconvertY(mm / 25.4, "inches", "user")
    dy <- function(mm) mm / 25.4 * diff(par("usr")[3:4]) / par("pin")[2]; dx <- function(mm) mm / 25.4 * diff(par("usr")[1:2]) / par("pin")[1]
    q <- cv(d$ax, d$ay, d$az); dd <- data.table(i = seq_len(nrow(d)), x = mmx(q$x), y = mmy(q$y), depth = d$ay, col = unname(TCOL[d$type]))
    stopifnot(dd[x < 5.0 & y > H - 5.0, .N] == 0)                            # no cell under the panel letter
    first <- is.null(SEL)
    if (first) SEL <<- print_grid(dd, 0.16, order_by = -dd$depth)$i          # of the cells on one place of the print grid the nearest to the viewer (smallest depth) is kept
    g <- dd[SEL]; g <- g[order(-depth)]; points(ux(g$x), uy(g$y), pch = 16, cex = 0.135, col = g$col)                             # from the back to the front
    if (first) ND <<- nrow(g)
    # names of the three axes
    xr <- cv(c(0, 1), c(0, 0), c(0, 0)); text(mean(xr$x), xr$y[1] - dy(2.0), "UMAP 1", cex = CXT, col = "#222222")
    ya <- cv(1, 0, 0); yb <- cv(1, 1, 0); ang <- atan2(mmy(yb$y) - mmy(ya$y), mmx(yb$x) - mmx(ya$x)) * 180 / pi
    text((ya$x + yb$x) / 2 + dx(1.5), (ya$y + yb$y) / 2 - dy(1.5), "UMAP 3", srt = ang, cex = CXT, col = "#222222")
    za <- cv(0, 0, 0.5); text(za$x - dx(2.0), za$y, "UMAP 2", srt = 90, cex = CXT, col = "#222222")
    o <- cv(0, 0, 0)
    if (first) BOXMM <<- c(x_axis = mmx(xr$x[2]) - mmx(xr$x[1]), depth_dx = mmx(yb$x) - mmx(ya$x), depth_dy = mmy(yb$y) - mmy(ya$y), z_axis = mmy(cv(0, 0, 1)$y) - mmy(o$y),
                           origin_x = mmx(o$x), origin_y = mmy(o$y))
    # key at the right: one line per published type, with its cells in the map
    kx <- W - KW - 0.6; ky <- H / 2 + (length(RGC_LAB) - 1) / 2 * KS - (seq_along(RGC_LAB) - 1) * KS
    points(rep(ux(kx + 1.0), length(ky)), uy(ky), pch = 16, cex = 0.75, col = unname(TCOL)); text(rep(ux(kx + 2.6), length(ky)), uy(ky), sprintf("%s (%s)", RGC_LAB, fmt(nt$N)), adj = c(0, 0.5), cex = CXT, col = "#222222")
    text(ux(kx + 0.3), uy(ky[1] + 2.6), "RGC type (cells)", adj = c(0, 0.5), cex = CXT, col = "#111111")
  }
  wt(data.table(type = names(RGC_LAB), type_name = unname(RGC_LAB), cells_in_the_map = nt$N, colour = unname(TCOL)), "Fig5i_types.tsv")
  PROV$i <- prov("panel i")
  save_r_panel(draw_i, "Fig5i", W, H, OUT, pointsize = 6, legend_boxes_mm = list(c(W - KW - 0.9, H / 2 - (length(RGC_LAB) - 1) / 2 * KS - 3.9, W - 0.3, H / 2 + (length(RGC_LAB) - 1) / 2 * KS + 1.3)), provenance = PROV$i)
  cat("5i box on the page (mm):", paste(names(BOXMM), round(BOXMM, 1), collapse = "  "), "| dots", ND, "\n")
  LOG$i <- list(cells = nrow(d), dots = ND, types = as.list(stats::setNames(nt$N, names(RGC_LAB))), box_mm = as.list(BOXMM), view = "x = UMAP 1, depth = UMAP 3, height = UMAP 2; angle 40, scale.y 0.5")
})

lg <- file.path(SRC, sprintf("Fig5_log_%s.json", paste(only, collapse = ""))); dir.create(SRC, showWarnings = FALSE, recursive = TRUE); tmp <- paste0(lg, ".tmp", Sys.getpid())
jsonlite::write_json(LOG, tmp, auto_unbox = TRUE, pretty = TRUE, digits = NA, null = "null"); stopifnot(file.rename(tmp, lg))
cat("FIG5 h i DONE:", paste(names(PROV), collapse = " "), "\n")
if (any(grepl("^failed_", names(LOG)))) { cat("FAILED PANELS:", paste(sub("^failed_", "", grep("^failed_", names(LOG), value = TRUE)), collapse = " "), "\n"); quit(status = 1) }
