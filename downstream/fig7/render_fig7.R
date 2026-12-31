#!/usr/bin/env Rscript
# Figure 7, panels a to g: cell-cell communication in the macula and in the periphery (CellChat objects of the paired donors).
#   a  macula minus periphery differences of the outgoing and incoming strength of each cell type
#   b  the cell pairs with the largest difference in relative connection strength, as a network
#   c  relative information flow of the pathways in the two regions
#   d  sending and receiving cells of the pathways that differ between the regions
#   e  ligand-receptor pairs sent from Mueller glia to bipolar types in the macula
#   f  candidate connections of three pathways by the ratio of signalling flow and its significance
#   g  mean expression of HGF and MET in each cell type, one radar per gene

HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(HERE, "..", "common", "lynkeus_common.R"))
suppressPackageStartupMessages({ library(ComplexHeatmap); library(circlize); library(patchwork) })
N3D <- rel_path("analyses/cell_communication/cellchat_per_donor/data"); N8D <- rel_path("analyses/cell_communication/common_cell_types/data")
A <- rel_path("analyses/atlas_first_pass/fig7_cellchat_clean25")
C10DOTS <- rel_path("analyses/cell_communication/centrality_paired_donors/c10_molecule_dots.tsv")
SAMECELL <- src_path("inputs", "signal_samecell_paired_gene_expression.tsv.gz")
SRC <- src_path("Fig7"); dir.create(SRC, showWarnings = FALSE, recursive = TRUE)
OUT <- file.path(FIGURES, "subpanels", "Fig7")
TAG <- "common"
only <- letters[1:7][vapply(letters[1:7], want, TRUE)]
NEED_CC <- any(c("a", "c", "e") %in% only)
if (NEED_CC) suppressPackageStartupMessages(library(CellChat))
SCRIPT <- "fig7/render_fig7.R"
PW <- list(); PH <- list()
for (k in letters[1:7]) { s <- panel_size(paste0("Fig7", k)); PW[[k]] <- s[["W"]]; PH[[k]] <- s[["H"]] }
rt <- function(p) utils::read.delim(p, check.names = FALSE, stringsAsFactors = FALSE)
wtsv <- function(d, n) { n <- sub("^7", "Fig7", n); tmp <- file.path(SRC, paste0(".", n, ".tmp")); utils::write.table(d, tmp, sep = "\t", quote = FALSE, row.names = FALSE); stopifnot(file.rename(tmp, file.path(SRC, n))) }
prov <- function(fn) list(script = SCRIPT, panel = fn)
log <- list()
panel <- function(id, expr) tryCatch(expr, error = function(e) { cat(sprintf("PANEL %s FAILED: %s\n", id, conditionMessage(e))); log[[paste0("failed_", id)]] <<- conditionMessage(e) })

if (NEED_CC) { objl <- readRDS(file.path(N3D, sprintf("cellchat_objectlist_%s.rds", TAG)))
merged <- readRDS(file.path(N3D, sprintf("cellchat_merged_%s.rds", TAG)))
merged_rank <- readRDS(file.path(N3D, sprintf("cellchat_merged_%s_ranknet.rds", TAG)))
stopifnot(identical(names(objl), c("Periphery", "Macula"))) }
D <- rt(file.path(N3D, sprintf("pooled_vs_paired_direction_%s.tsv", TAG)))
ps <- rt(file.path(N8D, "pathway_paired_summary_common.tsv"))
GRP15 <- c("Rod", "Cone", "HC", "RB", "DB4", "IMB", "GB", "DB1", "DB2", "DB3a", "DB3b", "FMB", "AC", "MG", "Astrocyte")
grp <- if (NEED_CC) levels(merged@idents$joint) else GRP15
stopifnot(identical(grp, GRP15))
nodes_tab <- rt(file.path(A, "nodes.tsv")); short_of <- stats::setNames(nodes_tab$short, nodes_tab$node); long_of <- stats::setNames(nodes_tab$node, nodes_tab$short)
bc_key <- c(RB = "RB", DB4 = "DB4a", DB6 = "DB6", IMB = "IMB", GB = "GB", "ON-blue" = "BB", DB1 = "DB1", DB2 = "DB2",
            DB3a = "DB3a", DB3b = "DB3b", FMB = "FMB", OFFx = "OFFx")
gcol <- stats::setNames(vapply(grp, function(g) if (g %in% names(bc_key)) eye_col("bc_type", bc_key[[g]]) else eye_col("broad19", g), ""), grp)
regcol <- c(Periphery = eye_col("region", "periphery"), Macula = eye_col("region", "macula"))
pw_tab <- D[D$level == "pathway", ]
pw_sig_drawn <- pw_tab$feature[pw_tab$agree]                   # paired q < 0.05 and the object's side agrees
pw_not_drawn <- pw_tab$feature[!pw_tab$agree]
mac_side <- pw_tab$feature[pw_tab$agree & pw_tab$paired_direction == "macula"]
per_side <- pw_tab$feature[pw_tab$agree & pw_tab$paired_direction == "periphery"]
mac_side <- mac_side[order(-pw_tab$paired_effect[match(mac_side, pw_tab$feature)])]
per_side <- per_side[order(pw_tab$paired_effect[match(per_side, pw_tab$feature)])]
sig_order <- c(mac_side, per_side)
log$pathways <- list(sig_drawn = sig_order, not_drawn = pw_not_drawn)
cat("pathways drawn:", sig_order, "| not drawn:", pw_not_drawn, "\n")
pt <- 6   # base text size (pt): par(ps) of the svglite device = 6, so cex 1 = 6 pt

if ("a" %in% only) panel("a", {
  suppressPackageStartupMessages(library(plot3D))
  W <- PW[["a"]]; H <- PH[["a"]]
  role <- rt(file.path(N8D, "node_roles_paired_common.tsv")); gL15 <- unname(long_of[grp])
  r <- role[role$node %in% gL15 & as.logical(role$evaluable) %in% TRUE & is.finite(role$macula_mean) & is.finite(role$periphery_mean), ]
  stopifnot(setequal(unique(r$node), gL15), nrow(r) == 2 * length(gL15))
  ci <- rt(file.path(SRC, "Fig7a_role_difference_intervals.tsv")); stopifnot(nrow(ci) == 30, setequal(ci$node, gL15))
  ci <- merge(ci, r[, c("node", "direction", "effect", "q_BH")], by = c("node", "direction"), suffixes = c("", "_table"))
  stopifnot(nrow(ci) == 30, max(abs(ci$difference - ci$effect)) < 1e-9, max(abs(ci$q_BH - ci$q_BH_table)) < 1e-12)       # the prepared table is the paired table plus the intervals
  fa <- names(formals(netAnalysis_diff_signalingRole_scatter))
  args <- list(object = merged, color.use = unname(gcol), comparison = c(1, 2), do.label = FALSE, show.legend = FALSE, dot.size = 1.9, dot.alpha = 1, font.size = 5.6, font.size.title = 5.6)
  g <- suppressMessages(do.call(netAnalysis_diff_signalingRole_scatter, args[names(args) %in% fa]))
  df <- g$data; df$labels <- as.character(df$labels); df$node <- unname(long_of[df$labels]); stopifnot(identical(df$labels, grp))
  pick <- function(dirn, col) { z <- ci[ci$direction == dirn, ]; unname(stats::setNames(z[[col]], z$node)[df$node]) }
  for (dn_ in c("outgoing", "incoming")) for (cc in c("difference", "ci_low", "ci_high", "q_BH", "n_donors")) df[[paste(cc, dn_, sep = "_")]] <- pick(dn_, cc)
  dmax <- max(abs(df$x - df$difference_outgoing), abs(df$y - df$difference_incoming)); stopifnot(dmax < 1e-9)               # the function gives the paired differences of the table
  df$short <- df$labels; df$short[df$short == "Astrocyte"] <- "Astro"; df$col <- unname(gcol[df$labels])
  df <- df[order(-df$x), ]; n <- nrow(df)                                    # along the page: by the outgoing difference, largest first
  sq <- function(v) sign(v) * sqrt(abs(v)); BR <- c(-0.1, -0.05, -0.01, 0, 0.01, 0.05, 0.1)
  lim <- max(abs(unlist(df[, c("ci_low_outgoing", "ci_high_outgoing", "ci_low_incoming", "ci_high_incoming")]))) * 1.06; TL <- sq(lim); stopifnot(lim >= 0.1)
  ZF <- 5.1; zs <- function(v) ZF * sq(v) / TL                               # signed square root over the vertical axis (eight bipolar types lie within 0.01 of zero)
  darker <- function(hex, f = 0.85) { v <- grDevices::col2rgb(hex) * f / 255; grDevices::rgb(v[1, ], v[2, ], v[3, ]) }
  XS <- 1.75; xi <- seq_len(n) * XS; XL <- c(0.5 * XS - 0.35, (n + 0.5) * XS + 0.35); YR <- c(outgoing = 1.0, incoming = 2.4); YL <- c(0.45, 2.95); WX <- 0.42; WY <- 0.28
  PALE <- 0.32; CXT <- 5 / 6; AXC <- "#475569"; KT <- c("q < 0.05", "n.s.", "95% interval"); MMV <- NULL; PRJ <- NULL
  draw_a <- function() {
    par(family = "Arial", ps = 6, xpd = NA, mai = c(6.2, 5.8, 2.6, 0.6) / 25.4)        # persp() keeps a rim around the box inside this region: the numbers of the axis and the names of the rows stand in it
    plot3D::perspbox(x = XL, y = YL, z = c(-ZF, ZF), bty = "n", theta = 10, phi = 28, r = 1, d = 4, scale = FALSE, plot = FALSE, xlim = XL, ylim = YL, zlim = c(-ZF, ZF), box = FALSE, axes = FALSE)
    # the level plane of no difference: its outline and one line between neighbouring cell types
    gx <- c(XL[1], (seq_len(n - 1) + 0.5) * XS, XL[2])
    plot3D::segments3D(x0 = gx, y0 = rep(YL[1], n + 1), z0 = rep(0, n + 1), x1 = gx, y1 = rep(YL[2], n + 1), z1 = rep(0, n + 1), col = "#D8DEE9", lwd = 0.5, add = TRUE, plot = FALSE)
    plot3D::lines3D(x = c(XL[1], XL[2], XL[2], XL[1], XL[1]), y = c(YL[1], YL[1], YL[2], YL[2], YL[1]), z = rep(0, 5), col = "#94A3B8", lwd = 0.6, add = TRUE, plot = FALSE)
    for (dn_ in c("outgoing", "incoming")) {
      v <- df[[paste0("difference_", dn_)]]; lo <- df[[paste0("ci_low_", dn_)]]; hi <- df[[paste0("ci_high_", dn_)]]; sig <- df[[paste0("q_BH_", dn_)]] < 0.05; rw <- YR[[dn_]]
      plot3D::box3D(x0 = xi - WX, y0 = rep(rw - WY, n), z0 = pmin(0, zs(v)), x1 = xi + WX, y1 = rep(rw + WY, n), z1 = pmax(0, zs(v)), colvar = seq_len(n), col = ifelse(sig, df$col, blend_hex(df$col, PALE)),
                    border = "#2B3440", lwd = 0.5, colkey = FALSE, add = TRUE, plot = FALSE)
      plot3D::segments3D(x0 = xi, y0 = rep(rw, n), z0 = zs(lo), x1 = xi, y1 = rep(rw, n), z1 = zs(hi), col = "#111827", lwd = 0.8, add = TRUE, plot = FALSE)
    }
    pm <- plot3D::plotdev(); if (!is.matrix(pm)) pm <- plot3D::getplist()$mat
    tr <- function(x, y, z) { k <- max(length(x), length(y), length(z)); grDevices::trans3d(rep_len(x, k), rep_len(y, k), rep_len(z, k), pm) }
    dx <- function(mm) mm / 25.4 * diff(par("usr")[1:2]) / par("pin")[1]; dy <- function(mm) mm / 25.4 * diff(par("usr")[3:4]) / par("pin")[2]
    mmx <- function(u) grconvertX(u, "user", "inches") * 25.4; mmy <- function(u) grconvertY(u, "user", "inches") * 25.4
    ux <- function(mm) grconvertX(mm / 25.4, "inches", "user"); uy <- function(mm) grconvertY(mm / 25.4, "inches", "user")
    # vertical axis at the front left corner
    a0 <- tr(XL[1], YL[1], -ZF); a1 <- tr(XL[1], YL[1], ZF); segments(a0$x, a0$y, a1$x, a1$y, col = AXC, lwd = 0.75)
    q <- tr(XL[1], YL[1], zs(BR)); segments(q$x, q$y, q$x - dx(0.7), q$y, col = AXC, lwd = 0.5)
    text(q$x - dx(1.2), q$y, mns(format(BR, trim = TRUE, drop0trailing = TRUE)), adj = c(1, 0.5), cex = CXT, col = "#222222")
    q <- tr(XL[1], YL[1], 0); text(q$x - dx(8.2), q$y, "Role strength, macula − periphery", srt = 90, cex = 5.4 / 6, col = "#111111")
    # names of the rows at their right ends, names of the cell types under the front edge of the box
    q <- tr(XL[2], YR, 0); text(q$x + dx(1.3), q$y, c("Outgoing", "Incoming"), adj = c(0, 0.5), cex = CXT, col = "#222222")
    q <- tr(xi, YL[1], -ZF); text(q$x + dx(0.4), q$y - dy(1.6), df$short, srt = 50, adj = c(1, 0.5), cex = CXT, col = darker(df$col))
    # key along the top: a full and a pale column end, and the interval line
    kw <- c(2.6 + text_w(KT[1], 5) + 3.2, 2.6 + text_w(KT[2], 5) + 3.2, 4.0 + text_w(KT[3], 5)); kx <- W - 1.0 - sum(kw); ky <- H - 2.0; x1 <- kx; x2 <- x1 + kw[1]; x3 <- x2 + kw[2]
    rect(ux(c(x1, x2)), uy(ky - 0.8), ux(c(x1, x2) + 1.7), uy(ky + 0.8), col = c("#7A828C", blend_hex("#7A828C", PALE)), border = "#2B3440", lwd = 0.5)
    segments(ux(x3 + 0.2), uy(ky), ux(x3 + 2.8), uy(ky), col = "#111827", lwd = 0.8)
    text(ux(c(x1 + 2.6, x2 + 2.6, x3 + 4.0)), uy(ky), KT, adj = c(0, 0.5), cex = CXT, col = "#222222")
    PRJ <<- list(pmat = pm, usr = par("usr"), plot_region_mm = c(grconvertX(par("usr")[1:2], "user", "inches"), grconvertY(par("usr")[3:4], "user", "inches")) * 25.4)
    o0 <- tr(XL[1], YL[1], 0); MMV <<- c(plane_width = mmx(tr(XL[2], YL[1], 0)$x) - mmx(o0$x), half_height = mmy(a1$y) - mmy(o0$y), key_x0 = kx, axis_x = mmx(o0$x), right_end = mmx(tr(XL[2], YR[["incoming"]], 0)$x))
  }
  out <- data.frame(node = df$node, label = df$short, place_along_the_page = seq_len(n), outgoing_difference = df$x, outgoing_ci_low = df$ci_low_outgoing, outgoing_ci_high = df$ci_high_outgoing, outgoing_q = df$q_BH_outgoing,
                    outgoing_donors = df$n_donors_outgoing, incoming_difference = df$y, incoming_ci_low = df$ci_low_incoming, incoming_ci_high = df$ci_high_incoming, incoming_q = df$q_BH_incoming,
                    incoming_donors = df$n_donors_incoming, colour = df$col, outgoing_height_share = zs(df$x) / ZF, incoming_height_share = zs(df$y) / ZF)
  wtsv(out, "7a_role_difference.tsv")
  sig_o <- df$q_BH_outgoing < 0.05; sig_i <- df$q_BH_incoming < 0.05
  save_r_panel(draw_a, "Fig7a", W, H, OUT, pointsize = pt, legend_boxes_mm = list(c(W - 50, 0.6, W - 0.6, 3.6)),
               provenance = prov("panel a"))
  pj <- file.path(SRC, "Fig7a_projection.json"); jsonlite::write_json(c(PRJ, list(panel_mm = c(W, H), XS = XS, XL = XL, YL = YL, rows = as.list(YR), half_width = WX, half_depth = WY, ZF = ZF, TL = TL, ticks = BR, pale = PALE,
                                                                                 note = "page place of a point (x, y, z) of the box: (x, y, z, 1) %*% pmat -> (u, v) = first two / fourth; mm from the left = r[1] + (u - usr[1]) / (usr[2] - usr[1]) * (r[2] - r[1]), mm from the bottom = r[3] + (v - usr[3]) / (usr[4] - usr[3]) * (r[4] - r[3]), r = plot_region_mm; height of a difference d: z = ZF * sign(d) * sqrt(abs(d)) / TL")),
                                                 paste0(pj, ".tmp"), auto_unbox = TRUE, digits = NA, pretty = TRUE); stopifnot(file.rename(paste0(pj, ".tmp"), pj))
  cat("7a geometry (mm):", paste(names(MMV), round(MMV, 1), collapse = "  "), "| order:", paste(df$short, collapse = " "), "\n")
  log$a <- list(n_nodes = nrow(df), nodes = df$short, tests = 30L, q_below_005 = sum(sig_o) + sum(sig_i), intervals_excluding_0 = sum(ci$ci_low > 0 | ci$ci_high < 0), function_vs_table = dmax, geometry_mm = as.list(MMV))
})

if ("b" %in% only) panel("b", {
  W <- PW[["b"]]; H <- PH[["b"]]
  ne8 <- rt(file.path(N8D, "network_paired_edges_common.tsv")); top8 <- ne8[as.logical(ne8$main_top40) %in% TRUE, ]
  stopifnot(nrow(top8) == 40, all(top8$source %in% long_of[grp]), all(top8$target %in% long_of[grp]), all(as.logical(top8$evaluable) %in% TRUE), all(top8$n_donors >= 5),
            max(abs(top8$diff - (top8$macula_mean - top8$periphery_mean))) < 1e-12, min(top8$abs_diff) >= max(ne8$abs_diff[!(as.logical(ne8$main_top40) %in% TRUE) & as.logical(ne8$evaluable) %in% TRUE & !(as.logical(ne8$untyped) %in% TRUE)]))
  ED <- data.frame(from = unname(short_of[top8$source]), to = unname(short_of[top8$target]), diff = top8$diff, n_donors = top8$n_donors, stringsAsFactors = FALSE)
  ED <- ED[order(abs(ED$diff)), ]; rownames(ED) <- NULL; ne <- nrow(ED)                    # the largest differences are drawn last, on top
  LIN <- list(Rod = "Rod", Cone = "Cone", Horizontal = "HC", `Rod bipolar` = "RB", `ON cone bipolar` = c("DB4", "IMB", "GB"), `OFF cone bipolar` = c("DB1", "DB2", "DB3a", "DB3b", "FMB"),
              Amacrine = "AC", `Müller glia` = "MG", Astrocyte = "Astrocyte")
  stopifnot(setequal(unlist(LIN), grp), !anyDuplicated(unlist(LIN)))
  BG <- "#070A14"; TXT <- "#EEF2FB"; RING <- "#EEF3FF"; FR_EDGE <- "#EAF7FF"; FR_GLOW <- "#4FC3FF"; SUB <- "#CFD8EC"
  LUM <- c(Macula = "#FF8A65", Periphery = "#4FC3F7")                                      # the two regions on the dark ground: light forms of the red and the blue of the region colours
  on <- function(col, a, bg = BG) blend_hex(col, a, bg)
  center_arc <- function(x0,y0,x1,y1, pull=0.55, eps=0.04, npt=46, i0=0, i1=0){
    dx<-x1-x0; dy<-y1-y0; L<-sqrt(dx^2+dy^2); if(L==0) L<-1e-6; ux<-dx/L; uy<-dy/L
    x0<-x0+ux*i0; y0<-y0+uy*i0; x1<-x1-ux*i1; y1<-y1-uy*i1
    mx<-(x0+x1)/2; my<-(y0+y1)/2
    cx<-mx*(1-pull) - uy*eps*L; cy<-my*(1-pull) + ux*eps*L
    t<-seq(0,1,length.out=npt)
    data.frame(x=(1-t)^2*x0+2*(1-t)*t*cx+t^2*x1, y=(1-t)^2*y0+2*(1-t)*t*cy+t^2*y1) }
  poly_df <- function(x0,y0,r,shape){
    if(shape=="state"){ a<-seq(0,2*pi,length.out=5)+pi/2 }              # diamond
    else if(shape=="region-variant"){ a<-seq(0,2*pi,length.out=5)+pi/4 } # square
    else { a<-seq(0,2*pi,length.out=49) }                               # circle (subtype)
    rr <- if(shape=="state") r*1.20 else if(shape=="region-variant") r*1.08 else r
    data.frame(x=x0+rr*cos(a), y=y0+rr*sin(a)) }
  nL <- length(LIN); ang <- pi / 2 - 2 * pi * (seq_len(nL) - 1) / nL; rin <- 0.62; rout <- 1.34; RN <- 0.058
  nd <- do.call(rbind, lapply(seq_len(nL), function(li) { k <- length(LIN[[li]]); rr <- if (k == 1) (rin + rout) / 2 else seq(rin - 0.16, rout - 0.16, length.out = k)      # a group of several cell types: the same length of spoke, 0.16 nearer to the centre, so that its outermost node keeps clear of the corner and its name
    ax <- cos(ang[li]); ay <- sin(ang[li]); zig <- (((seq_len(k) - 1) %% 2) * 2 - 1) * ifelse(k > 1, 0.055, 0)                                      # source: 0.022; here 0.055, so that the names of neighbouring nodes stand on alternate sides
    data.frame(id = LIN[[li]], lineage = names(LIN)[li], x = rr * ax - zig * ay, y = rr * ay + zig * ax, stringsAsFactors = FALSE) }))
  nd$col <- unname(gcol[nd$id]); nd$r <- RN; rownames(nd) <- nd$id
  rpoly <- rout + 0.085; vx <- rpoly * cos(ang); vy <- rpoly * sin(ang)
  # ---- the card and the scale: units of the source -> mm
  CARD <- c(0.7, 0.7, W - 0.7, H - 3.9); KEYH <- 7.2                                       # the strip above the card stays white: the panel letter stands there
  FSV <- 5.4; vlab <- names(LIN); vw <- text_w(vlab, FSV, "bold")
  U <- min((CARD[3] - CARD[1] - 2.0) / 2 / (rpoly + 0.02), (CARD[4] - CARD[2] - KEYH - 2 * 3.4) / 2 / rpoly)      # horizontally the corners reach the card; vertically a line of text stays free above and below
  for (it in 1:40) {                                                                       # the class names beside the corners must end inside the card
    hj <- ifelse(cos(ang) > 0.3, 0, ifelse(cos(ang) < -0.3, 1, 0.5)); lx <- W / 2 + U * (rpoly + 0.10) * cos(ang); x0 <- lx - hj * vw; x1 <- x0 + vw
    if (min(x0) >= CARD[1] + 0.8 && max(x1) <= CARD[3] - 0.8) break; U <- U * 0.985 }
  CXm <- W / 2; CYm <- CARD[2] + KEYH + (CARD[4] - CARD[2] - KEYH) / 2
  mx <- function(v) CXm + U * v; my <- function(v) CYm + U * v
  hj <- ifelse(cos(ang) > 0.3, 0, ifelse(cos(ang) < -0.3, 1, 0.5)); VL <- data.frame(lab = vlab, x = mx((rpoly + 0.10) * cos(ang)), y = my((rpoly + 0.10) * sin(ang)) + ifelse(abs(cos(ang)) <= 0.3, sign(sin(ang)) * 1.5, 0), hj = hj)
  stopifnot(min(VL$y) - 1.2 > CARD[2] + KEYH - 0.5, max(VL$y) + 1.2 < CARD[4])
  wmax <- max(abs(ED$diff)); lwf <- function(v) 0.20 + (abs(v) / wmax)^0.9 * 1.05          # line width in mm
  arcs <- lapply(seq_len(ne), function(k) { a <- nd[ED$from[k], ]; b <- nd[ED$to[k], ]
    if (ED$from[k] != ED$to[k]) center_arc(a$x, a$y, b$x, b$y, pull = 0.58, eps = 0.045, npt = 48, i0 = a$r * 0.9, i1 = b$r * 2.0)
    else { rl <- 0.085; th0 <- atan2(a$y, a$x); cx <- a$x + (a$r + rl * 0.80) * cos(th0); cy <- a$y + (a$r + rl * 0.80) * sin(th0); t <- th0 + pi + seq(0.55, 2 * pi - 0.95, length.out = 48)
      data.frame(x = cx + rl * cos(t), y = cy + rl * sin(t)) } })
  ed <- do.call(rbind, lapply(seq_len(ne), function(k) data.frame(x = mx(arcs[[k]]$x), y = my(arcs[[k]]$y), eid = k)))
  ED$side <- ifelse(ED$diff > 0, "Macula", "Periphery"); ED$lw <- lwf(ED$diff); ED$col <- unname(LUM[ED$side]); ED$glow <- on(ED$col, 0.30); ED$loop <- ED$from == ED$to
  ah <- do.call(rbind, lapply(split(ed, ed$eid), function(d) d[(nrow(d) - 1):nrow(d), ]))
  circ <- function(x, y, r, id) { d <- poly_df(x, y, r, "subtype"); d$id <- id; d }
  shp <- do.call(rbind, lapply(seq_len(nrow(nd)), function(i) circ(mx(nd$x[i]), my(nd$y[i]), U * nd$r[i], nd$id[i])))
  GM <- c(1.9, 1.5, 1.2); GA <- c(0.15, 0.2775, 0.3859)                                    # three rings of transparency 0.15 over one another = these shares of the colour over the ground
  glow <- do.call(rbind, lapply(seq_len(nrow(nd)), function(i) do.call(rbind, lapply(seq_along(GM), function(m) { d <- circ(mx(nd$x[i]), my(nd$y[i]), U * nd$r[i] * GM[m], paste(nd$id[i], m)); d$fill <- on(nd$col[i], GA[m]); d$ord <- m; d }))))
  deca <- data.frame(x = mx(c(vx, vx[1])), y = my(c(vy, vy[1])))
  F1 <- on(FR_GLOW, 0.10); F2 <- on(FR_GLOW, 0.20, F1); F3 <- on(FR_GLOW, 0.45, F2)       # the three glows of the frame, one over the other
  cg <- do.call(rbind, lapply(seq_len(nL), function(v) do.call(rbind, lapply(1:3, function(m) { d <- circ(mx(vx[v]), my(vy[v]), U * 0.024 * c(2.8, 1.9, 1.35)[m], paste(v, m)); d$ord <- m; d }))))
  CG <- c(on(FR_GLOW, 0.18, F3), on(FR_GLOW, 0.3276, F3), on(FR_GLOW, 0.4486, F3)); cdot <- do.call(rbind, lapply(seq_len(nL), function(v) circ(mx(vx[v]), my(vy[v]), U * 0.024, v)))
  # ---- names of the cell types beside their nodes (a class with one cell type whose name is the name of the class carries none)
  NL <- nd[!(nd$id %in% c("Rod", "Cone")), ]; NL$lab <- ifelse(NL$id == "Astrocyte", "Astro", NL$id)
  body_ob <- function(ks) if (!length(ks)) NULL else do.call(rbind, lapply(ks, function(k) { d <- ed[ed$eid == k, ]; n2 <- max(2, ceiling(sum(sqrt(diff(d$x)^2 + diff(d$y)^2)) / 0.35)); i <- unique(round(seq(1, nrow(d), length.out = min(nrow(d), n2))))
                                                              data.frame(x = d$x[i], y = d$y[i], r = ED$lw[k] * 1.3 + 0.25, own = 0L, free = TRUE) }))
  head_ob <- do.call(rbind, lapply(seq_len(ne), function(k) { d <- ed[ed$eid == k, ]; e <- d[nrow(d), ]; L <- 0.7 + 0.5 * ED$lw[k]; i <- which(sqrt((d$x - e$x)^2 + (d$y - e$y)^2) <= L + 0.3)
                                                               data.frame(x = d$x[i], y = d$y[i], r = 0.5 * L + 0.1, own = 0L, free = TRUE) }))
  fix_ob <- rbind(head_ob,
                  data.frame(x = mx(nd$x[nd$id %in% c("Rod", "Cone")]), y = my(nd$y[nd$id %in% c("Rod", "Cone")]), r = U * RN * 1.9, own = 0L, free = FALSE),
                  do.call(rbind, lapply(seq_len(nL), function(v) { j <- if (v == nL) 1 else v + 1; t <- seq(0, 1, length.out = 60); data.frame(x = mx(vx[v] + t * (vx[j] - vx[v])), y = my(vy[v] + t * (vy[j] - vy[v])), r = 1.5, own = 0L, free = TRUE) })))
  vr <- data.frame(x0 = VL$x - VL$hj * vw - 0.5, x1 = VL$x + (1 - VL$hj) * vw + 0.5, y0 = VL$y - 1.4, y1 = VL$y + 1.4)                        # the class names: no name of a cell type on them
  NW <- text_w(NL$lab, 5.0); NR <- rep(U * RN * 1.55, nrow(NL)); PLT <- 0.35; XLM <- c(CARD[1] + 1, CARD[3] - 1); YLM <- c(CARD[2] + KEYH, CARD[4] - 1)      # PLT: a plate reaches this far beyond the box of its name
  ROUNDS <- list(off_every_arrow = seq_len(ne), off_the_wider_arrows = which(ED$lw >= stats::median(ED$lw)), beside_the_node = integer(0))
  multi <- NL$lineage %in% names(LIN)[lengths(LIN) > 1]                                                                                    # the cell types that share a spoke stand close together: their names choose first
  pl <- NULL; placed <- integer(0); NL$round <- NA_character_; NL$ambiguous <- FALSE
  for (stage in list(which(multi), which(!multi))) {
    todo <- stage
    for (rn in names(ROUNDS)) {
      if (!length(todo)) break
      first <- rn == names(ROUNDS)[1]; last <- rn == names(ROUNDS)[length(ROUNDS)]
      oth <- setdiff(seq_len(nrow(NL)), todo); rc_ <- vr
      cc_ <- rbind(body_ob(ROUNDS[[rn]]), fix_ob, data.frame(x = mx(NL$x[oth]), y = my(NL$y[oth]), r = NR[oth], own = 0L, free = FALSE))                 # the nodes of all other cell types
      if (length(placed)) {
        rc_ <- rbind(rc_, data.frame(x0 = pl$x0[placed] - PLT, x1 = pl$x1[placed] + PLT, y0 = pl$y0[placed] - PLT, y1 = pl$y1[placed] + PLT))
        ldn <- placed[pl$lead[placed]]
        if (length(ldn)) cc_ <- rbind(cc_, do.call(rbind, lapply(ldn, function(j) { t <- seq(0, 1, length.out = 14); data.frame(x = pl$lx0[j] + t * (pl$lx1[j] - pl$lx0[j]), y = pl$ly0[j] + t * (pl$ly1[j] - pl$ly0[j]), r = 0.2, own = 0L, free = TRUE) })))
      }
      p_ <- suppressMessages(place_point_labels(mx(NL$x[todo]), my(NL$y[todo]), NW[todo] + (if (first) 0 else 2 * PLT), 1.9 + (if (first) 0 else 2 * PLT - 0.2), NR[todo], XLM, YLM, circles = cc_, rects = rc_,
                                                dists = if (first) c(0.15, 0.5, 0.9, 1.4, 2.0, 2.8, 3.8, 5.0, 6.5) else c(0.15, 0.45, 0.8, 1.2, 1.7, 2.3, 3.0, 3.8), lead_min = 1.6,
                                                prefer = c("E", "W", "N", "S", "NE", "SE", "NW", "SW"), amb_w = if (first) 2.5 else 10))
      if (is.null(pl)) { pl <- p_[rep(1L, nrow(NL)), ]; rownames(pl) <- NULL; pl[] <- lapply(pl, function(v) { v[] <- NA; v }) }
      pl[todo, ] <- p_
      ok <- p_$hard == 0 & (last | !(p_$ambiguous %in% TRUE)); NL$round[todo[ok]] <- rn; NL$ambiguous[todo[ok]] <- p_$ambiguous[ok] %in% TRUE; placed <- c(placed, todo[ok]); todo <- todo[!ok]
    }
    if (length(todo)) stop("7b: no place for the name(s) ", paste(NL$lab[todo], collapse = ", "))
  }
  stopifnot(!anyNA(pl$cx), setequal(placed, seq_len(nrow(NL))))
  cat("7b names:", paste(sprintf("%s (%s%s, %s)", NL$lab, NL$round, ifelse(NL$ambiguous, ", another node as near", ""), pl$pos), collapse = "; "), "\n")
  NL$tx <- pl$cx; NL$ty <- pl$cy; ld <- pl[pl$lead, , drop = FALSE]
  onp <- which(NL$round != "off_every_arrow")                                                                                             # names on a plate; the box placed for them already holds the plate
  rcr <- function(x0, y0, x1, y1, r, id) { a <- seq(0, pi / 2, length.out = 7); data.frame(x = c(x1 - r + r * cos(a), x0 + r - r * sin(a), x0 + r - r * cos(a), x1 - r + r * sin(a)),
                                                                                            y = c(y1 - r + r * sin(a), y1 - r + r * cos(a), y0 + r - r * sin(a), y0 + r - r * cos(a)), id = id) }
  plates <- if (length(onp)) do.call(rbind, lapply(onp, function(i) rcr(pl$x0[i], pl$y0[i], pl$x1[i], pl$y1[i], 0.7, NL$id[i]))) else NULL
  rr <- 1.2; rc <- function(x0, y0, x1, y1) { a <- seq(0, pi / 2, length.out = 9); data.frame(x = c(x1 - rr + rr * cos(a), x0 + rr - rr * sin(a), x0 + rr - rr * cos(a), x1 - rr + rr * sin(a)),
                                                                                             y = c(y1 - rr + rr * sin(a), y1 - rr + rr * cos(a), y0 + rr - rr * sin(a), y0 + rr - rr * cos(a))) }
  KY <- CARD[2] + c(4.9, 2.4); KX <- CARD[1] + 3.0; k2 <- KX + 6.2 + text_w("Stronger in macula", 5.0) + 5.0
  KTX <- c("Stronger in macula", "Stronger in periphery", sprintf("Width: |difference of donor-mean relative strength|, %d largest", ne))
  stopifnot(k2 + 6.2 + text_w(KTX[2], 5.0) <= CARD[3] - 1, KX + text_w(KTX[3], 5.0) <= CARD[3] - 1)
  pb <- mm_canvas(W, H) +
    geom_polygon(data = rc(CARD[1], CARD[2], CARD[3], CARD[4]), aes(x, y), fill = BG, colour = NA) +
    geom_path(data = deca, aes(x, y), colour = F1, linewidth = 2.5, lineend = "round", linejoin = "round") +
    geom_path(data = deca, aes(x, y), colour = F2, linewidth = 1.35, lineend = "round", linejoin = "round") +
    geom_path(data = deca, aes(x, y), colour = F3, linewidth = 0.72, lineend = "round", linejoin = "round") +
    geom_path(data = deca, aes(x, y), colour = on(FR_EDGE, 0.95, F3), linewidth = 0.38, lineend = "round", linejoin = "round")
  for (m in 1:3) pb <- pb + geom_polygon(data = cg[cg$ord == m, ], aes(x, y, group = id), fill = CG[m], colour = NA)
  pb <- pb + geom_polygon(data = cdot, aes(x, y, group = id), fill = FR_EDGE, colour = FR_GLOW, linewidth = 0.2)
  for (k in seq_len(ne)) pb <- pb + geom_path(data = ed[ed$eid == k, ], aes(x, y), colour = ED$glow[k], linewidth = ED$lw[k] * 2.6, lineend = "round")
  for (k in seq_len(ne)) pb <- pb + geom_path(data = ed[ed$eid == k, ], aes(x, y), colour = ED$col[k], linewidth = ED$lw[k], lineend = "round") +
    geom_path(data = ah[ah$eid == k, ], aes(x, y), colour = ED$col[k], linewidth = ED$lw[k], arrow = grid::arrow(type = "closed", length = unit(0.7 + 0.5 * ED$lw[k], "mm"), angle = 26), lineend = "round", linejoin = "mitre")
  for (m in seq_along(GM)) pb <- pb + geom_polygon(data = glow[glow$ord == m, ], aes(x, y, group = id), fill = glow[glow$ord == m, ]$fill, colour = NA)
  pb <- pb + geom_polygon(data = shp, aes(x, y, group = id), fill = unname(gcol[shp$id]), colour = RING, linewidth = 0.3) +
    (if (!is.null(plates)) geom_polygon(data = plates, aes(x, y, group = id), fill = BG, colour = NA)) +
    (if (nrow(ld)) geom_segment(data = ld, aes(x = lx0, y = ly0, xend = lx1, yend = ly1), colour = "#79859E", linewidth = 0.18)) +
    geom_text(data = NL, aes(tx, ty, label = lab), colour = TXT, family = "Arial", size = 5.0 / .pt) +
    geom_text(data = VL, aes(x, y, label = lab, hjust = hj), colour = TXT, family = "Arial", fontface = "bold", size = FSV / .pt, vjust = 0.5) +
    annotate("segment", x = c(KX, k2), xend = c(KX, k2) + 5.0, y = KY[1], yend = KY[1], colour = unname(LUM), linewidth = 0.8, lineend = "round") +
    annotate("text", x = c(KX, k2) + 6.2, y = KY[1], label = KTX[1:2], hjust = 0, vjust = 0.5, colour = TXT, family = "Arial", size = 5.0 / .pt) +
    annotate("text", x = KX, y = KY[2], label = KTX[3], hjust = 0, vjust = 0.5, colour = SUB, family = "Arial", size = 5.0 / .pt)
  wtsv(data.frame(source = ED$from, target = ED$to, diff_macula_minus_periphery = ED$diff, donors = ED$n_donors, stronger_in = ED$side, line_width_mm = round(ED$lw, 4), colour = ED$col, loop = ED$loop), "7b_edges_drawn.tsv")
  wtsv(data.frame(cell_type = nd$id, corner = nd$lineage, x_mm = round(mx(nd$x), 4), y_mm_from_top = round(H - my(nd$y), 4), radius_mm = round(U * nd$r, 4), colour = nd$col,
                  connections_from = as.integer(table(factor(ED$from, nd$id))), connections_to = as.integer(table(factor(ED$to, nd$id)))), "7b_nodes_drawn.tsv")
  log$b <- list(n_edges_drawn = ne, n_edges_total = nrow(ne8), equals_main_top40 = TRUE, n_macula = sum(ED$diff > 0), n_periphery = sum(ED$diff < 0), loops = ED$from[ED$loop], mm_per_unit = U,
                n_pairs_evaluable_15 = sum(as.logical(ne8$evaluable) %in% TRUE & ne8$source %in% long_of[grp] & ne8$target %in% long_of[grp]), names_on_a_plate = NL$lab[onp], name_rounds = as.list(stats::setNames(NL$round, NL$lab)), names_with_another_node_as_near = NL$lab[NL$ambiguous])
  save_r_panel(pb, "Fig7b", W, H, OUT, pointsize = pt, legend_boxes_mm = list(c(CARD[1] + 1, H - (CARD[2] + KEYH), CARD[3] - 1, H - CARD[2] - 0.5)),
               provenance = prov("panel b"))
})

# ---------------------------------------------------------------- c  rankNet stacked comparison on the PPu objects
if ("c" %in% only) panel("c", {
  W <- PW[["c"]]; H <- PH[["c"]]
  testable <- ps$feature[ps$n_nonzero_differences >= 10]
  not_tested <- setdiff(ps$feature, testable)
  pw_c <- setdiff(testable, pw_not_drawn)
  stopifnot(length(testable) == 23, length(pw_sig_drawn) == 9)
  gc_ <- rankNet(merged_rank, mode = "comparison", measure = "weight", stacked = TRUE, do.stat = FALSE, comparison = c(1, 2),
                 color.use = unname(regcol[c("Periphery", "Macula")]), font.size = pt, signaling = pw_c, bar.w = 0.75, do.flip = FALSE)
  lev0 <- levels(droplevels(gc_$data$name))
  lev <- as.character(ggplot2::ggplot_build(gc_)$layout$panel_params[[1]]$x$get_labels())      # the names as they stand along the axis, from left to right
  stopifnot(length(lev) == length(lev0), setequal(lev, lev0), !anyDuplicated(lev))
  cat("7c names along the axis:", lev, "| levels of the data:", lev0, "\n")
  sig <- lev %in% pw_sig_drawn
  side_col <- ifelse(pw_tab$paired_direction[match(lev, pw_tab$feature)] == "macula", regcol[["Macula"]], regcol[["Periphery"]])
  name_col <- ifelse(sig, side_col, "#000000"); name_face <- ifelse(sig, "bold", "plain")
  gc_ <- gc_ + theme(axis.text.x = element_text(face = name_face, colour = name_col, size = pt, family = "Arial", angle = 90, hjust = 1, vjust = 0.5),
                     axis.text.y = element_text(size = pt, family = "Arial", angle = 0, hjust = 1, colour = "#000000"),
                     axis.title.y = element_text(size = pt, family = "Arial"), axis.title.x = element_blank(),
                     axis.line = element_line(linewidth = 0.25), axis.ticks = element_line(linewidth = 0.25),
                     legend.position = "top", legend.location = "plot", legend.justification = "center",
                     legend.text = element_text(size = pt, family = "Arial"), legend.key.size = unit(2.4, "mm"),
                     legend.key.spacing.x = unit(1.2, "mm"), legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1, "mm"),
                     text = element_text(family = "Arial"), plot.margin = margin(3, 1.0, 0.4, 0.6, "mm")) +
         scale_y_continuous(breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1"), expand = c(0, 0))
  save_r_panel(gc_, "Fig7c", W, H, OUT, pointsize = pt,
               provenance = prov("panel c"))
  d_c <- gc_$data
  wtsv(d_c[, intersect(c("name", "group", "contribution", "contribution.scaled", "contribution.relative.1"), colnames(d_c))], "7c_ranknet_data.tsv")
  wtsv(data.frame(pathway = lev, place_from_left = seq_along(lev), bold = sig, stronger_in = pw_tab$paired_direction[match(lev, pw_tab$feature)],
                  paired_q = pw_tab$q_BH[match(lev, pw_tab$feature)], name_colour = unname(name_col)), "7c_pathway_marks.tsv")
  log$c <- list(n_pathways = length(lev), bold = lev[sig], not_tested = not_tested)
})

if ("d" %in% only) panel("d", {
  W <- PW[["d"]]; H <- PH[["d"]]
  np <- length(sig_order); ng <- length(grp); stopifnot(np == 9, ng == 15, length(mac_side) == 7, length(per_side) == 2)
  cw <- 4.9; rh <- 3.2; LEG_W <- 14.5
  MAGMA <- viridisLite::viridis(64, option = "A"); ramp <- circlize::colorRamp2(seq(0, 1, length.out = 64), MAGMA)
  pr <- rt(file.path(N8D, "pathway_node_roles_paired_common.tsv")); pr <- pr[pr$node %in% long_of[grp] & pr$pathway %in% sig_order, ]
  stopifnot(!anyDuplicated(pr[, c("pathway", "node", "direction")]), all(pr$direction %in% c("outgoing", "incoming")))
  side <- stats::setNames(ifelse(sig_order %in% mac_side, "Macula", "Periphery"), sig_order)
  val <- function(pw, dirn) { z <- pr[pr$pathway == pw & pr$direction == dirn, ]; v <- stats::setNames(rep(0, ng), grp); v[unname(short_of[z$node])] <- z[[if (side[[pw]] == "Macula") "macula_mean" else "periphery_mean"]]; v[!is.finite(v)] <- 0; v }
  centr <- lapply(stats::setNames(sig_order, sig_order), function(pw) list(outdeg = val(pw, "outgoing"), indeg = val(pw, "incoming")))
  stopifnot(all(vapply(centr, function(z) max(z$outdeg) > 0 && max(z$indeg) > 0, TRUE)))
  if (!methods::isClass("EyeRoles")) methods::setClass("EyeRoles", representation(netP = "list", idents = "factor"))      # the two slots that the function reads
  obj <- methods::new("EyeRoles", netP = list(centr = centr), idents = factor(grp, levels = grp))
  # signalingRole_heatmap_eye(): netAnalysis_signalingRole_heatmap of CellChat 2.2.0.9001 (distributed under the GNU General Public License, version 3)
  # with further arguments (col_fun, show_column_names, row_title, bars, strip, left_annotation, zero_na); the adapted function stays under that licence
  signalingRole_heatmap_eye <- function(object, signaling = NULL, pattern = c("outgoing", "incoming","all"), slot.name = "netP",
                                        color.use = NULL, color.heatmap = "BuGn", title = NULL,
                                        width = 10, height = 8, ylim.top = NULL, ylim.right = NULL, font.size = 8, font.size.title = 10, cluster.rows = FALSE, cluster.cols = FALSE,
                                        col_fun = NULL, show_column_names = TRUE, row_title = character(0), bars = TRUE, strip = TRUE, left_annotation = NULL, zero_na = TRUE){
    pattern <- match.arg(pattern)
    if (length(slot(object, slot.name)$centr) == 0) {
      stop("Please run `netAnalysis_computeCentrality` to compute the network centrality scores! ")
    }
    centr <- slot(object, slot.name)$centr
    outgoing <- matrix(0, nrow = nlevels(object@idents), ncol = length(centr))
    incoming <- matrix(0, nrow = nlevels(object@idents), ncol = length(centr))
    dimnames(outgoing) <- list(levels(object@idents), names(centr))
    dimnames(incoming) <- dimnames(outgoing)
    for (i in 1:length(centr)) {
      outgoing[,i] <- centr[[i]]$outdeg
      incoming[,i] <- centr[[i]]$indeg
    }
    if (pattern == "outgoing") {
      mat <- t(outgoing)
      legend.name <- "Outgoing"
    } else if (pattern == "incoming") {
      mat <- t(incoming)
      legend.name <- "Incoming"
    } else if (pattern == "all") {
      mat <- t(outgoing+ incoming)
      legend.name <- "Overall"
    }
    if (is.null(title)) {
      title <- paste0(legend.name, " signaling patterns")
    } else {
      title <- title
    }
    if (!is.null(signaling)) {
      mat1 <- mat[rownames(mat) %in% signaling, , drop = FALSE]
      mat <- matrix(0, nrow = length(signaling), ncol = ncol(mat))
      idx <- match(rownames(mat1), signaling)
      mat[idx[!is.na(idx)], ] <- mat1
      dimnames(mat) <- list(signaling, colnames(mat1))
    }
    mat.ori <- mat
    mat <- sweep(mat, 1L, apply(mat, 1, max), '/', check.margin = FALSE)
    if (zero_na) mat[mat == 0] <- NA
    if (is.null(color.use)) {
      color.use <- scPalette(length(colnames(mat)))
    }
    color.heatmap.use = if (is.null(col_fun)) grDevices::colorRampPalette((RColorBrewer::brewer.pal(n = 9, name = color.heatmap)))(100) else col_fun
    df<- data.frame(group = colnames(mat)); rownames(df) <- colnames(mat)
    names(color.use) <- colnames(mat)
    col_annotation <- HeatmapAnnotation(df = df, col = list(group = color.use),which = "column",
                                        show_legend = FALSE, show_annotation_name = FALSE,
                                        simple_anno_size = grid::unit(0.2, "cm"))
    tick2 <- function(v) { m <- max(v, na.rm = TRUE); if (!is.finite(m) || m <= 0) return(0); e <- 10^floor(log10(m)); c(0, floor(m / e) * e) }
    ha2 = HeatmapAnnotation(Strength = anno_barplot(colSums(mat.ori), border = FALSE,gp = gpar(fill = color.use, col=color.use),add_numbers=FALSE,ylim = ylim.top,
                                                    axis_param = list(gp = gpar(fontsize = font.size), at = tick2(colSums(mat.ori))), height = unit(6, "mm")), show_annotation_name = FALSE)
    pSum <- rowSums(mat.ori)
    pSum.original <- pSum
    pSum <- -1/log(pSum)
    pSum[is.na(pSum)] <- 0
    idx1 <- which(is.infinite(pSum) | pSum < 0)
    if (length(idx1) > 0) {
      values.assign <- seq(max(pSum)*1.1, max(pSum)*1.5, length.out = length(idx1))
      position <- sort(pSum.original[idx1], index.return = TRUE)$ix
      pSum[idx1] <- values.assign[match(1:length(idx1), position)]
    }
    ha1 = rowAnnotation(Strength = anno_barplot(pSum, border = FALSE, add_numbers=FALSE,ylim = ylim.right,
                                                axis_param = list(gp = gpar(fontsize = font.size), at = tick2(pSum)), width = unit(8, "mm")), show_annotation_name = FALSE)
    if (min(mat, na.rm = T) == max(mat, na.rm = T)) {
      legend.break <- max(mat, na.rm = T)
    } else {
      legend.break <- c(round(min(mat, na.rm = T), digits = 1), round(max(mat, na.rm = T), digits = 1))
    }
    ht1 = Heatmap(mat, col = color.heatmap.use, na_col = "white", name = paste("Relative strength", pattern),
                  bottom_annotation = if (strip) col_annotation else NULL, top_annotation = if (bars) ha2 else NULL, right_annotation = if (bars) ha1 else NULL,
                  left_annotation = left_annotation, rect_gp = gpar(col = "#FFFFFF", lwd = 0.5),
                  cluster_rows = cluster.rows,cluster_columns = cluster.rows,
                  row_names_side = "left",row_names_rot = 0,row_names_gp = gpar(fontsize = font.size),column_names_gp = gpar(fontsize = font.size),
                  width = unit(width, "cm"), height = unit(height, "cm"),
                  column_title = title,column_title_gp = gpar(fontsize = font.size.title),column_names_rot = 90,
                  show_column_names = show_column_names, show_heatmap_legend = FALSE,
                  row_title = row_title, row_title_gp = gpar(fontsize = font.size.title), row_title_side = "left",
                  heatmap_legend_param = list(title_gp = gpar(fontsize = font.size, fontface = "plain"),title_position = "leftcenter-rot",
                                              border = NA, at = legend.break,
                                              legend_height = unit(12, "mm"),labels_gp = gpar(fontsize = font.size),grid_width = unit(2, "mm"))
    )
    #  draw(ht1)
    return(ht1)
  }
  mk <- function(pattern, top) signalingRole_heatmap_eye(obj, signaling = sig_order, pattern = pattern, slot.name = "netP", color.use = gcol[levels(obj@idents)], title = character(0),
                                                         width = ng * cw / 10, height = np * rh / 10, font.size = pt, font.size.title = pt, col_fun = ramp, show_column_names = !top,
                                                         row_title = if (pattern == "outgoing") "Sending" else "Receiving", bars = FALSE, strip = !top, zero_na = FALSE,
                                                         left_annotation = rowAnnotation(Region = unname(side[sig_order]), col = list(Region = regcol), show_legend = FALSE, show_annotation_name = FALSE,
                                                                                         simple_anno_size = unit(1.5, "mm"), gap = unit(0.5, "mm")))
  hts <- list(out = mk("outgoing", TRUE), inc = mk("incoming", FALSE))
  lgd <- ComplexHeatmap::Legend(col_fun = ramp, title = "Relative strength", at = c(0, 0.5, 1), labels = c("0", "0.5", "1"), title_position = "leftcenter-rot", legend_height = unit(30, "mm"), grid_width = unit(2, "mm"),
                                title_gp = gpar(fontsize = pt, fontface = "plain"), labels_gp = gpar(fontsize = pt), border = NA)
  lgr <- ComplexHeatmap::Legend(at = c("Macula", "Periphery"), type = "grid", legend_gp = gpar(fill = unname(regcol[c("Macula", "Periphery")])), title = "Region\nshown", title_position = "topleft",
                                title_gp = gpar(fontsize = pt, fontface = "plain", lineheight = 0.9), labels_gp = gpar(fontsize = pt), grid_height = unit(2.2, "mm"), grid_width = unit(2.2, "mm"))
  draw_d <- function() {
    grid.newpage()
    ComplexHeatmap::draw(hts$out %v% hts$inc, newpage = FALSE, ht_gap = unit(3, "mm"), padding = unit(c(0.6, 0.6, 3.4, LEG_W), "mm"))
    ComplexHeatmap::draw(lgd, x = unit(1, "npc") - unit(1.2, "mm"), y = unit(0.66, "npc"), just = c("right", "center"))
    ComplexHeatmap::draw(lgr, x = unit(1, "npc") - unit(0.8, "mm"), y = unit(0.24, "npc"), just = c("right", "center"))
  }
  rel <- function(v) v / max(v)
  out_d <- do.call(rbind, lapply(sig_order, function(pw) data.frame(pathway = pw, region_shown = side[[pw]], cell_type = grp, sending = centr[[pw]]$outdeg, receiving = centr[[pw]]$indeg,
                                                                   sending_relative = rel(centr[[pw]]$outdeg), receiving_relative = rel(centr[[pw]]$indeg))))
  wtsv(out_d, "7d_roles_drawn.tsv"); wtsv(data.frame(value = seq(0, 1, length.out = 64), colour = MAGMA), "7d_colour_ramp.tsv")      # the ramp as drawn (64 colours of viridisLite option A at equal steps from 0 to 1)
  top_s <- vapply(sig_order, function(pw) grp[which.max(centr[[pw]]$outdeg)], ""); top_r <- vapply(sig_order, function(pw) grp[which.max(centr[[pw]]$indeg)], "")
  save_r_panel(draw_d, "Fig7d", W, H, OUT, pointsize = pt,
               legend_boxes_mm = list(c(W - LEG_W + 2, H * 0.34 - 18, W - 0.5, H * 0.34 + 18), c(W - LEG_W + 2, H * 0.76 - 6, W - 0.5, H * 0.76 + 6)),
               provenance = prov("panel d"))
  log$d <- list(pathways = sig_order, region_shown = as.list(side), n_groups = ng, top_sender = as.list(top_s), top_receiver = as.list(top_r))
})

# ---------------------------------------------------------------- e  netVisual_chord_gene, macula, MG -> bipolar types (variants)
if ("e" %in% only) {
  W <- PW[["e"]]; H <- PH[["e"]]; LEG_FS <- 5.5
  ccM <- objl$Macula
  bc_t <- intersect(names(bc_key), levels(ccM@idents))
  llm <- rt(file.path(N8D, "lr_links_mean_common.tsv"))
  llm$keep <- llm$n_listed_macula >= llm$n_pair_donors / 2
  ccE <- ccM; P <- ccE@net$prob
  drop <- llm[!llm$keep & llm$source %in% long_of[grp] & llm$target %in% long_of[grp] & llm$interaction_name %in% dimnames(P)[[3]], ]
  if (nrow(drop)) P[cbind(match(short_of[drop$source], grp), match(short_of[drop$target], grp), match(drop$interaction_name, dimnames(P)[[3]]))] <- 0
  ccE@net$prob <- P; ccE@net$pval <- ifelse(P > 0, 0, 1)
  lrA <- subsetCommunication(ccM)                                        # before thinning (record)
  lrM <- subsetCommunication(ccE)
  have <- unique(lrM$pathway_name[lrM$source == "MG" & lrM$target %in% bc_t])
  sig_e <- intersect(sig_order, have)
  e_all <- lrM[lrM$source == "MG" & lrM$target %in% bc_t & lrM$pathway_name %in% sig_e, ]
  e_rows <- e_all[, c("source", "target", "interaction_name_2", "pathway_name", "prob", "pval")]
  n_before <- sum(lrA$source == "MG" & lrA$target %in% bc_t & lrA$pathway_name %in% sig_order)
  # the drawn links = the rows of the table that pass the rule (MG -> bipolar types, significant pathways, evaluable pair)
  exp_rows <- llm[llm$source == "MG" & llm$target %in% long_of[bc_t] & llm$pathway %in% sig_order & as.logical(llm$evaluable) %in% TRUE &
                    llm$macula_mean > 0 & llm$keep, ]
  stopifnot(nrow(e_rows) == nrow(exp_rows), setequal(paste(e_all$interaction_name, e_all$target), paste(exp_rows$interaction_name, short_of[exp_rows$target])))
  n_rec_sectors <- nrow(unique(e_all[, c("receptor", "target")])); n_lig_sectors <- nrow(unique(e_all[, c("ligand", "source")]))
  wtsv(e_rows, "7e_chord_links.tsv")
  used <- intersect(levels(ccM@idents), c("MG", as.character(unique(e_rows$target))))
  col_e <- gcol[used]
  per_pw <- table(e_rows$pathway_name)
  log$e <- list(pathways = sig_e, n_links = nrow(e_rows), n_links_before_rule = n_before, links_per_pathway = as.list(per_pw),
                receptor_sectors = n_rec_sectors, ligand_sectors = n_lig_sectors, targets = used,
                rule = "n_listed_macula >= n_pair_donors / 2 (lr_links_mean_common)")
  cat(sprintf("chord: %d links after the rule (before %d): %s; receptor sectors %d, ligand sectors %d\n", nrow(e_rows), n_before,
              paste(sprintf("%s %d", names(per_pw), as.integer(per_pw)), collapse = ", "), n_rec_sectors, n_lig_sectors))
  mk_lgd_e <- function(rows2) if (rows2) {
    ComplexHeatmap::Legend(at = names(col_e), type = "grid", legend_gp = gpar(fill = unname(col_e)), title = "Cell type",
                           nrow = 2, by_row = TRUE, column_gap = unit(1.6, "mm"),
                           title_position = "leftcenter", title_gp = gpar(fontsize = LEG_FS, fontface = "plain"),
                           labels_gp = gpar(fontsize = LEG_FS), grid_height = unit(2.0, "mm"), grid_width = unit(2.2, "mm"))
  } else {
    ComplexHeatmap::Legend(at = names(col_e), type = "grid", legend_gp = gpar(fill = unname(col_e)), title = "Cell type",
                           title_position = "leftcenter-rot", title_gp = gpar(fontsize = LEG_FS, fontface = "plain"),
                           labels_gp = gpar(fontsize = LEG_FS), grid_height = unit(2.0, "mm"), grid_width = unit(2.2, "mm"))
  }
  LABEL_GAP <- 0.04
  src_cg <- deparse(get("netVisual_chord_gene", envir = asNamespace("CellChat")), width.cutoff = 500L)
  pat_cg <- "preAllocateTracks = list(track.height = max(strwidth(order.sector)))"
  hit_cg <- grep(pat_cg, src_cg, fixed = TRUE); stopifnot(length(hit_cg) == 1)
  new_cg <- sprintf("preAllocateTracks = list(track.height = max(strwidth(order.sector)), track.margin = c(%s, 0.01))", format(LABEL_GAP))
  src_cg[hit_cg] <- sub(pat_cg, new_cg, src_cg[hit_cg], fixed = TRUE)
  netVisual_chord_gene_eye <- eval(parse(text = src_cg)); environment(netVisual_chord_gene_eye) <- asNamespace("CellChat")
  local({ f <- file.path(SRC, "Fig7e_netVisual_chord_gene_edited_body.txt"); tmp <- paste0(f, ".tmp", Sys.getpid())
    writeLines(c(sprintf("# deparse(CellChat::netVisual_chord_gene) (installed %s) with one change in deparsed line %d:", as.character(utils::packageVersion("CellChat")), hit_cg),
                 paste0("#   was: ", pat_cg), paste0("#   now: ", new_cg), "", src_cg), tmp); stopifnot(file.rename(tmp, f)) })
  variants <- list(v1 = list(pcex = 0.70, gap = 9, key = "right corner", mai = c(1, 0, 1, 2), rows2 = FALSE,
                             x = unit(1, "npc") - unit(0.6, "mm"), y = unit(1.2, "mm"), just = c("right", "bottom"), box = c(W - 14, H - 33, W - 0.4, H - 0.8)),
                   v2 = list(pcex = 0.70, gap = 9, key = "right column", mai = c(1, 0, 1, 13), rows2 = FALSE,
                             x = unit(1, "npc") - unit(0.6, "mm"), y = unit(0.5, "npc"), just = c("right", "center"), box = c(W - 13, H / 2 - 17, W - 0.4, H / 2 + 17)),
                   v3 = list(pcex = 0.70, gap = 9, key = "under the circle", mai = c(8, 0, 1, 2), rows2 = TRUE,
                             x = unit(0.5, "npc"), y = unit(1.0, "mm"), just = c("center", "bottom"), box = c(1, H - 7.8, W - 1, H - 0.6)))
  variants <- variants["v3"]
  for (vn in names(variants)) panel(paste0("e_", vn), {
    v <- variants[[vn]]
    draw_e <- function() {
      par(mai = v$mai / 25.4, xpd = NA, cex = v$pcex)
      netVisual_chord_gene_eye(ccE, slot.name = "net", sources.use = "MG", targets.use = bc_t, signaling = sig_e,
                           color.use = col_e, lab.cex = 1 / v$pcex, transparency = 0, link.border = NA,
                           small.gap = v$gap, big.gap = 12, annotationTrackHeight = c(0.03), show.legend = FALSE, title.name = NULL)
      grid::pushViewport(grid::viewport(clip = "off"))                 # full page, no clipping left over from the base plot
      ComplexHeatmap::draw(mk_lgd_e(v$rows2), x = v$x, y = v$y, just = v$just)
      grid::popViewport()
    }
    st <- "Fig7e"
    save_r_panel(draw_e, st, W, H, OUT, pointsize = pt,
                 legend_boxes_mm = list(v$box),
                 provenance = prov("panel e"))
    svg_e <- readLines(file.path(OUT, paste0(st, ".svg")), warn = FALSE)
    if (!any(grepl("Cell type</text>", svg_e, fixed = TRUE))) {          # r2 lesson: never pass a panel whose key did not render
      for (ext in c("svg", "png", "panel.json")) file.rename(file.path(OUT, paste0(st, ".", ext)), file.path(OUT, paste0(st, "_NOLEGEND.", ext)))
      stop("cell-type key missing from the SVG (files renamed *_NOLEGEND)")
    }
  })
}

if ("f" %in% only) panel("f", {
  suppressPackageStartupMessages(library(ggnewscale))
  W <- PW[["f"]]; H <- PH[["f"]]
  cand <- rt(file.path(N8D, "links_candidates_common.tsv"))
  cand$key <- paste(cand$pathway, cand$source, cand$target, sep = "|"); cand$lab <- sprintf("%s → %s", short_of[cand$source], short_of[cand$target])
  stopifnot(nrow(cand) == 74, !anyDuplicated(cand$key), all(cand$source %in% long_of[grp]), all(cand$target %in% long_of[grp]), !anyNA(cand$q), sum(cand$q < 0.05) == 31, setequal(cand$pathway, c("HGF", "NT", "FGF")),
            all(cand$n_donors >= 5))
  F_ <- rt(file.path(SRC, "Fig7f_forest_values.tsv")); m_ <- match(F_$key, cand$key)      # the table of the forest (code/fig7/prep_fig7f_intervals.R): the 31 connections with q < 0.05
  stopifnot(nrow(F_) == 31, !anyNA(m_), setequal(F_$key, cand$key[cand$q < 0.05]), max(abs(F_$q - cand$q[m_])) < 1e-12, max(abs((F_$log2_ratio - cand$log2_ratio[m_])[is.finite(F_$log2_ratio)])) < 1e-9)
  cand$x <- as.numeric(cand$log2_ratio); cand$y <- -log10(cand$q); cand$fin <- is.finite(cand$x); cand$sig <- cand$q < 0.05
  stopifnot(sum(!cand$fin) == 2, all(cand$pathway[!cand$fin] == "NT"), all(cand$periphery[!cand$fin] == 0))
  XL <- c(floor(min(cand$x[cand$fin])), ceiling(max(cand$x[cand$fin]))); YL <- c(0, ceiling(max(cand$y)) + 0.35)                 # the upper part of every panel holds its name, its count and the names of single connections
  SETS <- list(`HGF, NT and FGF` = c("HGF", "NT", "FGF"), NT = "NT", FGF = "FGF"); PAL <- c("Purples", "Reds", "Blues"); fl <- names(SETS)
  D <- do.call(rbind, lapply(seq_along(SETS), function(i) { z <- cand[cand$pathway %in% SETS[[i]], ]; z$set <- fl[i]; z })); D$set <- factor(D$set, levels = fl)
  D$xd <- ifelse(D$fin, D$x, XL[2] - 0.22)                                      # a connection without a finite ratio stands at the right end of the axis
  cnt <- do.call(rbind, lapply(fl, function(s) { z <- D[D$set == s, ]; data.frame(set = factor(s, levels = fl), lab = sprintf("(%d/%d)", sum(z$sig), nrow(z)), n = nrow(z), n_sig = sum(z$sig)) }))
  stopifnot(identical(cnt$n, c(74L, 36L, 36L)), identical(cnt$n_sig, c(31L, 9L, 21L)))
  NAME <- rbind(data.frame(set = fl[1], key = "HGF|MG|flat midget bipolar cell", text = "MG → FMB (HGF)"), data.frame(set = fl[3], key = "FGF|Rod|MG", text = "Rod → MG"), data.frame(set = fl[3], key = "FGF|Cone|MG", text = "Cone → MG"))
  NAME <- merge(NAME, D[, c("set", "key", "x", "y", "q", "log2_ratio", "n_donors")], by = c("set", "key")); NAME$set <- factor(NAME$set, levels = fl); stopifnot(nrow(NAME) == 3, all(NAME$q < 0.05))
  NAME$where <- ifelse(NAME$key == "FGF|Rod|MG", "above", ifelse(NAME$x > 0, "left", "right"))                                      # where the name stands relative to its dot
  UX <- (W - 7.6) / diff(XL); NAME$tw <- text_w(NAME$text, 5.0) / UX                                                                # mm per unit along the page (about); width of a name in units
  NAME$where[NAME$where == "left" & NAME$x - 0.5 - NAME$tw < 0.1] <- "above_left"                                                   # a name at the left of its dot that would stand across the line at zero is written above the dot and ends near it
  NAME$lx <- NAME$x + c(above = 0, above_left = 0, left = -0.5, right = 0.5)[NAME$where]; NAME$ly <- NAME$y + c(above = 0.30, above_left = 0.30, left = 0, right = 0)[NAME$where]
  NAME$hj <- c(above = 0.15, above_left = 0.85, left = 1, right = 0)[NAME$where]; NAME$vj <- c(above = -0.25, above_left = -0.25, left = 0.5, right = 0.5)[NAME$where]
  NAME$lx[NAME$where == "right" & NAME$x < 0] <- 0.18                             # a name at the right of a dot left of zero begins beyond the line at zero (it would stand across that line); its line to the dot crosses it
  stopifnot(all(NAME$where %in% c("above", "above_left", "left", "right")), all(ifelse(NAME$where == "above_left", NAME$x - 0.85 * NAME$tw > 0.1, TRUE)))
  pf <- ggplot(D, aes(xd, y))
  for (i in seq_along(fl)) pf <- pf + geom_density_2d_filled(data = D[D$set == fl[i] & D$fin, ], aes(x, y), bins = 9, contour_var = "ndensity", show.legend = FALSE) +
    scale_fill_manual(values = RColorBrewer::brewer.pal(9, PAL[i]), guide = "none") + ggnewscale::new_scale_fill()
  pf <- pf +
    geom_hline(yintercept = -log10(0.05), linetype = "11", colour = "#4D4D4D", linewidth = 0.2) + geom_vline(xintercept = 0, linetype = "22", colour = "#4D4D4D", linewidth = 0.2) +
    geom_point(data = D[D$fin & !D$sig, ], shape = 21, fill = "#FFFFFF", colour = "#333333", size = 0.75, stroke = 0.22) +
    geom_point(data = D[D$fin & D$sig, ], shape = 21, fill = "#1F1F1F", colour = "#FFFFFF", size = 1.0, stroke = 0.2) +
    geom_point(data = D[!D$fin, ], shape = 23, fill = "#FFFFFF", colour = regcol[["Macula"]], size = 1.3, stroke = 0.5) +
    geom_segment(data = NAME, aes(x = x, y = y, xend = lx, yend = ly), colour = "#333333", linewidth = 0.18) +
    geom_point(data = NAME, aes(x, y), shape = 21, fill = "#1F1F1F", colour = "#FFFFFF", size = 1.3, stroke = 0.25) +
    geom_text(data = NAME, aes(lx, ly, label = text, hjust = hj, vjust = vj), family = "Arial", size = 5.0 / .pt, colour = "#111111") +
    geom_text(data = cnt, aes(x = XL[2] - 0.15, y = YL[2] - 0.12, label = lab), hjust = 1, vjust = 1, family = "Arial", size = 5.0 / .pt, colour = "#111111") +
    geom_text(data = data.frame(set = factor(fl, levels = fl), lab = fl), aes(x = XL[1] + 0.15, y = YL[2] - 0.12, label = lab), hjust = 0, vjust = 1, family = "Arial", size = 5.2 / .pt, colour = "#111111") +
    facet_wrap(~ set, ncol = 1) +
    scale_x_continuous(limits = XL, breaks = seq(XL[1], XL[2], by = 2), labels = function(v) mns(format(v, trim = TRUE)), expand = c(0, 0)) + scale_y_continuous(limits = YL, breaks = 0:3, expand = c(0, 0)) +
    labs(x = "log2 (macula / periphery)", y = "−log10 q") + theme_eye() +
    theme(strip.text = element_blank(), strip.background = element_blank(), panel.spacing.y = unit(1.4, "mm"), panel.border = element_rect(fill = NA, colour = "#333333", linewidth = 0.3), axis.line = element_blank(),
          axis.text = element_text(size = pt), axis.title = element_text(size = pt), plot.margin = margin(3.4, 1.2, 4.6, 0.6, "mm"))
  KF <- c("q < 0.05", "q ≥ 0.05", "no flow in the periphery")
  draw_f <- function() { print(pf, newpage = TRUE)
    x0 <- 2.0; y0 <- 2.0; x2 <- x0 + 2.4 + text_w(KF[1], 5) + 2.6; x3 <- x2 + 2.4 + text_w(KF[2], 5) + 2.6
    grid::grid.points(unit(x0 + 0.9, "mm"), unit(y0, "mm"), pch = 21, size = unit(1.25, "mm"), gp = grid::gpar(fill = "#1F1F1F", col = "#FFFFFF", lwd = 0.4))
    grid::grid.points(unit(x2 + 0.9, "mm"), unit(y0, "mm"), pch = 21, size = unit(1.0, "mm"), gp = grid::gpar(fill = "#FFFFFF", col = "#333333", lwd = 0.5))
    grid::grid.points(unit(x3 + 0.9, "mm"), unit(y0, "mm"), pch = 23, size = unit(1.35, "mm"), gp = grid::gpar(fill = "#FFFFFF", col = regcol[["Macula"]], lwd = 1.0))
    grid::grid.text(KF, x = unit(c(x0, x2, x3) + 2.4, "mm"), y = unit(y0, "mm"), just = c("left", "centre"), gp = grid::gpar(fontsize = 5, fontfamily = "Arial", col = "#222222")) }
  stopifnot(2.0 + 2.4 + text_w(KF[1], 5) + 2.6 + 2.4 + text_w(KF[2], 5) + 2.6 + 2.4 + text_w(KF[3], 5) <= W - 0.5)
  wtsv(D[, c("set", "pathway", "source", "target", "lab", "n_donors", "macula", "periphery", "log2_ratio", "q", "x", "y", "fin", "sig")], "7f_density_points.tsv")
  wtsv(data.frame(set = cnt$set, connections = cnt$n, q_below_0.05 = cnt$n_sig, in_the_density = vapply(fl, function(s) sum(D$set == s & D$fin), 0L), palette = PAL), "7f_density_sets.tsv")
  save_r_panel(draw_f, "Fig7f", W, H, OUT, pointsize = pt, legend_boxes_mm = list(c(1.5, H - 3.4, W - 0.5, H - 0.6)),
               provenance = prov("panel f"))
  log$f <- list(n_links = nrow(cand), n_sig = sum(cand$sig), per_pathway = as.list(table(cand$pathway)), sig_per_pathway = as.list(table(cand$pathway[cand$sig])), infinite = cand$lab[!cand$fin], x_limits = XL, y_limits = YL,
                named = NAME[, c("text", "log2_ratio", "q", "n_donors")])
})

if ("g" %in% only) panel("g", {
  W <- PW[["g"]]; H <- PH[["g"]]
  GENES_G <- c("HGF", "MET"); UNTYPED_NODE <- "retinal bipolar neuron"
  scope <- rt(file.path(A, "donor_scope_clean25.tsv"))
  donors25 <- sort(scope$donor_id[toupper(as.character(scope$included_primary)) == "TRUE"])
  stopifnot(length(donors25) == 25)
  sct <- utils::read.delim(SAMECELL, check.names = FALSE, stringsAsFactors = FALSE, colClasses = c(donor_id = "character"))
  sct <- sct[sct$donor_id %in% donors25 & sct$gene %in% GENES_G, ]
  stopifnot(setequal(unique(sct$donor_id), donors25))
  keep <- tolower(as.character(sct$paired_fit)) == "true" & sct$gene_status_macula == "MEASURED" &
    sct$gene_status_periphery == "MEASURED"
  stopifnot(!anyDuplicated(sct[, c("donor_id", "node", "gene")]))
  ok <- sct[keep, ]
  c10 <- rt(C10DOTS); c10 <- c10[c10$gene %in% GENES_G, ]
  key_ok <- paste(ok$node, ok$gene, sep = "|"); key_c <- paste(c10$node, c10$gene, sep = "|")
  stopifnot(setequal(unique(key_ok), key_c))
  m_mac <- tapply(ok$mean_expression_macula, key_ok, mean); m_per <- tapply(ok$mean_expression_periphery, key_ok, mean)
  n_don <- tapply(ok$donor_id, key_ok, length)
  dmax_g <- max(abs(m_mac[key_c] - c10$expr_macula_mean), abs(m_per[key_c] - c10$expr_periphery_mean))
  stopifnot(dmax_g < 1e-12, all(n_don[key_c] == c10$n_donors))
  one <- function(nd, g) { z <- c10[c10$node == nd & c10$gene == g, ]; stopifnot(nrow(z) == 1)
    list(n_donors = z$n_donors, macula_mean = z$expr_macula_mean, periphery_mean = z$expr_periphery_mean, q_BH = z$q_BH) }
  # display groups: the typed nodes of the CellChat objects, in their order (the untyped bipolar node is not drawn)
  nodes <- rt(file.path(A, "nodes.tsv")); short_g <- stats::setNames(nodes$short, nodes$node)
  ok <- ok[ok$node != UNTYPED_NODE, ]; stopifnot(all(ok$node %in% names(short_g)))
  ok$group <- unname(short_g[ok$node])
  dropped_g <- sort(unique(ok$group[!ok$group %in% grp]))
  ok <- ok[ok$group %in% grp, ]
  grp_g <- grp[grp %in% ok$group]; absent_g <- setdiff(grp, grp_g)
  stopifnot(identical(grp_g, GRP15), length(absent_g) == 0, setequal(dropped_g, c("RGC", "DB6")))
  u_of <- function(g) sort(paste(ok$donor_id[ok$gene == g], ok$group[ok$gene == g], sep = "|"))
  stopifnot(identical(u_of("HGF"), u_of("MET")))                                                # same donor x cell-type units for both genes
  units <- unique(ok[, c("donor_id", "group")]); units <- units[order(match(units$group, grp_g), units$donor_id), ]
  n_per_group <- table(factor(units$group, levels = grp_g))
  suppressPackageStartupMessages(library(ggradar))
  c10t <- c10[c10$node %in% names(short_g) & c10$node != UNTYPED_NODE, ]; c10t$group <- unname(short_g[c10t$node]); c10t <- c10t[c10t$group %in% grp_g, ]
  stopifnot(nrow(c10t) == 2 * length(grp_g), !anyDuplicated(c10t[, c("gene", "group")]))
  c10t$star <- is.finite(c10t$q_BH) & c10t$q_BH < 0.05
  qtab <- c10t[c10t$star, c("gene", "group", "q_BH", "expr_macula_mean", "expr_periphery_mean", "n_donors")]
  stopifnot(setequal(paste(qtab$gene, qtab$group), c("HGF Astrocyte", "MET FMB", "MET DB2", "MET RB")))
  disp_names <- stats::setNames(grp_g, grp_g); disp_names["Astrocyte"] <- "Astro"
  STEP <- c(HGF = 0.4, MET = 0.2)                                           # the outer circle is the next multiple of this above the largest mean
  darker_g <- function(hex, f = 0.85) { v <- grDevices::col2rgb(hex) * f / 255; grDevices::rgb(v[1, ], v[2, ], v[3, ]) }
  rad <- function(gene, legend) {
    z <- c10t[c10t$gene == gene, ]; z <- z[match(grp_g, z$group), ]; stopifnot(!anyNA(z$expr_macula_mean), !anyNA(z$expr_periphery_mean))
    gmax <- ceiling(max(z$expr_macula_mean, z$expr_periphery_mean) * 1.02 / STEP[[gene]]) * STEP[[gene]]; ns <- length(grp_g)
    pd <- data.frame(region = factor(c("Periphery", "Macula"), levels = c("Periphery", "Macula")), rbind(z$expr_periphery_mean, z$expr_macula_mean), check.names = FALSE); colnames(pd)[-1] <- grp_g
    p <- ggradar::ggradar(pd, values.radar = c("", "", ""), axis.labels = rep("", ns), label.gridline.min = FALSE, label.gridline.mid = FALSE, label.gridline.max = FALSE,
                          grid.min = 0, grid.mid = gmax / 2, grid.max = gmax, font.radar = "Arial", base.size = 6, group.line.width = 0.45, group.point.size = 0.9,
                          group.colours = unname(regcol[c("Periphery", "Macula")]), background.circle.colour = "#F4F6F8", background.circle.transparency = 1,
                          gridline.min.colour = "#C5CCD6", gridline.mid.colour = "#C5CCD6", gridline.max.colour = "#8894A6", gridline.min.linetype = "22", gridline.mid.linetype = "22",
                          gridline.max.linetype = "solid", grid.line.width = 0.25, axis.line.colour = "#D5DAE1", plot.legend = legend, legend.position = "top", legend.text.size = 5.2,
                          plot.extent.x.sf = 1.30, plot.extent.y.sf = 1.20, fill = FALSE, plot.title = gene)
    cy <- -gmax / 9; R <- gmax - cy; th <- 2 * pi * (seq_len(ns) - 1) / ns   # ggradar: a value v lies at the radius v - centre.y (centre.y = -grid.max / 9); spokes clockwise from the top
    top <- abs(sin(th)) < 0.05
    lab <- data.frame(x = 1.12 * R * sin(th), y = 1.12 * R * cos(th), text = paste0(unname(disp_names[grp_g]), ifelse(z$star, "*", "")), hj = ifelse(top, 0.5, ifelse(sin(th) > 0, 0, 1)),
                      vj = ifelse(top, ifelse(cos(th) > 0, 0, 1), 0.5), col = darker_g(unname(gcol[grp_g])))
    gl <- data.frame(v = c(gmax / 2, gmax)); gl$r <- gl$v - cy + c(0.075, -0.085) * R; gl$x <- gl$r * sin(pi / ns); gl$y <- gl$r * cos(pi / ns); gl$text <- format(gl$v)      # between the first two spokes: the half value just outside its circle, the full value just inside the outer circle
    p + geom_text(data = lab, aes(x, y, label = text, hjust = hj, vjust = vj), colour = lab$col, family = "Arial", size = 5 / .pt, inherit.aes = FALSE) +
      geom_text(data = gl, aes(x, y, label = text), colour = "#555555", family = "Arial", size = 5 / .pt, inherit.aes = FALSE) +
      coord_equal(clip = "off") +
      theme(plot.title = element_text(size = 6, face = "italic", family = "Arial", hjust = 0.02, margin = margin(0, 0, 0, 0, "mm")), legend.key.size = unit(2.6, "mm"), legend.margin = margin(0, 0, 0, 0, "mm"),
            legend.box.spacing = unit(0.4, "mm"), legend.text = element_text(size = 5.2, family = "Arial", colour = "#222222"), legend.title = element_blank(), plot.margin = margin(0.2, 0.2, 0.2, 0.2, "mm"),
            plot.background = element_rect(fill = "#FFFFFF", colour = NA))
  }
  CAP_G <- "Mean over donors of the donor mean expression,\nln(1 + CP10K); inner circle, 0; * q < 0.05,\nmacula against periphery"
  gfin <- (rad("HGF", TRUE) / rad("MET", FALSE)) + patchwork::plot_annotation(caption = CAP_G, theme = theme(plot.caption = element_text(size = 5.2, hjust = 0.5, family = "Arial", colour = "#222222",
                                                 lineheight = 0.95, margin = margin(0.4, 0, 0, 0, "mm")), plot.margin = margin(3.2, 0.4, 1.3, 0.4, "mm")))
  out_g <- c10t[order(match(c10t$gene, GENES_G), match(c10t$group, grp_g)), c("gene", "group", "n_donors", "expr_periphery_mean", "expr_macula_mean", "q_BH", "star")]
  colnames(out_g) <- c("gene", "cell_type", "paired_donors", "periphery_mean", "macula_mean", "q_BH", "asterisk")
  wtsv(out_g, "7g_radar_values.tsv")
  save_r_panel(gfin, "Fig7g", W, H, OUT, pointsize = pt,
               provenance = prov("panel g"))
  log$g <- list(check_vs_c10 = list(rows = length(key_c), max_abs_diff = dmax_g, n_donors_equal = TRUE),
                MG_HGF = one("MG", "HGF"), FMB_MET = one("flat midget bipolar cell", "MET"),
                groups = grp_g, not_drawn = dropped_g, donors_per_group = as.list(n_per_group), units = nrow(units),
                asterisks = qtab[, c("gene", "group", "q_BH")])
})

vj <- file.path(SRC, sprintf("Fig7_values_%s.json", paste(only, collapse = "")))
jsonlite::write_json(log, paste0(vj, ".tmp"), auto_unbox = TRUE, pretty = TRUE, digits = NA); stopifnot(file.rename(paste0(vj, ".tmp"), vj))
cat("FIG7 R DONE:", paste(only, collapse = " "), "\n")
if (any(grepl("^failed_", names(log)))) { cat("FAILED PANELS:", paste(sub("^failed_", "", grep("^failed_", names(log), value = TRUE)), collapse = " "), "\n"); quit(status = 1) }
