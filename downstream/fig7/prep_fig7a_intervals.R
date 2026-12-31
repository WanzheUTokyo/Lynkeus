#!/usr/bin/env Rscript
# Figure 7a: outgoing and incoming strength of each cell type per donor and the 95 % donor bootstrap interval of the paired difference (macula minus
# periphery).  Writes Fig7a_role_difference_intervals.tsv to the source data of Figure 7.

HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(HERE, "..", "common", "lynkeus_common.R"))
N8D <- rel_path("analyses/cell_communication/common_cell_types/data"); SRC <- src_path("Fig7"); dir.create(SRC, showWarnings = FALSE, recursive = TRUE)
A <- rel_path("analyses/atlas_first_pass/fig7_cellchat_clean25"); nodes <- fread(file.path(A, "nodes.tsv")); long_of <- stats::setNames(nodes$node, nodes$short)
GRP15 <- c("Rod", "Cone", "HC", "RB", "DB4", "IMB", "GB", "DB1", "DB2", "DB3a", "DB3b", "FMB", "AC", "MG", "Astrocyte")
stopifnot(all(GRP15 %in% names(long_of))); N15 <- unname(long_of[GRP15])
role <- fread(file.path(N8D, "node_roles_paired_common.tsv")); role[, ev := as.logical(as.character(evaluable))]
nv <- fread(file.path(N8D, "network_paired_values_common.tsv")); stopifnot(!anyNA(nv$macula), !anyNA(nv$periphery))
dn <- rbind(nv[, .(macula = sum(macula), periphery = sum(periphery)), by = .(donor_id, node = source)][, direction := "outgoing"],
            nv[, .(macula = sum(macula), periphery = sum(periphery)), by = .(donor_id, node = target)][, direction := "incoming"])[, difference := macula - periphery]
cat("evaluable rows of the paired table:", role[ev == TRUE, .N], "; of the 15 cell types of the figure:", role[ev == TRUE & node %in% N15, .N], "\n")
r <- role[ev == TRUE & node %in% N15]; stopifnot(nrow(r) == 30, uniqueN(r$node) == 15)
chk <- merge(dn[, .(n = .N, eff = mean(difference), m = mean(macula), p = mean(periphery)), by = .(node, direction)], r[, .(node, direction, n_donors, effect, macula_mean, periphery_mean, q_BH)], by = c("node", "direction"))
stopifnot(nrow(chk) == 30, all(chk$n == chk$n_donors), max(abs(chk$eff - chk$effect)) < 1e-9, max(abs(chk$m - chk$macula_mean)) < 1e-9, max(abs(chk$p - chk$periphery_mean)) < 1e-9)
cat("donor-level sums reproduce node_roles_paired_common.tsv: largest difference", max(abs(chk$eff - chk$effect)), "\n")
set.seed(20261219); B <- 2000L
ci <- dn[node %in% r$node, { v <- difference; bs <- vapply(seq_len(B), function(k) mean(v[sample.int(length(v), replace = TRUE)]), 0); .(ci_low = unname(quantile(bs, 0.025)), ci_high = unname(quantile(bs, 0.975))) }, by = .(node, direction)]
out <- merge(chk[, .(node, direction, n_donors, macula_mean, periphery_mean, difference = effect, q_BH)], ci, by = c("node", "direction"))[order(node, direction)]
out[, `:=`(redraws = B, seed = 20261219L)]
cat("intervals that exclude 0:", out[ci_low > 0 | ci_high < 0, .N], "of 30; paired q < 0.05:", out[q_BH < 0.05, .N], "; both:", out[(ci_low > 0 | ci_high < 0) & q_BH < 0.05, .N], "\n")
tmp <- file.path(SRC, ".Fig7a_role_difference_intervals.tsv.tmp"); fwrite(out, tmp, sep = "\t"); stopifnot(file.rename(tmp, file.path(SRC, "Fig7a_role_difference_intervals.tsv")))
don <- dn[node %in% r$node][order(node, direction, donor_id)]
tmp <- file.path(SRC, ".Fig7a_role_values_by_donor.tsv.tmp"); fwrite(don, tmp, sep = "\t"); stopifnot(file.rename(tmp, file.path(SRC, "Fig7a_role_values_by_donor.tsv")))
cat("PREP FIG7A DONE:", nrow(out), "rows;", nrow(don), "donor rows\n")
