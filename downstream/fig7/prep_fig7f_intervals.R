#!/usr/bin/env Rscript
# Figure 7f: estimate and 95 % donor bootstrap interval of the ratio of relative signalling flow (macula to periphery) of the significant connections.
# Writes Fig7f_forest_values.tsv to the source data of Figure 7.

HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(HERE, "..", "common", "lynkeus_common.R"))
N3D <- rel_path("analyses/cell_communication/cellchat_per_donor/data"); N8D <- rel_path("analyses/cell_communication/common_cell_types/data")
A <- rel_path("analyses/atlas_first_pass/fig7_cellchat_clean25"); SRC <- src_path("Fig7"); TAG <- "common"
rt <- function(p) utils::read.delim(p, check.names = FALSE, stringsAsFactors = FALSE)
GRP15 <- c("Rod", "Cone", "HC", "RB", "DB4", "IMB", "GB", "DB1", "DB2", "DB3a", "DB3b", "FMB", "AC", "MG", "Astrocyte")
D <- rt(file.path(N3D, sprintf("pooled_vs_paired_direction_%s.tsv", TAG)))
nodes_tab <- rt(file.path(A, "nodes.tsv")); short_of <- stats::setNames(nodes_tab$short, nodes_tab$node); long_of <- stats::setNames(nodes_tab$node, nodes_tab$short)
ln <- D[D$level == "link" & D$agree, ]
cand <- rt(file.path(N8D, "links_candidates_common.tsv"))
cand$key <- paste(cand$pathway, cand$source, cand$target, sep = "|")
cand$feature <- sprintf("%s: %s -> %s", cand$pathway, short_of[cand$source], short_of[cand$target])
sel <- cand[!is.na(cand$q) & cand$q < 0.05, ]
stopifnot(nrow(sel) == 31, all(sel$feature %in% ln$feature), all(sel$source %in% long_of[GRP15]), all(sel$target %in% long_of[GRP15]))
pl <- rt(file.path(N8D, "pathway_edges_long_common.tsv"))
pl$key <- paste(pl$pathway, pl$source, pl$target, sep = "|"); pl <- pl[pl$key %in% sel$key, ]
dd <- merge(pl[pl$region == "macula", c("key", "donor", "rel")], pl[pl$region == "periphery", c("key", "donor", "rel")],
            by = c("key", "donor"), all = TRUE, suffixes = c("_m", "_p"))       # donors with the link listed on >= 1 side, 0 on the other (as the test)
dd$rel_m[is.na(dd$rel_m)] <- 0; dd$rel_p[is.na(dd$rel_p)] <- 0
set.seed(20261206); B <- 2000
est <- do.call(rbind, lapply(split(dd, dd$key), function(z) {
  m <- z$rel_m; p <- z$rel_p; n <- nrow(z)
  lr <- log2(mean(m) / mean(p))
  bs <- replicate(B, { i <- sample.int(n, n, replace = TRUE); log2(mean(m[i]) / mean(p[i])) })
  data.frame(key = z$key[1], n = n, mean_macula = mean(m), mean_periphery = mean(p), log2_ratio = lr,
             ci_lo = unname(stats::quantile(bs, 0.025, na.rm = TRUE)), ci_hi = unname(stats::quantile(bs, 0.975, na.rm = TRUE)),
             n_boot_inf = sum(!is.finite(bs)))
}))
F_ <- merge(sel[, c("key", "feature", "pathway", "source", "target", "n_donors", "n_macula_higher", "n_periphery_higher", "macula", "periphery", "q")], est, by = "key")
stopifnot(nrow(F_) == 31, all(F_$n == F_$n_donors), max(abs(F_$mean_macula - F_$macula)) < 1e-12, max(abs(F_$mean_periphery - F_$periphery)) < 1e-12)
f <- file.path(SRC, "Fig7f_forest_values.tsv")
if (file.exists(f)) {
  old <- rt(f); stopifnot(nrow(old) == 31, setequal(old$key, F_$key)); old <- old[match(F_$key, old$key), ]
  same <- function(a, b) all((is.infinite(a) & is.infinite(b) & sign(a) == sign(b)) | (is.finite(a) & is.finite(b) & abs(a - b) < 1e-9))
  ok <- c(log2_ratio = same(F_$log2_ratio, old$log2_ratio), ci_lo = same(F_$ci_lo, old$ci_lo), ci_hi = same(F_$ci_hi, old$ci_hi), n_boot_inf = all(F_$n_boot_inf == old$n_boot_inf), q = same(F_$q, old$q))
  cat("comparison with the table of the earlier drawings:", paste(names(ok), ok, collapse = "; "), "\n"); stopifnot(all(ok))
} else cat("no earlier table to compare with\n")
tmp <- file.path(SRC, ".Fig7f_forest_values.tsv.tmp"); utils::write.table(F_, tmp, sep = "\t", quote = FALSE, row.names = FALSE); stopifnot(file.rename(tmp, f))
op <- F_[!is.finite(F_$ci_hi), ]
cat(sprintf("31 links; intervals without an upper limit: %d (%s); redraws with an infinite ratio in these rows: %s of %d\n", nrow(op), paste(op$feature, collapse = "; "), paste(op$n_boot_inf, collapse = ", "), B))
cat(sprintf("rows with q between 0.045 and 0.05: %d; rows with at most 10 donors: %d\n", sum(F_$q > 0.045), sum(F_$n <= 10)))
cat("FIG7F INTERVALS DONE\n")
