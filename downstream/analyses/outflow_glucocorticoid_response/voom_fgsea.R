#!/usr/bin/env Rscript
# Glucocorticoid response of the fibroblasts of the outflow pathway: cells read as high against cells read as low, within donor and fine type.
#
# limma-voom with the design ~ pair + level (TMM, filterByExpr by level); genes ranked by the moderated t of high against low.  fgseaMultilevel of the
# genes induced by dexamethasone in trabecular meshwork cells in vitro (GSE269489 and GSE301517), with and without the four label genes of the
# programme, and a null of gene sets matched in expression.  The same for a direct score of the four label genes in place of the model readout.
# Reads analyses/outflow_glucocorticoid_response/intermediate and writes the c14_* tables and c14_summary.json.
HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(HERE, "..", "..", "common", "paths.R"))
suppressPackageStartupMessages({library(edgeR); library(limma); library(fgsea); library(ggplot2); library(jsonlite); library(data.table)})
D <- data_path('analyses', 'outflow_glucocorticoid_response'); W <- file.path(D, 'intermediate'); O <- D
LABEL <- c('ZBTB16', 'FKBP5', 'MAOA', 'TSC22D3')
dx <- fread(data_path('atlas', 'corpus', 'axis_reliability', 's01_tm_dex_concordant_genes.tsv'))
stopifnot(all(LABEL %in% dx$gene), all(dx$log2fc_269 > 0), all(dx$mean_lfc_301 > 0))      # the table holds induced genes only
up <- dx$gene
wt <- function(d, n) { tmp <- file.path(O, paste0('.', n, '.tmp')); fwrite(d, tmp, sep = '\t'); stopifnot(file.rename(tmp, file.path(O, n))) }
res <- list(); fg_all <- list(); summ <- list(published = list(n_genes = nrow(dx), label_genes = LABEL, source = 'GSE269489 + GSE301517, concordantly induced'))
for (grp in c('model', 'score')) {
  t0 <- Sys.time()
  counts <- as.matrix(read.delim(gzfile(file.path(W, sprintf('c14_counts_%s.tsv.gz', grp))), row.names = 1, check.names = FALSE))
  m <- read.delim(file.path(W, sprintf('c14_meta_%s.tsv', grp)), stringsAsFactors = FALSE)
  stopifnot(identical(colnames(counts), m$sample), all(table(m$pair) == 2))
  m$level <- factor(m$level, levels = c('Low', 'High')); m$pairF <- factor(m$pair)
  y <- DGEList(counts, samples = m)
  keep <- filterByExpr(y, group = m$level)
  y <- y[keep, , keep.lib.sizes = FALSE]; y <- calcNormFactors(y, method = 'TMM')
  des <- model.matrix(~ pairF + level, data = m)
  v <- voom(y, des)
  fit <- eBayes(lmFit(v, des))
  r <- topTable(fit, coef = 'levelHigh', number = Inf, sort.by = 'none')
  r$gene <- rownames(r)
  # per-pair consistency: share of pairs with High > Low in voom log-CPM
  E <- v$E; hi <- m$level == 'High'; lo <- m$level == 'Low'
  stopifnot(identical(m$pair[hi][order(m$pair[hi])], m$pair[lo][order(m$pair[lo])]))
  dm <- E[, hi][, order(m$pair[hi])] - E[, lo][, order(m$pair[lo])]
  r$frac_pairs_high_gt_low <- rowMeans(dm > 0)
  r <- data.frame(gene = r$gene, logFC = r$logFC, AveExpr = r$AveExpr, t = r$t, PValue = r$P.Value, FDR = r$adj.P.Val, frac_pairs_high_gt_low = r$frac_pairs_high_gt_low,
                  in_published = r$gene %in% up, label_gene = r$gene %in% LABEL)
  wt(r, sprintf('c14_voom_%s_high_vs_low.tsv', grp)); res[[grp]] <- r
  st <- sort(setNames(r$t, r$gene), decreasing = TRUE)
  sets <- list(published = intersect(up, names(st)), published_without_label_genes = setdiff(intersect(up, names(st)), LABEL))
  set.seed(20261205)
  fg <- as.data.table(fgseaMultilevel(pathways = sets, stats = st, minSize = 10, maxSize = 500, eps = 0, nproc = 1))
  fg[, leadingEdge := vapply(leadingEdge, paste, '', collapse = ',')]; fg[, grouping := grp]
  s0 <- sets$published_without_label_genes
  dec <- cut(r$AveExpr, quantile(r$AveExpr, 0:10 / 10), include.lowest = TRUE, labels = FALSE); names(dec) <- r$gene
  es_obs <- calcGseaStat(st, match(s0, names(st)), gseaParam = 1)
  nd <- table(dec[s0]); pool <- split(names(dec), dec)
  set.seed(20261206)
  es_null <- vapply(seq_len(2000), function(i) { g <- unlist(lapply(names(nd), function(k) sample(setdiff(pool[[k]], s0), nd[[k]])), use.names = FALSE)
    calcGseaStat(st, match(g, names(st)), gseaParam = 1) }, numeric(1))
  fg[pathway == 'published_without_label_genes', `:=`(ES_recomputed = es_obs, p_expression_matched = (1 + sum(es_null >= es_obs)) / (1 + length(es_null)),
                                                     null_ES_mean = mean(es_null), null_ES_p95 = as.numeric(quantile(es_null, .95)))]
  fg_all[[grp]] <- fg
  for (sn in names(sets)) {
    ep <- plotEnrichment(sets[[sn]], st); gb <- ggplot_build(ep)$data
    cur <- as.data.table(gb[[1]])[, .(x, y)]; tk <- as.data.table(gb[[2]])[, .(x)]
    cur[, `:=`(grouping = grp, set = sn, n_ranked = length(st))]; tk[, `:=`(grouping = grp, set = sn, gene = names(st)[x])]
    wt(cur, sprintf('c14_curve_%s_%s.tsv', grp, sn)); wt(tk, sprintf('c14_ticks_%s_%s.tsv', grp, sn))
  }
  rt <- as.data.table(r)
  lab <- rt[label_gene == TRUE, .(gene, logFC, FDR, rank = match(gene, names(st)), frac_pairs_high_gt_low)]
  summ[[grp]] <- list(n_pairs = nlevels(m$pairF), n_genes_tested = nrow(r), n_fdr05 = sum(r$FDR < .05), n_up = sum(r$FDR < .05 & r$logFC > 0), n_down = sum(r$FDR < .05 & r$logFC < 0),
                      label_genes = lab, set_sizes = lapply(sets, length),
                      published_without_label = list(n = length(s0), fdr05_up = rt[gene %in% s0 & FDR < .05 & logFC > 0, .N], fdr05_down = rt[gene %in% s0 & FDR < .05 & logFC < 0, .N],
                                                     median_logFC = median(rt[gene %in% s0, logFC]), share_positive_logFC = mean(rt[gene %in% s0, logFC] > 0),
                                                     top10_by_t = head(rt[gene %in% s0][order(-t)]$gene, 10)),
                      seconds = as.numeric(difftime(Sys.time(), t0, units = 'secs')))
  cat(grp, 'done in', round(summ[[grp]]$seconds), 's\n')
}
fg <- rbindlist(fg_all, fill = TRUE)
wt(fg, 'c14_fgsea.tsv')
j <- merge(res$model[, c('gene', 't', 'logFC')], res$score[, c('gene', 't', 'logFC')], by = 'gene', suffixes = c('_model', '_score'))
summ$model_vs_score <- list(n_shared_genes = nrow(j), spearman_t = cor(j$t_model, j$t_score, method = 'spearman'))
summ$fgsea <- fg[, .(grouping, pathway, size, ES, NES, pval, padj, p_expression_matched)]
summ$method <- 'voom + lmFit + eBayes (limma), design ~ pair + level, TMM, filterByExpr(group = level); ranking statistic = moderated t'
summ$versions <- list(R = R.version.string, limma = as.character(packageVersion('limma')), edgeR = as.character(packageVersion('edgeR')), fgsea = as.character(packageVersion('fgsea')))
tmp <- file.path(O, '.c14_summary.json.tmp'); write_json(summ, tmp, auto_unbox = TRUE, pretty = TRUE, digits = NA); stopifnot(file.rename(tmp, file.path(O, 'c14_summary.json')))
print(fg[, .(grouping, pathway, size, ES = round(ES, 3), NES = round(NES, 2), pval = signif(pval, 3), padj = signif(padj, 3), p_expression_matched)])
print(summ$model$label_genes); print(summ$score$label_genes)
cat('model FDR<0.05:', summ$model$n_fdr05, 'score FDR<0.05:', summ$score$n_fdr05, 'spearman of t', round(summ$model_vs_score$spearman_t, 3), '\n')
