#!/usr/bin/env Rscript
# Non-pigmented against pigmented ciliary epithelium, step 2: paired differential expression (edgeR, quasi-likelihood F test) and the genes of Fig. 4i.
#
# filterByExpr by layer, TMM, design ~ donor + layer with the donor as blocking factor, test of the NPCE coefficient, Benjamini-Hochberg over all genes.
# Shown in the panel: the four members of the aqueous ion transport programme, and of the genes with ion transmembrane transporter activity
# (GO:0015075 and its descendants) with FDR < 0.05 the six with the smallest P in each direction.
# Reads analyses/ciliary_epithelium_layers/intermediate and writes c13_edger_npce_vs_pce.tsv, c13_4j_display_genes.tsv, c13_4j_display_donor_values.tsv
# and c13_summary.json.
suppressPackageStartupMessages({library(edgeR); library(limma); library(jsonlite); library(data.table); library(org.Hs.eg.db); library(GO.db); library(AnnotationDbi)})
HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(HERE, "..", "..", "common", "paths.R"))
D <- data_path('analyses', 'ciliary_epithelium_layers'); W <- file.path(D, 'intermediate'); O <- D
counts <- as.matrix(read.delim(gzfile(file.path(W, 'c13_counts.tsv.gz')), row.names = 1, check.names = FALSE))
detn <- as.matrix(read.delim(gzfile(file.path(W, 'c13_detected.tsv.gz')), row.names = 1, check.names = FALSE))
m <- read.delim(file.path(W, 'c13_meta.tsv'), stringsAsFactors = FALSE, colClasses = c(donor_id = 'character'))
stopifnot(identical(colnames(counts), m$sample), identical(colnames(detn), m$sample), identical(rownames(detn), rownames(counts)), all(table(m$donor_id) == 2))
m$layer <- factor(m$layer, levels = c('PCE', 'NPCE')); m$donor <- factor(m$donor_id)
y <- DGEList(counts, samples = m)
keep <- filterByExpr(y, group = m$layer)
y <- y[keep, , keep.lib.sizes = FALSE]
y <- calcNormFactors(y, method = 'TMM')
des <- model.matrix(~ donor + layer, data = m)
fit <- glmQLFit(estimateDisp(y, des), des)
r <- topTags(glmQLFTest(fit, coef = 'layerNPCE'), n = Inf, sort.by = 'none')$table
r$gene <- rownames(r)
# display unit of the other panels: log2(1 + CPM) with the full library size (all genes) as the denominator
l2 <- log2(1 + t(t(counts[rownames(r), ]) / colSums(counts)) * 1e6)
frac <- t(t(detn[rownames(r), ]) / m$n_cells)                                # fraction of cells with a non-zero count, per sample
isN <- m$layer == 'NPCE'; isP <- m$layer == 'PCE'
oN <- order(m$donor_id[isN]); oP <- order(m$donor_id[isP])
stopifnot(identical(m$donor_id[isN][oN], m$donor_id[isP][oP]))
r$mean_log2cpm1_NPCE <- rowMeans(l2[, isN]); r$mean_log2cpm1_PCE <- rowMeans(l2[, isP])
r$detected_frac_NPCE <- rowMeans(frac[, isN]); r$detected_frac_PCE <- rowMeans(frac[, isP])      # mean over donors
dm <- l2[, isN][, oN] - l2[, isP][, oP]
r$n_donors_NPCE_higher <- rowSums(dm > 0); r$n_donors <- ncol(dm)
PROG <- c('ATP1A2', 'SLC4A4', 'BEST2', 'TRPM3')
stopifnot(all(PROG %in% r$gene))
MF <- 'GO:0015075'; BP <- 'GO:0034220'
mf <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = MF, keytype = 'GOALL', columns = 'SYMBOL'))
mf_genes <- unique(mf$SYMBOL[!is.na(mf$SYMBOL)])
bp <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = BP, keytype = 'GOALL', columns = 'SYMBOL'))
bp_genes <- unique(bp$SYMBOL[!is.na(bp$SYMBOL)])
r$in_GO0015075 <- r$gene %in% mf_genes; r$in_GO0034220 <- r$gene %in% bp_genes
r$programme_member <- r$gene %in% PROG
anc <- as.list(GOBPANCESTOR)
chk <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = c('NPSR1', 'CASR', 'STAC2', 'TESC'), keytype = 'SYMBOL', columns = c('GO', 'ONTOLOGY')))
chk <- unique(chk[!is.na(chk$ONTOLOGY) & chk$ONTOLOGY == 'BP', c('SYMBOL', 'GO')])
chk$under_GO0034220 <- vapply(chk$GO, function(g) BP %in% anc[[g]] || g == BP, logical(1))
chk <- chk[chk$under_GO0034220, ]; chk$term <- Term(GOTERM[chk$GO])
chk$is_regulation_term <- grepl('regulation of', chk$term)
chk$in_MF_set <- chk$SYMBOL %in% mf_genes
cat('BP closure check (direct annotations under', BP, '):\n'); print(chk, row.names = FALSE)
cols <- c('gene', 'logFC', 'logCPM', 'F', 'PValue', 'FDR', 'mean_log2cpm1_NPCE', 'mean_log2cpm1_PCE', 'detected_frac_NPCE', 'detected_frac_PCE',
          'n_donors_NPCE_higher', 'n_donors', 'in_GO0015075', 'in_GO0034220', 'programme_member')
r <- r[, cols]
wt <- function(d, n) { tmp <- file.path(O, paste0('.', n, '.tmp')); fwrite(d, tmp, sep = '\t'); stopifnot(file.rename(tmp, file.path(O, n))) }
wt(r, 'c13_edger_npce_vs_pce.tsv')
rt <- as.data.table(r)
pick <- function(d) head(d[order(PValue, -abs(logFC))], 6)$gene
g <- rt[in_GO0015075 == TRUE & FDR < .05]
ctx <- c(pick(g[logFC > 0]), pick(g[logFC < 0]))
g0 <- rt[in_GO0034220 == TRUE & FDR < .05]; superseded <- c(pick(g0[logFC > 0]), pick(g0[logFC < 0]))
sel <- unique(c(ctx, PROG))
disp <- rt[gene %in% sel]
disp[, direction := ifelse(logFC > 0, 'NPCE higher', 'PCE higher')]
disp[, selected_by := ifelse(gene %in% ctx & gene %in% PROG, 'programme_member+top6_by_P_in_direction', ifelse(gene %in% PROG, 'programme_member', 'top6_by_P_in_direction'))]
long <- rbindlist(lapply(disp$gene, function(gn) data.table(gene = gn, donor_id = m$donor_id, layer = as.character(m$layer), log2cpm1 = l2[gn, ], detected_frac = frac[gn, ])))
wt(disp[order(-logFC)], 'c13_4j_display_genes.tsv'); wt(long, 'c13_4j_display_donor_values.tsv')
summ <- list(n_pairs = nlevels(m$donor), n_genes_tested = nrow(r), n_fdr05 = sum(r$FDR < .05),
             n_npce_higher = sum(r$FDR < .05 & r$logFC > 0), n_pce_higher = sum(r$FDR < .05 & r$logFC < 0),
             go = list(id = MF, term = unname(Term(GOTERM[[MF]])), ontology = 'MF', n_annotated = length(mf_genes), n_tested = sum(r$in_GO0015075),
                       n_fdr05 = sum(r$in_GO0015075 & r$FDR < .05), n_npce_higher = sum(r$in_GO0015075 & r$FDR < .05 & r$logFC > 0),
                       n_pce_higher = sum(r$in_GO0015075 & r$FDR < .05 & r$logFC < 0)),
             programme_members = as.list(rt[programme_member == TRUE, .(gene, logFC, FDR, n_donors_NPCE_higher, in_GO0015075)]),
             display_genes = disp[order(-logFC)]$gene,
             superseded_first_run = list(id = BP, term = unname(Term(GOTERM[[BP]])), n_tested = sum(r$in_GO0034220), selected = superseded,
                                         reason = 'the BP ancestor closure follows regulates edges: receptors and regulators of transport entered the set'),
             bp_closure_check = chk,
             design = '~ donor + layer (donor blocking = paired); glmQLFit / glmQLFTest coef layerNPCE; filterByExpr(group = layer); TMM',
             display_unit = 'mean over donors of log2(1 + CPM), CPM on the full library size; detected_frac = mean over donors of the fraction of cells with a non-zero count',
             versions = list(R = R.version.string, edgeR = as.character(packageVersion('edgeR')), org.Hs.eg.db = as.character(packageVersion('org.Hs.eg.db')),
                             GO.db = as.character(packageVersion('GO.db'))))
tmp <- file.path(O, '.c13_summary.json.tmp'); write_json(summ, tmp, auto_unbox = TRUE, pretty = TRUE, digits = NA); stopifnot(file.rename(tmp, file.path(O, 'c13_summary.json')))
cat('pairs', nlevels(m$donor), 'tested', nrow(r), 'FDR<0.05', sum(r$FDR < .05), 'MF tested', sum(r$in_GO0015075), 'MF sig', sum(r$in_GO0015075 & r$FDR < .05),
    'programme members in MF set', sum(PROG %in% mf_genes), '\n')
print(disp[order(-logFC), .(gene, logFC = round(logFC, 2), FDR = signif(FDR, 2), NPCE = round(mean_log2cpm1_NPCE, 2), PCE = round(mean_log2cpm1_PCE, 2),
                            dN = round(detected_frac_NPCE, 2), dP = round(detected_frac_PCE, 2), nN = n_donors_NPCE_higher, selected_by)])
