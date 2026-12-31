#!/usr/bin/env Rscript
# Macula against periphery in bipolar cells, step 2: paired differential expression (edgeR, quasi-likelihood F test).
#
# filterByExpr by region, TMM, design ~ donor + region with the donor as blocking factor, test of the macula coefficient, Benjamini-Hochberg.
# The regional genes of Fig. 6e are the 900 genes with the largest absolute fold change among FDR < 0.05.
# Reads analyses/macula_periphery/intermediate and writes c8_6c_edger_macula_vs_periphery.tsv, c8_6d_cascade_genes.tsv and c8_edger_status.json.
HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(HERE, "..", "..", "common", "paths.R"))
suppressPackageStartupMessages({library(edgeR); library(limma); library(jsonlite); library(data.table)})
D <- data_path('analyses', 'macula_periphery')
W <- file.path(D, 'intermediate'); O <- D
TOP_DEG <- 900; Q <- 0.05; TIER_INFER <- 20
counts <- as.matrix(read.delim(gzfile(file.path(W, 'c8_bc_pairs_counts.tsv.gz')), row.names = 1, check.names = FALSE))
m <- read.delim(file.path(W, 'c8_bc_pairs_meta.tsv'), stringsAsFactors = FALSE, colClasses = c(donor_id = 'character'))
stopifnot(identical(colnames(counts), m$unit), all(table(m$donor_id) == 2), all(m$region %in% c('macula', 'periphery')))
m$donor <- factor(m$donor_id); m$region <- factor(m$region, levels = c('periphery', 'macula'))
y <- DGEList(counts, samples = m)
keep <- filterByExpr(y, group = m$region)
y <- y[keep, , keep.lib.sizes = FALSE]
y <- calcNormFactors(y, method = 'TMM')
des <- model.matrix(~ donor + region, data = m)
fit <- glmQLFit(estimateDisp(y, des), des)
r <- topTags(glmQLFTest(fit, coef = 'regionmacula'), n = Inf, sort.by = 'none')$table
r$gene <- rownames(r)
r <- r[order(r$PValue), c('gene', 'logFC', 'logCPM', 'F', 'PValue', 'FDR')]
prov <- fread(file.path(W, 'c8_gene_provenance.tsv.gz'), data.table = FALSE)
stopifnot(all(r$gene %in% prov$gene))
r <- cbind(r, prov[match(r$gene, prov$gene), c('foreign', 'best_neighbour', 'max_log2_over_BC')])
n_paired <- nlevels(m$donor)
r$FDR_reportable <- n_paired >= TIER_INFER
sig <- r[r$FDR < Q, ]; sig <- sig[order(-abs(sig$logFC)), ]
casc <- head(sig, TOP_DEG); casc$direction <- ifelse(casc$logFC > 0, 'macula-high', 'periphery-high')
wt <- function(d, nm) { tt <- file.path(O, paste0('.', nm, '.tmp')); fwrite(d, tt, sep = '\t', na = 'NA'); stopifnot(file.rename(tt, file.path(O, nm))) }
wt(r, 'c8_6c_edger_macula_vs_periphery.tsv'); wt(casc, 'c8_6d_cascade_genes.tsv')
st <- list(status = 'EDGER_DONE', n_paired_donors = n_paired, n_units = ncol(counts),
           tier = if (n_paired >= TIER_INFER) 'INFERENTIAL' else 'EXPLORATORY_UNDERPOWERED', n_genes_input = nrow(counts),
           n_genes_tested = nrow(y), n_q05 = nrow(sig), n_q05_up = sum(sig$logFC > 0), n_q05_down = sum(sig$logFC < 0),
           n_q05_foreign = sum(sig$foreign), n_cascade = nrow(casc), n_cascade_foreign = sum(casc$foreign),
           cascade_direction = as.list(table(casc$direction)), min_abs_logFC_in_cascade = min(abs(casc$logFC)),
           design = '~ donor + region (donor blocking = paired); glmQLFit / glmQLFTest coef regionmacula; filterByExpr(group = region); TMM',
           versions = list(R = R.version.string, edgeR = as.character(packageVersion('edgeR')), limma = as.character(packageVersion('limma'))))
tt <- file.path(O, '.c8_edger_status.json.tmp'); write_json(st, tt, pretty = TRUE, auto_unbox = TRUE, digits = NA, na = 'null')
stopifnot(file.rename(tt, file.path(O, 'c8_edger_status.json')))
print(st[c('n_paired_donors', 'n_genes_tested', 'n_q05', 'n_q05_up', 'n_q05_down', 'n_q05_foreign', 'n_cascade', 'min_abs_logFC_in_cascade')])
cat('done\n')
