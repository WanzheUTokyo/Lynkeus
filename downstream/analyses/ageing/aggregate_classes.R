#!/usr/bin/env Rscript
# Age analysis, step 3: the classes together.  Benjamini-Hochberg over all class x pathway tests, separately for the retinal classes (mixed model)
# and the anterior classes (one sample per donor).  The pathways of Fig. 5a: q < 0.05 in the retinal family, ordered by their smallest q and, where
# the smallest q is the same, by the largest |NES| among the classes that reach it; a pathway that overlaps a chosen one with Jaccard >= 0.5 or
# containment >= 0.8 is left out; at most 12.  The tables of Fig. 5b-d and of Supplementary Fig. 13.
# Reads analyses/ageing/classes and writes the tables of analyses/ageing.
HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(HERE, "..", "..", "common", "paths.R"))
suppressPackageStartupMessages({library(data.table); library(jsonlite); library(GO.db); library(org.Hs.eg.db)})
D <- data_path('analyses', 'ageing')
OUT <- D; CL <- file.path(OUT, 'classes')
# the names of the two families in the tables of the paper
family_name <- function(x) sub('^extension_one_sample_per_donor$', 'anterior_extended', sub('^primary_.*_rule$', 'retinal_prespecified', x))
TR <- 'GO:0002181'; OX <- 'GO:0006119'
cl <- fread(file.path(D, 'intermediate', 'pseudobulk', 'classes.tsv'))
miss <- cl$slug[!file.exists(file.path(CL, cl$slug, 'status.json'))]
if (length(miss)) stop('classes without status.json: ', paste(miss, collapse = ', '))
st <- lapply(cl$slug, function(s) fromJSON(file.path(CL, s, 'status.json'))); names(st) <- cl$slug
stopifnot(all(vapply(st, function(x) x$status %in% c('COMPUTED', 'NOT_EVALUABLE'), logical(1))))
g <- function(x, k) if (is.null(x[[k]])) NA else x[[k]]
coverage <- rbindlist(lapply(cl$slug, function(s) { x <- st[[s]]
  data.table(majorclass = x$majorclass, slug = s, segment = cl$segment[cl$slug == s], status = x$status, family = g(x, 'family'),
             formula = g(x, 'formula'), n_samples = x$n_samples, n_samples_excluded = x$n_samples_excluded, n_donors = x$n_donors,
             n_studies = x$n_studies, donors_with_repeated_samples = x$donors_with_repeated_samples, n_genes_tested = g(x, 'n_genes_tested'),
             n_age_genes_q05 = g(x, 'n_age_genes_q05'), n_age_up_q05 = g(x, 'n_age_up_q05'), n_age_down_q05 = g(x, 'n_age_down_q05'),
             reason = g(x, 'reason'), elapsed_sec = g(x, 'elapsed_sec')) }))
coverage[, family := family_name(family)]
done <- coverage[status == 'COMPUTED']
all <- rbindlist(lapply(done$slug, function(s) fread(file.path(CL, s, 'GO_BP_age.tsv'))), fill = TRUE)
all[, family := family_name(family)]
all[, q_family := NA_real_]
for (f in unique(all$family)) { ii <- which(all$family == f & is.finite(all$pval)); all$q_family[ii] <- p.adjust(all$pval[ii], method = 'BH') }
terms <- AnnotationDbi::Term(GO.db::GOTERM)
all[, term := unname(terms[pathway])]; all[is.na(term), term := pathway]
all[, evaluation := ifelse(is.finite(pval) & is.finite(NES), 'evaluated', 'not_evaluable_fgsea')]
map <- rbindlist(lapply(done$slug, function(s) fread(file.path(CL, s, 'GO_BP_tested_gene_mapping.tsv'))[, slug := s]))
prim_slugs <- done[family == 'retinal_prespecified', slug]
sets <- split(unique(map[slug %in% prim_slugs, .(SYMBOL, GOALL)])$SYMBOL, unique(map[slug %in% prim_slugs, .(SYMBOL, GOALL)])$GOALL)
prim <- all[family == 'retinal_prespecified' & is.finite(q_family)]
ranking <- prim[, .(min_q = min(q_family), tie_abs_NES = max(abs(NES[q_family == min(q_family)])), term = term[1]), by = pathway]
ranking <- ranking[order(min_q, -tie_abs_NES, pathway)]
selected <- character(); red <- list()
for (i in seq_len(nrow(ranking))) {
  cand <- ranking$pathway[i]
  ov <- vapply(selected, function(s) length(intersect(sets[[s]], sets[[cand]])) / length(union(sets[[s]], sets[[cand]])), numeric(1))
  ct <- vapply(selected, function(s) length(intersect(sets[[s]], sets[[cand]])) / min(length(sets[[s]]), length(sets[[cand]])), numeric(1))
  redundant <- length(ov) && (max(ov) >= .5 || max(ct) >= .8)
  reason <- if (ranking$min_q[i] >= .05) 'no_global_FDR_05' else if (redundant) 'Jaccard_ge_0.5_or_containment_ge_0.8' else if (length(selected) >= 12) 'beyond_main_12' else 'selected'
  red[[length(red) + 1]] <- data.table(pathway = cand, term = ranking$term[i], min_q = ranking$min_q[i], tie_abs_NES = ranking$tie_abs_NES[i],
                                      decision = reason, representative = if (redundant) names(which.max(pmax(ov / .5, ct / .8))) else '',
                                      Jaccard = if (length(ov)) max(ov) else NA_real_, containment = if (length(ct)) max(ct) else NA_real_)
  if (reason == 'selected') selected <- c(selected, cand)
}
sel <- data.table(pathway = selected, order = seq_along(selected), term = unname(terms[selected]))
sel <- merge(sel, ranking[, .(pathway, min_q, tie_abs_NES)], by = 'pathway')[order(order)]
grid <- CJ(pathway = selected, majorclass = cl$majorclass, sorted = FALSE)
disp <- merge(grid, all, by = c('pathway', 'majorclass'), all.x = TRUE, sort = FALSE)
disp[, term := unname(terms[pathway])]; disp[is.na(evaluation), evaluation := 'not_evaluable_size_or_class']
disp[, display_order := match(pathway, selected)]; disp <- merge(disp, cl[, .(majorclass, segment)], by = 'majorclass')
pairs <- if (length(selected) > 1) rbindlist(combn(selected, 2, function(p) data.table(from = p[1], to = p[2],
  jaccard = length(intersect(sets[[p[1]]], sets[[p[2]]])) / length(union(sets[[p[1]]], sets[[p[2]]]))), simplify = FALSE)) else data.table()
# 5b: translation x OXPHOS per class
de <- rbindlist(lapply(done$slug, function(s) fread(file.path(CL, s, "DE_age.tsv"))), fill = TRUE)
f5b <- rbindlist(lapply(done$slug, function(s) { m <- coverage[slug == s]; a <- all[majorclass == m$majorclass]
  r <- function(id, k) { v <- a[pathway == id][[k]]; if (length(v)) v else NA }
  mem <- function(id) map[slug == s & GOALL == id, unique(SYMBOL)]
  d <- de[majorclass == m$majorclass]
  data.table(majorclass = m$majorclass, segment = m$segment, family = m$family, n_donors = m$n_donors, n_samples = m$n_samples,
             NES_TR = r(TR, 'NES'), NES_OX = r(OX, 'NES'), q_TR = r(TR, 'q_family'), q_OX = r(OX, 'q_family'),
             n_tested_members_TR = length(mem(TR)), n_tested_members_OX = length(mem(OX)),
             n_negative_age_effect_TR = d[gene %in% mem(TR), sum(logFC < 0)], n_negative_age_effect_OX = d[gene %in% mem(OX), sum(logFC < 0)],
             n_gene_BH05_TR = d[gene %in% mem(TR), sum(adj.P.Val < .05, na.rm = TRUE)], n_gene_BH05_OX = d[gene %in% mem(OX), sum(adj.P.Val < .05, na.rm = TRUE)]) }))
f5b[, ox_sig := is.finite(q_OX) & q_OX < .05]; f5b[, tr_sig := is.finite(q_TR) & q_TR < .05]
# 5d: every annotated member of the two programmes x class (org.Hs.eg.db 3.20.0 GOALL), tested or not
members <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = c(TR, OX), keytype = 'GOALL', columns = 'SYMBOL'))
members <- unique(as.data.table(members)[!is.na(SYMBOL), .(GOALL, SYMBOL)])
members[, programme := ifelse(GOALL == TR, 'Translation', 'OXPHOS')]
uni <- fread(file.path(CL, done$slug[1], 'gene_universe.tsv'))$gene
f5d <- rbindlist(lapply(cl$majorclass, function(k) { d <- de[majorclass == k]
  x <- copy(members); x[, majorclass := k]; x[, in_universe := SYMBOL %in% uni]; x[, tested := SYMBOL %in% d$gene]
  x[, age_coef_log2CPM_per_year := d$logFC[match(SYMBOL, d$gene)]]; x[, t := d$t[match(SYMBOL, d$gene)]]
  x[, q := d$adj.P.Val[match(SYMBOL, d$gene)]]; x }))
setnames(f5d, 'SYMBOL', 'gene')
# 5c: RGC age table with programme membership (tested-gene GO mapping of RGC)
rgc <- de[majorclass == 'RGC']
if (nrow(rgc)) {
  mt <- map[slug == 'RGC']; trm <- mt[GOALL == TR, unique(SYMBOL)]; oxm <- mt[GOALL == OX, unique(SYMBOL)]
  rgc[, programme := fifelse(gene %in% trm, 'Cytoplasmic translation', fifelse(gene %in% oxm, 'Oxidative phosphorylation', 'Other genes'))]
  rgc[, in_both_programmes := gene %in% trm & gene %in% oxm]
  f5c <- rgc[, .(gene, programme, in_both_programmes, age_coef_log2CPM_per_year = logFC, AveExpr, t, P.Value, q = adj.P.Val)]
} else f5c <- data.table()
wt <- function(d, nm) { tt <- file.path(OUT, paste0('.', nm, '.tmp')); fwrite(d, tt, sep = '\t', na = 'NA'); stopifnot(file.rename(tt, file.path(OUT, nm))) }
wt(coverage, 'c7_class_coverage.tsv'); wt(all, 'c7_GO_BP_age_all.tsv'); wt(rbindlist(red), 'c7_5a_pathway_ranking_and_exclusions.tsv')
wt(sel, 'c7_5a_selected_pathways.tsv'); wt(disp, 'c7_5a_display_matrix.tsv'); wt(pairs, 'c7_5a_pairwise_overlap.tsv')
wt(unique(map[, .(SYMBOL, GOALL)]), 'c7_GO_BP_union_tested_mapping.tsv'); wt(de, 'c7_DE_age_all_classes.tsv')
wt(f5b, 'c7_5b_translation_oxphos_NES.tsv'); wt(f5c, 'c7_5c_RGC_age_genes.tsv'); wt(f5d, 'c7_5d_programme_members_by_class.tsv')
fam <- all[is.finite(q_family), .(n_tests = .N, n_q05 = sum(q_family < .05), n_q05_neg = sum(q_family < .05 & NES < 0), n_q05_pos = sum(q_family < .05 & NES > 0)), by = family]
summ <- list(status = 'AGGREGATED', coverage = coverage[, .(majorclass, status, family, n_samples, n_donors, n_genes_tested, n_age_genes_q05, n_age_down_q05, n_age_up_q05)],
             families = fam, selected_5a = sel,
             f5b = f5b[, .(majorclass, family, NES_TR = round(NES_TR, 3), q_TR = signif(q_TR, 3), NES_OX = round(NES_OX, 3), q_OX = signif(q_OX, 3))],
             rgc = list(n_tested = nrow(f5c), n_q05 = sum(f5c$q < .05, na.rm = TRUE), n_q05_neg = sum(f5c$q < .05 & f5c$age_coef_log2CPM_per_year < 0, na.rm = TRUE),
                        n_q05_pos = sum(f5c$q < .05 & f5c$age_coef_log2CPM_per_year > 0, na.rm = TRUE)),
             multiplicity = 'BH across all evaluable class x GO BP age tests, separately per family',
             selection_5a = 'within the retinal family: q<0.05, min q ascending (ties by the largest |NES| among the classes that reach the min q, then by GO ID), drop Jaccard>=0.5 or containment>=0.8, <=12')
tt <- file.path(OUT, '.c7_summary.json.tmp'); write_json(summ, tt, pretty = TRUE, auto_unbox = TRUE, na = 'null', digits = NA)
stopifnot(file.rename(tt, file.path(OUT, 'c7_summary.json')))
print(coverage[, .(majorclass, status, family, n_samples, n_donors, n_age_genes_q05)]); print(fam); print(summ$selected_5a); print(summ$f5b)
cat('done\n')
