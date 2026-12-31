#!/usr/bin/env Rscript
# Age analysis, step 2: the age model of one major class on the donor pseudobulk.        usage: Rscript age_model_class.R <class>
#
# Samples with at least 20 cells, known age and sex; genes with mean CPM in the upper 30 % (TMM on the kept genes).  variancePartition::dream with
# voomWithDreamWeights: ~ age + sex + region + study + (1 | donor) where donors have several samples (the retinal classes); where every donor has one
# sample (the anterior classes) the same fixed effects without the donor intercept; a class with fewer than 12 samples or 6 donors, or without a
# full-rank design, is not evaluated.  Gene Ontology (biological process, org.Hs.eg.db) by fgseaMultilevel on the moderated t of age, sets of 15 to 500.
# Reads analyses/ageing/intermediate/pseudobulk and writes analyses/ageing/classes/<class>.
HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(HERE, "..", "..", "common", "paths.R"))
suppressPackageStartupMessages({library(variancePartition); library(edgeR); library(fgsea); library(org.Hs.eg.db); library(GO.db)
  library(jsonlite); library(data.table)})
D <- data_path('analyses', 'ageing')
PB <- file.path(D, 'intermediate', 'pseudobulk')
slug <- commandArgs(trailingOnly = TRUE)[1]
cl <- fread(file.path(PB, 'classes.tsv'), data.table = FALSE)
stopifnot(identical(fromJSON(file.path(PB, 'stats.json'))$status, 'COUNTS_EXPORTED'), slug %in% cl$slug)
cls <- cl$majorclass[match(slug, cl$slug)]
out <- file.path(D, 'classes', slug); tmp <- paste0(out, '.tmp')
unlink(tmp, recursive = TRUE); dir.create(tmp, recursive = TRUE)
set.seed(20261203 + match(slug, sort(cl$slug)))
t0 <- Sys.time()
meta_all <- fread(file.path(PB, 'sample_metadata.tsv'), data.table = FALSE, colClasses = list(character = c('donor_id', 'sex', 'study', 'region')))
counts <- as.matrix(read.delim(gzfile(file.path(PB, paste0('counts_', slug, '.tsv.gz'))), row.names = 1, check.names = FALSE))
meta <- meta_all[match(colnames(counts), meta_all$sample_id), ]
stopifnot(identical(meta$sample_id, colnames(counts)), all(meta$majorclass == cls), !anyNA(counts))
ok <- meta$n_cells >= 20 & is.finite(meta$age) & !is.na(meta$sex) & meta$sex %in% c('male', 'female') & !is.na(meta$donor_id) & !startsWith(meta$donor_id, 'pooled')
meta$exclusion_reason <- vapply(seq_len(nrow(meta)), function(i) paste(c(if (meta$n_cells[i] < 20) 'fewer_than_20_cells',
  if (!is.finite(meta$age[i])) 'unknown_age', if (is.na(meta$sex[i]) || !meta$sex[i] %in% c('male', 'female')) 'unknown_sex',
  if (startsWith(meta$donor_id[i], 'pooled')) 'mixed_donors_cannot_assign_random_intercept'), collapse = ';'), character(1))
meta$included <- ok
fwrite(meta, file.path(tmp, 'sample_selection.tsv'), sep = '\t')
counts <- counts[, ok, drop = FALSE]; meta <- meta[ok, ]; rownames(meta) <- meta$sample_id
meta$region <- droplevels(factor(meta$region, levels = c('periphery', 'macula', 'fovea', 'anterior')))
stopifnot(!anyNA(meta$region))
meta$sex <- factor(meta$sex); meta$study <- factor(meta$study); meta$donor_id <- factor(meta$donor_id)
n_donor <- nlevels(meta$donor_id); repeated <- nrow(meta) > n_donor
lv <- c(sex = nlevels(meta$sex), region = nlevels(meta$region), study = nlevels(meta$study))
info <- list(majorclass = cls, slug = slug, n_samples = nrow(meta), n_donors = n_donor, n_studies = nlevels(meta$study),
             n_samples_excluded = sum(!ok), factor_levels = as.list(lv), donors_with_repeated_samples = sum(table(meta$donor_id) > 1),
             pooled_samples_excluded = TRUE, R = R.version.string, contrast = 'age')
finish <- function() {
  write_json(info, file.path(tmp, 'status.json'), pretty = TRUE, auto_unbox = TRUE, na = 'null', digits = NA)
  unlink(out, recursive = TRUE); stopifnot(file.rename(tmp, out)); cat(cls, info$status, '\n'); quit(status = 0)
}
fixed_terms <- c('age', names(lv)[lv > 1])
design <- model.matrix(reformulate(fixed_terms), meta)
full_rank <- qr(design)$rank == ncol(design)
if (repeated && all(lv > 1) && nrow(meta) >= 12 && n_donor >= 6 && full_rank) {
  info$family <- 'retinal_prespecified'; form <- ~ age + sex + region + study + (1 | donor_id)
} else if (!repeated && nrow(meta) >= 12 && n_donor >= 6 && full_rank && nrow(meta) > ncol(design) + 2) {
  info$family <- 'anterior_extended'; form <- reformulate(fixed_terms)
  info$terms_constant_in_class <- names(lv)[lv <= 1]
} else {
  info$status <- 'NOT_EVALUABLE'; info$family <- 'none'
  info$reason <- sprintf('samples %d, donors %d, repeated donors %s, factor levels %s, full rank %s: no silent reduced model',
                         nrow(meta), n_donor, repeated, paste(names(lv), lv, sep = '=', collapse = ','), full_rank)
  finish()
}
info$formula <- paste(deparse(form), collapse = '')
fwrite(as.data.frame(design, check.names = FALSE), file.path(tmp, 'fixed_design.tsv'), sep = '\t')
data <- DGEList(counts); mean_cpm <- rowMeans(cpm(data)); cut <- quantile(mean_cpm, .7)
keep <- mean_cpm >= cut & mean_cpm > 0
fwrite(data.frame(gene = rownames(counts), mean_cpm = mean_cpm, tested = keep), file.path(tmp, 'gene_universe.tsv'), sep = '\t')
info$n_genes_universe <- nrow(counts); info$mean_cpm_cut_p70 <- unname(cut)
data <- calcNormFactors(data[keep, , keep.lib.sizes = FALSE])
param <- BiocParallel::MulticoreParam(workers = 16, progressbar = FALSE)
cat(cls, nrow(data), 'genes', nrow(meta), 'samples', n_donor, 'donors', info$family, info$formula, '\n')
v <- voomWithDreamWeights(data, form, meta, BPPARAM = param)
fit <- eBayes(dream(v, form, meta, BPPARAM = param))
saveRDS(fit, file.path(tmp, 'dream_fit.rds'))
for (coef in intersect(c('age', 'regionmacula', 'regionfovea'), colnames(fit$coefficients))) {
  tt <- topTable(fit, coef = coef, number = Inf, sort.by = 'none'); tt$gene <- rownames(tt); tt$majorclass <- cls; tt$contrast <- coef
  fwrite(tt, file.path(tmp, paste0('DE_', coef, '.tsv')), sep = '\t', na = 'NA')
}
tt <- topTable(fit, coef = 'age', number = Inf, sort.by = 'none')
info$n_genes_tested <- nrow(tt); info$n_age_genes_q05 <- sum(tt$adj.P.Val < .05, na.rm = TRUE)
info$n_age_up_q05 <- sum(tt$adj.P.Val < .05 & tt$logFC > 0, na.rm = TRUE); info$n_age_down_q05 <- sum(tt$adj.P.Val < .05 & tt$logFC < 0, na.rm = TRUE)
go <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = rownames(data), keytype = 'SYMBOL', columns = c('GOALL', 'ONTOLOGYALL')))
go <- unique(go[!is.na(go$GOALL) & go$ONTOLOGYALL == 'BP', c('SYMBOL', 'GOALL')])
fwrite(go, file.path(tmp, 'GO_BP_tested_gene_mapping.tsv'), sep = '\t')
pathways <- lapply(split(go$SYMBOL, go$GOALL), unique)
ranked <- tt$t; names(ranked) <- rownames(tt); ranked <- ranked[is.finite(ranked)]; ranked <- ranked[order(-ranked, names(ranked))]
gs <- fgseaMultilevel(pathways, ranked, minSize = 15, maxSize = 500, eps = 1e-10, nproc = 16)
gs$leadingEdge <- vapply(gs$leadingEdge, paste, collapse = ';', FUN.VALUE = character(1))
gs$majorclass <- cls; gs$contrast <- 'age'; gs$family <- info$family; gs$ranked_gene_count <- length(ranked)
fwrite(gs, file.path(tmp, 'GO_BP_age.tsv'), sep = '\t', na = 'NA')
info$n_pathways_tested <- nrow(gs); info$warnings <- attributes(fit)$errors
info$packages <- setNames(lapply(c('variancePartition', 'lme4', 'lmerTest', 'edgeR', 'limma', 'fgsea', 'org.Hs.eg.db', 'GO.db', 'BiocParallel'),
                                 function(x) as.character(packageVersion(x))),
                          c('variancePartition', 'lme4', 'lmerTest', 'edgeR', 'limma', 'fgsea', 'org.Hs.eg.db', 'GO.db', 'BiocParallel'))
info$elapsed_sec <- round(as.numeric(difftime(Sys.time(), t0, units = 'secs')), 1)
info$status <- 'COMPUTED'
finish()
