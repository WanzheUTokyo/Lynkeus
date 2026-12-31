#!/usr/bin/env Rscript
# Figure 6d: enrichment of the members of synapse organization (GO:0050808) along the macula-periphery ranking of bipolar cells (fgsea).
# Writes the enrichment record and the members of the ranking to the source data of Figure 6.

HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(HERE, "..", "common", "lynkeus_common.R"))
suppressPackageStartupMessages({ library(fgsea) })
SRC <- src_path("Fig6"); dir.create(SRC, showWarnings = FALSE, recursive = TRUE)
EDG <- rel_path("analyses/macula_periphery/c8_6c_edger_macula_vs_periphery.tsv"); VOL <- rel_path("analyses/figure_inputs/Figure6/base/data/6c_volcano.tsv")
MEM <- src_path("inputs", "program_gene_members.tsv"); stopifnot(file.exists(MEM))
sha <- function(f) sub(" .*", "", system2("sha256sum", shQuote(f), stdout = TRUE))
ed <- fread(EDG); vo <- fread(VOL); mem <- fread(MEM)[program_id == "BC_synapse"]
tf <- function(v) tolower(as.character(v)) %in% c("true", "1")
stopifnot(nrow(ed) == 14916, !anyDuplicated(ed$gene), !anyNA(ed$F), !anyNA(ed$logFC), all(ed$F >= 0), nrow(vo) == 14916, setequal(vo$gene, ed$gene),
          nrow(mem) == 568, uniqueN(mem$go_id) == 1, mem$go_id[1] == "GO:0050808", !anyDuplicated(mem$gene), sum(tf(mem$in_input)) == 562)
vo <- vo[match(ed$gene, gene)]; stopifnot(max(abs(vo$logFC - ed$logFC)) < 1e-9)
ed[, `:=`(stat = sign(logFC) * sqrt(F), foreign = tf(vo$foreign), sig = tf(vo$display_significant), in_set = gene %in% mem$gene)]
stopifnot(!anyNA(ed$stat), sum(ed$sig) == 5740)
run <- function(d, tag) {
  st <- sort(stats::setNames(d$stat, d$gene), decreasing = TRUE); s <- intersect(mem$gene, names(st))
  set.seed(20261221)
  r <- fgsea::fgseaMultilevel(pathways = list(BC_synapse = s), stats = st, minSize = 15, maxSize = 2000, eps = 0, nPermSimple = 10000, nproc = 1)
  stopifnot(nrow(r) == 1)
  list(run = tag, genes_ranked = length(st), set_members_in_the_ranking = length(s), ES = r$ES, NES = r$NES, pval = r$pval, log2err = r$log2err, leading_edge = length(r$leadingEdge[[1]]),
       statistic_range = range(st), ties_in_the_statistic = sum(duplicated(st)),
       members_significant_macula_high = d[in_set == TRUE & sig == TRUE & logFC > 0, .N], members_significant_periphery_high = d[in_set == TRUE & sig == TRUE & logFC < 0, .N])
}
res <- list(script = "fig6/prep_fig6d_enrichment.R", fgsea_version = as.character(packageVersion("fgsea")), R_version = R.version.string,
            inputs = list(c8_6c_edger_macula_vs_periphery.tsv = sha(EDG), `6c_volcano.tsv` = sha(VOL), program_gene_members.tsv = sha(MEM)),
            go_id = mem$go_id[1], go_name = "synapse organization", set_members = nrow(mem), set_members_in_model_input = sum(tf(mem$in_input)),
            statistic = "sign(logFC) * sqrt(F)", method = "fgsea::fgseaMultilevel(eps = 0, nPermSimple = 10000, minSize = 15, maxSize = 2000, nproc = 1), two-sided", seed = 20261221,
            primary_all_tested_genes = run(ed, "all 14,916 tested genes"),
            sensitivity_without_neighbouring_type_genes = run(ed[foreign == FALSE], "without the genes flagged as enriched in a neighbouring cell type"))
tmp <- file.path(SRC, ".Fig6d_enrichment.json.tmp"); jsonlite::write_json(res, tmp, auto_unbox = TRUE, digits = NA, pretty = TRUE); stopifnot(file.rename(tmp, file.path(SRC, "Fig6d_enrichment.json")))
mm <- ed[in_set == TRUE, .(gene, logFC, F, PValue, FDR, statistic = stat, significant_in_the_volcano = sig, neighbouring_type_enriched = foreign)][order(-statistic)]
tmp <- file.path(SRC, ".Fig6d_synapse_members.tsv.tmp"); fwrite(mm, tmp, sep = "\t"); stopifnot(file.rename(tmp, file.path(SRC, "Fig6d_synapse_members.tsv")))
p <- res$primary_all_tested_genes; s <- res$sensitivity_without_neighbouring_type_genes
cat(sprintf("primary: %d genes, %d set members, ES %.4f, NES %.3f, P %.3g; sensitivity: %d genes, %d members, ES %.4f, NES %.3f, P %.3g\n",
            p$genes_ranked, p$set_members_in_the_ranking, p$ES, p$NES, p$pval, s$genes_ranked, s$set_members_in_the_ranking, s$ES, s$NES, s$pval))
cat("FIG6D ENRICHMENT DONE\n")
