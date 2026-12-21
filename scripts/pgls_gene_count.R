#!/usr/bin/env Rscript
# Does the ploidy effect survive the size of the proteome?
#
# Every model run so far has ploidy, assembly quality and BUSCO duplication in
# it, but not the total number of genes.  The obvious question about the main
# result is whether polyploids carry more NLRs or simply more genes of every
# kind.  Three models answer it:
#
#   1  log(NLR)              ~ polyploid                  the published model
#   2  log(NLR)              ~ polyploid + log(genes)     the covariate
#   3  log(NLR / genes)      ~ polyploid                  the proportion
#
# Model 1 is here to be checked, not reported: if it does not reproduce the
# published fold change the script stops, because a disagreement there means
# the data or the tree is not the one the paper used, and models 2 and 3 would
# then be answering about some other dataset.

suppressPackageStartupMessages({library(ape); library(phylolm)})

args <- commandArgs(trailingOnly = TRUE)
getarg <- function(flag, default) {
  i <- match(flag, args); if (is.na(i) || i == length(args)) default else args[i + 1]
}
data_csv  <- getarg("--data",  "~/project/15_gainloss/pgls/fig1a_data.csv")
genes_tsv <- getarg("--genes", "genes_per_species.tsv")
tree_file <- getarg("--tree",  "~/project/15_gainloss/cafe/tree_ultra_106.nwk")
out_tsv   <- getarg("--out",   "pgls_gene_count.tsv")
tol       <- as.numeric(getarg("--tol", "0.03"))

# the published fold changes, to check model 1 against
PUB <- c(annevo_hmmer_complete_like = 1.87,
         annevo_hmmer_nbarc_only    = 1.98,
         nlr_annotator_complete     = 1.94)

d <- read.csv(path.expand(data_csv), stringsAsFactors = FALSE)
cat("columns in", basename(data_csv), ":\n  ", paste(names(d), collapse = ", "), "\n\n")

pick <- function(pats, what) {
  for (p in pats) { h <- grep(p, names(d), ignore.case = TRUE, value = TRUE)
                    if (length(h) >= 1) return(h[1]) }
  stop(sprintf("no column for %s; the columns are: %s", what,
               paste(names(d), collapse = ", ")), call. = FALSE)
}
sp_col   <- pick(c("^species$", "^taxon$", "^tip", "^label"), "the species name")
poly_col <- pick(c("^polyploid$", "polyploid", "^ploidy_bin"), "the polyploid flag")
cat("species column:", sp_col, " | polyploid column:", poly_col, "\n")

count_cols <- intersect(names(PUB), names(d))
if (!length(count_cols))
  count_cols <- grep("nbarc|complete|annotator", names(d), ignore.case = TRUE, value = TRUE)
if (!length(count_cols)) stop("no NLR count column found", call. = FALSE)
cat("count columns:", paste(count_cols, collapse = ", "), "\n\n")

g <- read.delim(path.expand(genes_tsv), stringsAsFactors = FALSE)
if (!all(c("species", "total_genes") %in% names(g)))
  stop("genes file needs columns species and total_genes", call. = FALSE)
d$.sp <- d[[sp_col]]
m <- match(d$.sp, g$species)
if (any(is.na(m)))
  stop(sprintf("%d species have no gene count: %s", sum(is.na(m)),
               paste(head(d$.sp[is.na(m)], 5), collapse = ", ")), call. = FALSE)
d$total_genes <- g$total_genes[m]

tr <- read.tree(path.expand(tree_file))
keep <- intersect(tr$tip.label, d$.sp)
if (length(keep) != nrow(d))
  stop(sprintf("tree and table share %d of %d species; first missing: %s",
               length(keep), nrow(d),
               paste(head(setdiff(d$.sp, tr$tip.label), 3), collapse = ", ")),
       call. = FALSE)
tr <- keep.tip(tr, keep)
rownames(d) <- d$.sp
d <- d[tr$tip.label, ]
d$polyploid <- as.numeric(d[[poly_col]])
cat(sprintf("%d species on the tree: %d polyploid, %d diploid\n",
            nrow(d), sum(d$polyploid == 1), sum(d$polyploid == 0)))
cat(sprintf("total genes per species: %d-%d, median %d\n\n",
            min(d$total_genes), max(d$total_genes),
            as.integer(median(d$total_genes))))

fit <- function(form, label, cnt) {
  f <- try(phylolm(form, data = d, phy = tr, model = "lambda"), silent = TRUE)
  if (inherits(f, "try-error")) {
    cat("  ", label, ": did not converge\n"); return(NULL)
  }
  s <- summary(f)$coefficients
  if (!"polyploid" %in% rownames(s)) { cat("  ", label, ": no polyploid term\n"); return(NULL) }
  est <- s["polyploid", "Estimate"]; p <- s["polyploid", "p.value"]
  data.frame(count = cnt, model = label, fold = exp(est), estimate = est,
             p = p, lambda = f$optpar, n = nrow(d),
             stringsAsFactors = FALSE)
}

rows <- list(); bad <- character()
for (cnt in count_cols) {
  d$.y <- as.numeric(d[[cnt]])
  if (any(!is.finite(d$.y)) || any(d$.y <= 0)) { bad <- c(bad, sprintf("%s has non-positive values", cnt)); next }
  b <- fit(log(.y) ~ polyploid, "1 baseline", cnt)
  if (!is.null(b)) {
    rows[[length(rows) + 1]] <- b
    if (cnt %in% names(PUB)) {
      diff <- abs(b$fold - PUB[[cnt]])
      cat(sprintf("check %-30s baseline %.3f-fold, published %.2f  -> %s\n",
                  cnt, b$fold, PUB[[cnt]],
                  if (diff <= tol) "agrees" else "DISAGREES"))
      if (diff > tol) bad <- c(bad, sprintf("%s: baseline %.3f vs published %.2f",
                                            cnt, b$fold, PUB[[cnt]]))
    }
  }
  r2 <- fit(log(.y) ~ polyploid + log(total_genes), "2 + log(total genes)", cnt)
  if (!is.null(r2)) rows[[length(rows) + 1]] <- r2
  d$.prop <- d$.y / d$total_genes
  r3 <- fit(log(.prop) ~ polyploid, "3 proportion of all genes", cnt)
  if (!is.null(r3)) rows[[length(rows) + 1]] <- r3
}

if (length(bad)) {
  cat("\nthe baseline does not reproduce the published result:\n")
  for (b in bad) cat("   ", b, "\n")
  cat("nothing written; the data or the tree is not the one the paper used,\n",
      "so the covariate models would be about a different dataset.\n")
  quit(status = 1)
}

res <- do.call(rbind, rows)
write.table(res, out_tsv, sep = "\t", quote = FALSE, row.names = FALSE)
cat("\nwrote", out_tsv, "\n\n")
for (cnt in unique(res$count)) {
  cat(cnt, "\n")
  s <- res[res$count == cnt, ]
  for (i in seq_len(nrow(s)))
    cat(sprintf("   %-26s %.2f-fold  p = %-10.3g lambda = %.2f\n",
                s$model[i], s$fold[i], s$p[i], s$lambda[i]))
}
cat("\nIf models 2 and 3 keep the effect, polyploids carry more NLRs than their\n",
    "proteome size explains. If it collapses in either, the published effect is\n",
    "largely genome-wide gene number and the text has to say so.\n")
