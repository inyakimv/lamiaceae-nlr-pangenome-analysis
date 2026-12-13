# Phylogenetic regression (PGLS, Pagel's lambda) of NLR counts on ploidy, with assembly-quality covariates.
# Replaces the non-phylogenetic Mann-Whitney test of Fig. 1a (diploid vs polyploid).
# Usage: Rscript pgls_nlr_ploidy.R TREE_ULTRA.nwk INGROUP.txt COUNTS.csv PLOIDY.csv QC.csv OUT_PREFIX
#   COUNTS.csv : results_tables/nlr_method_comparison_detailed.csv  (genome, nlr_annotator_complete, annevo_hmmer_* ...)
#   PLOIDY.csv : metadata/ploidy/ploidy.csv                         (species, ploidy = 2x/4x/..., status)
#   QC.csv     : 01_qc/qc_summary.csv                               (assembly_file, sum_len_bp, N50, busco_* ...)
# Only species in INGROUP.txt and the tree are used (Paraleonurus and outgroups drop out).
suppressPackageStartupMessages({ library(ape); library(phylolm) })
a <- commandArgs(trailingOnly = TRUE)
if (length(a) != 6) stop("usage: Rscript pgls_nlr_ploidy.R TREE INGROUP COUNTS PLOIDY QC OUT_PREFIX")
sp_from_asm <- function(x) sub("_genomic$", "", sub("^GC[AF]_[0-9]+\\.[0-9]+_", "", x))

tr  <- read.tree(a[1]); ing <- readLines(a[2])
cnt <- read.csv(a[3], check.names = FALSE); cnt$species <- sp_from_asm(cnt$genome)
plo <- read.csv(a[4], check.names = FALSE); plo$species <- gsub(" ", "_", plo$species)
qc  <- read.csv(a[5], check.names = FALSE); qc$species <- sp_from_asm(qc$assembly_file)
plo$ploidy_level <- as.numeric(sub("x$", "", plo$ploidy))

d <- Reduce(function(x, y) merge(x, y, by = "species"),
            list(cnt, plo[, c("species", "ploidy", "ploidy_level")],
                 qc[, c("species", "sum_len_bp", "N50", "busco_complete_pct", "busco_duplicated_pct")]))
d <- d[d$species %in% intersect(ing, tr$tip.label), ]
miss <- setdiff(intersect(ing, tr$tip.label), d$species)
if (length(miss)) cat("WARNING: ingroup species without data (dropped):", paste(miss, collapse = ", "), "\n")
rownames(d) <- d$species
d$polyploid  <- as.integer(d$ploidy_level > 2)
d$log_gsize  <- log10(d$sum_len_bp / 1e6)
d$log_N50    <- log10(d$N50)
t2 <- keep.tip(tr, d$species)
cat(sprintf("%d Lamiaceae species: %d diploid, %d polyploid (%s)\n", nrow(d), sum(d$polyploid == 0),
            sum(d$polyploid == 1), paste(d$species[d$polyploid == 1], collapse = ", ")))
cat(sprintf("collinearity check: r(polyploid, log genome size) = %.2f; r(polyploid, BUSCO duplicated) = %.2f\n",
            cor(d$polyploid, d$log_gsize), cor(d$polyploid, d$busco_duplicated_pct)))

counts <- intersect(c("annevo_hmmer_nbarc_only", "annevo_hmmer_complete_like", "nlr_annotator_complete"), names(d))
forms <- list(
  "ploidy"                         = "~ polyploid",
  "ploidy + genome size"           = "~ polyploid + log_gsize",
  "ploidy + genome size + quality" = "~ polyploid + log_gsize + log_N50 + busco_complete_pct",
  "ploidy level (numeric)"         = "~ log2(ploidy_level)")
rows <- list()
for (cn in counts) {
  d$y <- log10(d[[cn]])
  # phylogenetic signal of the response alone: lambda (ML) and LRT against lambda = 0
  m0  <- phylolm(y ~ 1, data = d, phy = t2, model = "lambda")
  ll0 <- logLik(lm(y ~ 1, data = d))[1]
  p_sig <- pchisq(2 * (m0$logLik - ll0), df = 1, lower.tail = FALSE)
  mw <- wilcox.test(d[[cn]][d$polyploid == 1], d[[cn]][d$polyploid == 0], exact = FALSE)$p.value
  cat(sprintf("\n== %s: lambda(log count) = %.2f (LRT vs 0: p = %.2g); Mann-Whitney diploid vs polyploid p = %.3g\n",
              cn, m0$optpar, p_sig, mw))
  for (nm in names(forms)) {
    f <- as.formula(paste("y", forms[[nm]]))
    pg <- phylolm(f, data = d, phy = t2, model = "lambda")
    ols <- lm(f, data = d)
    st <- summary(pg)$coefficients; so <- summary(ols)$coefficients
    term <- rownames(st)[2]
    eff <- 10^st[term, "Estimate"]
    cat(sprintf("  %-31s %s: x%.2f per unit (PGLS p = %.3g, lambda = %.2f) | OLS p = %.3g\n",
                nm, term, eff, st[term, "p.value"], pg$optpar, so[term, "Pr(>|t|)"]))
    for (tm in rownames(st)[-1])
      rows[[length(rows) + 1]] <- data.frame(count = cn, model = nm, term = tm,
        estimate_log10 = st[tm, "Estimate"], fold_change = 10^st[tm, "Estimate"], se = st[tm, "StdErr"],
        p_pgls = st[tm, "p.value"], lambda = pg$optpar, p_ols = so[tm, "Pr(>|t|)"], n = nrow(d),
        aic_pgls = pg$aic, mann_whitney_p = mw, lambda_response = m0$optpar, lambda_response_p = p_sig)
  }
}
res <- do.call(rbind, rows)
write.table(res, paste0(a[6], "_pgls.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.csv(d[, c("species", "ploidy", "polyploid", counts, "sum_len_bp", "N50", "busco_complete_pct")],
          paste0(a[6], "_data.csv"), row.names = FALSE)
cat(sprintf("\nwrote %s_pgls.tsv and %s_data.csv\n", a[6], a[6]))
