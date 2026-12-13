# Make an ultrametric (time-scaled) species tree for CAFE5 from the ASTRAL-Pro tree.
# Usage: Rscript make_ultrametric.R IN.nwk OUTGROUP ROOT_AGE_MA OUT.nwk
# Penalised likelihood (ape::chronos, correlated model, lambda = 1) with the root fixed at ROOT_AGE_MA.
# Root age: asterid orders (incl. Solanales vs Lamiales) diverged 128-106 Ma (Bremer 2009, The Timetree of Life);
# run with both bounds - ancestral copy numbers in CAFE5 depend on relative, not absolute, branch lengths.
suppressPackageStartupMessages(library(ape))
a <- commandArgs(trailingOnly = TRUE)
if (length(a) != 4) stop("usage: Rscript make_ultrametric.R IN.nwk OUTGROUP ROOT_AGE_MA OUT.nwk")
tr <- read.tree(a[1])
tr$node.label <- NULL
tr <- root(tr, outgroup = a[2], resolve.root = TRUE)
if (is.null(tr$edge.length)) stop("input tree has no branch lengths")
tr$edge.length[is.na(tr$edge.length) | tr$edge.length <= 0] <- 1e-4   # chronos needs positive lengths
age <- as.numeric(a[3])
cal <- makeChronosCalib(tr, node = "root", age.min = age, age.max = age)
set.seed(1)
ch <- chronos(tr, lambda = 1, model = "correlated", calibration = cal, quiet = TRUE,
              control = chronos.control(iter.max = 1e4, eval.max = 1e4, dual.iter.max = 100))
ch <- as.phylo(ch); class(ch) <- "phylo"; ch$node.label <- NULL
stopifnot(is.ultrametric(ch, tol = 1e-6), is.binary(ch))
write.tree(ch, a[4], digits = 6)
cat(sprintf("%s: %d tips, root age %.1f Ma, ultrametric = %s\n", a[4], Ntip(ch),
            max(node.depth.edgelength(ch)), is.ultrametric(ch, tol = 1e-6)))
lam <- getMRCA(ch, setdiff(ch$tip.label, c(a[2], "Olea_europaea", "Antirrhinum_majus", "Sesamum_indicum",
                                            "Erythranthe_guttata", "Paulownia_tomentosa")))
cat(sprintf("crown Lamiaceae age in this tree: %.1f Ma\n",
            max(node.depth.edgelength(ch)) - node.depth.edgelength(ch)[lam]))
