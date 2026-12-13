# Lambda-class tree for CAFE5 (-y): same topology as the ultrametric tree, branch "lengths" replaced by
# the rate class of each branch: 2 = Lamiaceae (every branch whose descendants are all Lamiaceae,
# so the Lamiaceae stem included), 1 = outgroup / backbone branches.
# Usage: Rscript make_lambda_tree.R TREE_ULTRA.nwk INGROUP.txt OUT.nwk
suppressPackageStartupMessages(library(ape))
a <- commandArgs(trailingOnly = TRUE)
tr <- read.tree(a[1]); ing <- intersect(readLines(a[2]), tr$tip.label)
desc <- prop.part(tr)                                  # tips below each internal node
lab <- function(node) if (node <= Ntip(tr)) tr$tip.label[node] else tr$tip.label[desc[[node - Ntip(tr)]]]
cls <- sapply(tr$edge[, 2], function(n) if (all(lab(n) %in% ing)) 2L else 1L)
tr$edge.length <- cls; tr$node.label <- NULL
write.tree(tr, a[3])
cat(sprintf("%s: %d branches in class 2 (Lamiaceae, %d species), %d in class 1\n", a[3], sum(cls == 2), length(ing), sum(cls == 1)))
