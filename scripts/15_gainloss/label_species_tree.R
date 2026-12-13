# Rooted species tree for GeneRax: root on the outgroup, drop supports and branch lengths,
# label internal nodes N1..Nn and the Lamiaceae crown "LAMIACEAE" (its parent: "LAM_STEM_PARENT").
# Usage: Rscript label_species_tree.R IN.nwk OUTGROUP INGROUP.txt OUT.nwk
suppressPackageStartupMessages(library(ape))
a <- commandArgs(trailingOnly = TRUE)
tr <- read.tree(a[1]); tr$node.label <- NULL
tr <- root(tr, outgroup = a[2], resolve.root = TRUE)
tr$edge.length <- NULL
ing <- intersect(readLines(a[3]), tr$tip.label)
crown <- getMRCA(tr, ing)
stopifnot(length(prop.part(tr)[[crown - Ntip(tr)]]) == length(ing))   # Lamiaceae monophyletic
lab <- paste0("N", seq_len(tr$Nnode))
lab[crown - Ntip(tr)] <- "LAMIACEAE"
par <- tr$edge[tr$edge[, 2] == crown, 1]; lab[par - Ntip(tr)] <- "LAM_STEM_PARENT"
tr$node.label <- lab
write.tree(tr, a[4])
cat(sprintf("%s: %d tips, rooted on %s, binary = %s; Lamiaceae crown labelled (%d species)\n",
            a[4], Ntip(tr), a[2], is.binary(tr), length(ing)))
