# Short changes and the permutation test of CBS (DNAcopy), as CNVkit runs it.
#
# CNVkit segments with DNAcopy's segment() at alpha = 1e-4 (its default) and
# DNAcopy's defaults otherwise: below nmin = 200 markers, the p-value of a
# change-point comes from nperm = 10,000 permutations of the markers of the
# segment. When k markers stand far from the n - k others, a permutation gives
# as large a statistic only if it places the k markers next to each other on
# the circle of CBS, which happens with probability k! / ((n - 1) ... (n - k + 1)).
# That probability is a floor under the p-value: a change of k markers is never
# split off while it is above alpha, however large the change.
#
# This script segments simulated series of n markers (Gaussian noise of SD
# 0.12 in log2) whose last k markers are deleted (log2 -1.1, nine SDs), and
# reports how often CBS splits them off, beside the floor.
#
# Usage: Rscript benchmarks/cbs_short_changes.R > cbs_short_changes.md
suppressMessages(library(DNAcopy))
set.seed(1)
reps <- 20
splits <- function(y, alpha) {
  cna <- CNA(y, rep("1", length(y)), seq_along(y) * 1000, data.type = "logratio",
             sampleid = "s")
  nrow(segment(cna, alpha = alpha, verbose = 0)$output) > 1
}
cat("# Short changes and the permutation test of CBS\n\n")
cat(sprintf("DNAcopy %s, %d series per row; the k last of n markers deleted.\n\n",
            as.character(packageVersion("DNAcopy")), reps))
cat("| n | k | Floor of the p-value | Split, alpha 1e-4 | Split, alpha 1e-2 |\n")
cat("|---|---|---|---|---|\n")
for (n in c(11, 33, 66)) {
  for (k in 2:6) {
    floor_p <- factorial(k) / prod((n - 1):(n - k + 1))
    shares <- sapply(c(1e-4, 1e-2), function(alpha) {
      mean(replicate(reps, splits(c(rnorm(n - k, 0, 0.12), rnorm(k, -1.1, 0.12)), alpha)))
    })
    cat(sprintf("| %d | %d | %.2g | %.0f %% | %.0f %% |\n", n, k, floor_p,
                100 * shares[1], 100 * shares[2]))
  }
}
