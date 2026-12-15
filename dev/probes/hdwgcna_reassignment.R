# Compare WGCNA's two public workflows with a candidate in the wrong input block.
# Run with WGCNA 1.74. No TOM files are written.
suppressMessages(library(WGCNA))
stopifnot(as.character(packageVersion("WGCNA")) == "1.74")
set.seed(91)
a <- rep(c(1, -1), each = 32)
b <- rep(rep(c(1, -1), each = 16), 2)
x <- cbind(matrix(rep(a, 12), 64), a + 1.4 * b, matrix(rep(b, 12), 64)) +
  matrix(rnorm(1600, sd = 0.08), 64)
blocks <- rep(1:2, c(13, 12))
for (threshold in c(0, 1e-4)) {
  common <- list(blocks = blocks, power = 2, networkType = "signed", TOMType = "signed",
                 pamStage = FALSE, minModuleSize = 5, mergeCutHeight = 0, numericLabels = TRUE,
                 nThreads = 1, verbose = 0)
  single <- do.call(blockwiseModules, c(list(datExpr = x, reassignThreshold = threshold), common))
  consensus <- do.call(blockwiseConsensusModules,
                       c(list(multiExpr = list(list(data = x)), reassignThresholdPS = threshold,
                              saveIndividualTOMs = FALSE, useDiskCache = FALSE), common))
  moved <- function(result) unname(result$colors[13] == result$colors[14])
  cat(sprintf("threshold=%g blockwiseModules=%s blockwiseConsensusModules=%s\n",
              threshold, moved(single), moved(consensus)))
}
