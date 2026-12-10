# Usage: Rscript ST2_bactdating_summary.R <outdir>
suppressMessages({library(BactDating); library(ape); library(coda)})
out <- commandArgs(trailingOnly = TRUE)[1]
fs <- list.files(out, pattern = "chain[0-9]\\.rds$", full.names = TRUE)
sink(file.path(out, "bactdating_summary.txt"))
for (f in fs) {
  x <- readRDS(f); nm <- sub("\\.rds$", "", basename(f))
  cat("\n=====", nm, "=====\n")
  cat("names:", names(x), "\n")
  cat("record columns:", head(colnames(x$record), 8), "\n")
  n <- nrow(x$record); b <- (floor(n / 2) + 1):n
  cols <- intersect(c("mu", "sigma", "alpha"), colnames(x$record))
  m <- coda::mcmc(x$record[b, cols, drop = FALSE])
  cat("ESS:\n"); print(effectiveSize(m))
  if ("mu" %in% cols) cat("rate mu: median", median(x$record[b, "mu"]), " 95% CrI", quantile(x$record[b, "mu"], c(.025, .975)), "\n")
  if ("root" %in% colnames(x$record))
    cat("root date: median", median(x$record[b, "root"]), " 95% CrI", quantile(x$record[b, "root"], c(.025, .975)), "\n")
  tryCatch({
    ntip <- length(x$tree$tip.label)
    cat("CI row for root node:", x$CI[ntip + 1, ], "\n")
  }, error = function(e) cat("CI note:", conditionMessage(e), "\n"))
  tryCatch({ pdf(file.path(out, paste0(nm, "_trace.pdf")), 8, 6); plot(x, "trace"); dev.off() }, error = function(e) cat("trace plot failed:", conditionMessage(e), "\n"))
  tryCatch({ pdf(file.path(out, paste0(nm, "_tree.pdf")), 10, 14); plot(x, "treeCI", show.tip.label = FALSE); dev.off() }, error = function(e) cat("tree plot failed:", conditionMessage(e), "\n"))
}
cat("\n===== Model comparison =====\n")
s <- grep("strictgamma_chain1", fs, value = TRUE); r <- grep("arc_chain1", fs, value = TRUE)
if (length(s) && length(r)) print(tryCatch(modelcompare(readRDS(s), readRDS(r)), error = function(e) conditionMessage(e)))
sink()
cat("Wrote", file.path(out, "bactdating_summary.txt"), "\n")
