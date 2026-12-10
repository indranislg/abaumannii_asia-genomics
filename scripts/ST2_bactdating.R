# Usage: Rscript ST2_bactdating.R <gubbins_prefix> <dates_csv> <nbIts> <outdir>
suppressMessages({library(BactDating); library(ape); library(coda); library(parallel)})
a <- commandArgs(trailingOnly = TRUE)
prefix <- a[1]; datesf <- a[2]; nbIts <- as.numeric(a[3]); out <- a[4]
dir.create(out, showWarnings = FALSE)

tree <- loadGubbins(prefix)
d <- read.csv(datesf, stringsAsFactors = FALSE)
dates <- d$date; names(dates) <- d$id
stopifnot(all(tree$tip.label %in% names(dates)))
dates <- dates[tree$tip.label]
cat("Tips:", length(tree$tip.label), " date range:", range(dates), "\n")

# Root-to-tip on a tree rooted at the best-fitting root
rt <- initRoot(tree, dates)
pdf(file.path(out, "root_to_tip.pdf"), 6, 5)
r <- roottotip(rt, dates, permTest = 10000)
dev.off()
sink(file.path(out, "root_to_tip.txt")); str(r); sink()
cat("Root-to-tip rate:", r$rate, " p:", r$pvalue, "\n")

# 4 chains in parallel (strict and relaxed clock, 2 seeds each)
jobs <- expand.grid(model = c("strictgamma", "arc"), seed = 1:2, stringsAsFactors = FALSE)
run1 <- function(i) {
  set.seed(jobs$seed[i])
  x <- bactdate(tree, dates, model = jobs$model[i], nbIts = nbIts, useRec = TRUE, showProgress = FALSE)
  saveRDS(x, file.path(out, sprintf("%s_chain%d.rds", jobs$model[i], jobs$seed[i])))
  TRUE
}
cat("Running", nrow(jobs), "chains in parallel...\n")
invisible(mclapply(seq_len(nrow(jobs)), run1, mc.cores = nrow(jobs), mc.set.seed = TRUE))
cat("Chains done. Now run ST2_bactdating_summary.R on", out, "\n")
