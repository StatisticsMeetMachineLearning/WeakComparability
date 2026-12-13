# SPDX-License-Identifier: Apache-2.0
# Sanity check for `make demo`: the summary file exists and has the expected content.
f <- file.path("results", "summary.csv")
stopifnot(file.exists(f))
s <- read.csv(f)
stopifnot(nrow(s) == 2,
          all(c("method", "mean.estimate", "bias", "SD.of.estimates", "mean.bootstrap.SE", "coverage") %in% names(s)),
          all(is.finite(s$mean.estimate)), all(abs(s$bias) < 0.5), all(s$coverage >= 0 & s$coverage <= 1))
cat("demo output looks fine\n")
