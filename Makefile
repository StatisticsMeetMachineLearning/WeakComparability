# SPDX-License-Identifier: Apache-2.0
# Usage: make demo | make reproduce | make check
RSCRIPT ?= Rscript

.PHONY: demo reproduce check
# Small run (about 10 seconds): 10 simulated data sets, 10 bootstrap resamples each
demo:
	$(RSCRIPT) R/main.R 10 10 2026
	$(RSCRIPT) tests/check_demo.R

# Full run as in the paper (500 data sets x 200 bootstrap resamples; takes several hours)
reproduce:
	$(RSCRIPT) R/main.R 500 200 2026

check:
	$(RSCRIPT) tests/check_demo.R
