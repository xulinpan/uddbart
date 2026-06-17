if (!requireNamespace("testthat", quietly = TRUE)) {
  cat("testthat is not installed; skipping tests.\n")
  quit(save = "no", status = 0)
}

library(testthat)
library(uddbart)

test_check("uddbart")
