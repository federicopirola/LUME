# Minimal test helpers (base R only).
.test_env <- new.env()
.test_env$failures <- 0L
expect_true <- function(cond, label) {
  ok <- isTRUE(cond)
  cat(if (ok) "  [ok]   " else "  [FAIL] ", label, "\n", sep = "")
  if (!ok) .test_env$failures <- .test_env$failures + 1L
  invisible(ok)
}
expect_close <- function(a, b, tol, label) {
  d <- max(abs(a - b))
  expect_true(is.finite(d) && d <= tol, sprintf("%s (max abs diff %.3g, tol %.3g)", label, d, tol))
}
section <- function(title) cat("\n==", title, "==\n")
test_summary <- function() {
  cat("\n", if (.test_env$failures == 0) "ALL TESTS PASSED" else paste(.test_env$failures, "TEST(S) FAILED"), "\n", sep = "")
  invisible(.test_env$failures == 0)
}
