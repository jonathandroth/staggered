# Exercise the internal helper directly; public estimators use another solver.
local({
  solve_svd <- getFromNamespace("solve_least_squares_svd", "staggered")
  check <- function(A, B, expected) {
    actual <- solve_svd(A, B)
    stopifnot(is.matrix(actual), identical(dim(actual), dim(expected)),
              all(is.finite(actual)),
              max(abs(actual - expected) / pmax(1, abs(expected))) < 5e-11)
  }

  A <- matrix(c(4, 1, 1, 3), 2, 2)
  B <- matrix(c(1, 2, 3, -1), 2, 2)
  check(A, B, solve(A, B))

  # Tall least squares and wide minimum-norm solutions, with multiple RHS.
  A <- rbind(diag(3), diag(3))
  B <- matrix(seq_len(12) / 7, 6, 2)
  expected <- crossprod(A, B) / 2
  check(A, B, expected)
  for (scale in c(1e-100, 1e100)) check(A * scale, B * scale, expected)
  A <- t(A)
  B <- matrix(seq_len(6) / 7, 3, 2)
  check(A, B, crossprod(A, B) / 2)

  # Rank-one and zero matrices have explicit pseudoinverse solutions.
  u <- c(1, -2, 3, 0.5)
  v <- c(2, -1, 0)
  B <- matrix(seq_len(8) / 7, 4, 2)
  check(outer(u, v), B,
        outer(v, as.numeric(crossprod(u, B))) / (sum(u^2) * sum(v^2)))
  check(matrix(0, 4, 3), B, matrix(0, 3, 2))

  # Preserve Eigen's default cutoff, on both sides of 3 * epsilon.
  eps <- .Machine$double.eps
  A <- diag(c(1, 30 * eps, 0.3 * eps))
  check(A, diag(3), diag(c(1, 1 / (30 * eps), 0)))
  check(A, A, diag(c(1, 1, 0)))

  # Exceed BDCSVD's small-matrix fallback size with fixed fixtures.
  set.seed(20261204)
  A <- matrix(rnorm(48 * 24), 48, 24)
  B <- matrix(rnorm(48 * 2), 48, 2)
  check(A, B, qr.solve(A, B))
  A <- t(A)
  B <- matrix(rnorm(24 * 2), 24, 2)
  check(A, B, crossprod(A, solve(tcrossprod(A), B)))
})
