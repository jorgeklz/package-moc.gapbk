test_that("geneexpr dataset loads with the expected structure", {
  data("geneexpr", package = "moc.gapbk")

  expect_type(geneexpr, "list")
  expect_named(geneexpr, c("expression", "go_sim", "process"))

  # expression: 100 genes by 20 conditions
  expect_true(is.matrix(geneexpr$expression))
  expect_equal(dim(geneexpr$expression), c(100L, 20L))
  expect_true(is.numeric(geneexpr$expression))

  # go_sim: square 100x100 matrix
  expect_true(is.matrix(geneexpr$go_sim))
  expect_equal(dim(geneexpr$go_sim), c(100L, 100L))

  # Symmetric within floating-point tolerance
  expect_true(isSymmetric(geneexpr$go_sim, tol = 1e-10))

  # Diagonal close to 1 (allow tiny floating point drift; unname to ignore
  # the row/column names that diag() inherits from the matrix dimnames)
  expect_equal(unname(diag(geneexpr$go_sim)), rep(1, 100L), tolerance = 1e-10)

  # Values bounded in [0, 1]
  expect_true(all(geneexpr$go_sim >= 0))
  expect_true(all(geneexpr$go_sim <= 1))

  # process: factor of length 100 with 5 levels
  expect_s3_class(geneexpr$process, "factor")
  expect_length(geneexpr$process, 100L)
  expect_equal(nlevels(geneexpr$process), 5L)
})

test_that("geneexpr can be used as input to moc.gapbk", {
  data("geneexpr", package = "moc.gapbk")

  d_expr <- as.matrix(stats::dist(geneexpr$expression, method = "euclidean"))
  d_go   <- 1 - geneexpr$go_sim

  set.seed(123)
  res <- moc.gapbk(d_expr, d_go, num_k = 5,
                   generation = 3, pop_size = 6)

  expect_named(res, c("population", "matrix.solutions", "clustering"))
  expect_true(nrow(res$matrix.solutions) == 100L)
  expect_true(ncol(res$matrix.solutions) >= 1L)
})
