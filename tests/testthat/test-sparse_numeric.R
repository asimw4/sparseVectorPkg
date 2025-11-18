test_that("coercion between numeric and sparse_numeric works", {
  x_num <- c(0, 5, 0, 2)
  x <- as(x_num, "sparse_numeric")

  expect_s4_class(x, "sparse_numeric")
  expect_equal(as(x, "numeric"), x_num)
})

test_that("mean works for sparse vectors", {
  x <- as(c(0, 5, 0, 2), "sparse_numeric")
  expect_equal(mean(x), 1.75)

  # all zeros, nonzero length
  z <- new("sparse_numeric", value = numeric(), pos = integer(), length = 10L)
  expect_equal(mean(z), 0)
})

test_that("norm and sum work for sparse vectors", {
  x <- as(c(0, 5, 0, 2), "sparse_numeric")
  expect_equal(norm(x), sqrt(29))
  expect_equal(sum(x), 7)
})

test_that("arithmetic operations work", {
  x <- as(c(0, 5, 0, 2), "sparse_numeric")
  y <- as(c(1, 0, 3, 0), "sparse_numeric")

  expect_equal(as(x + y, "numeric"), c(1, 5, 3, 2))
  expect_equal(as(x - y, "numeric"), c(-1, 5, -3, 2))
  expect_equal(as(x * y, "numeric"), c(0, 0, 0, 0))
})

test_that("arithmetic on all-zero vectors works", {
  x <- as(c(0, 0, 0), "sparse_numeric")
  y <- as(c(0, 0, 0), "sparse_numeric")

  expect_equal(as(x + y, "numeric"), c(0, 0, 0))
  expect_equal(as(x * y, "numeric"), c(0, 0, 0))
})

test_that("arithmetic errors on unequal lengths", {
  x <- as(c(0, 5, 0, 2), "sparse_numeric")
  y <- as(c(1, 2, 3), "sparse_numeric")

  expect_error(sparse_add(x, y), "same length")
  expect_error(x + y, "same length")
})

test_that("standardize works for nontrivial vector", {
  x <- as(c(0, 5, 0, 2), "sparse_numeric")
  y <- standardize(x)
  dense_y <- as(y, "numeric")

  expect_true(abs(mean(dense_y)) < 1e-6)
  expect_true(sd(dense_y) > 0)
})

test_that("standardize handles constant vector (sd = 0)", {
  x <- as(c(3, 3, 3), "sparse_numeric")
  y <- standardize(x)
  dense_y <- as(y, "numeric")

  # everything should be zero after standardization
  expect_equal(dense_y, c(0, 0, 0))
  expect_equal(norm(y), 0)
})

test_that("zero-length and all-zero sparse vectors behave", {
  # length 0 vector
  x0 <- new("sparse_numeric",
            value  = numeric(),
            pos    = integer(),
            length = 0L)
  expect_true(is.na(mean(x0)))
  expect_equal(norm(x0), 0)

  # length 10 all-zero vector
  x10 <- new("sparse_numeric",
             value  = numeric(),
             pos    = integer(),
             length = 10L)
  expect_equal(mean(x10), 0)
  expect_equal(norm(x10), 0)
  expect_s4_class(standardize(x10), "sparse_numeric")
})

test_that("plot method runs with and without overlap", {
  x <- as(c(0, 5, 0, 2), "sparse_numeric")
  y_same <- as(c(0, 5, 0, 2), "sparse_numeric")
  y_diff <- as(c(1, 0, 3, 0), "sparse_numeric")

  # Just check that nothing errors and returns invisibly
  expect_invisible(plot(x, y_same))
  expect_invisible(plot(x, y_diff))
})

test_that("validity catches bad sparse_numeric objects", {
  # value and pos length mismatch
  expect_error(
    new("sparse_numeric",
        value  = c(1),
        pos    = integer(),
        length = 4L),
    "value and pos"
  )

  # length slot invalid (negative)
  expect_error(
    new("sparse_numeric",
        value  = numeric(),
        pos    = integer(),
        length = as.integer(-1)),
    "length must be a single nonnegative integer"
  )

  # pos out of range
  expect_error(
    new("sparse_numeric",
        value  = c(1),
        pos    = as.integer(5),
        length = 3L),
    "pos indices out of range"
  )

  # zero stored value
  expect_error(
    new("sparse_numeric",
        value  = c(0),
        pos    = as.integer(1),
        length = 1L),
    "stored values cannot be zero"
  )

  # pos not strictly increasing
  expect_error(
    new("sparse_numeric",
        value  = c(1, 2),
        pos    = as.integer(c(2, 2)),
        length = 3L),
    "strictly increasing"
  )
})

test_that("validity: repeated pos and zero values inside longer vector", {
  # value has a zero (should fail)
  expect_error(
    new("sparse_numeric",
        value = c(3, 0, 4),
        pos = as.integer(c(1, 2, 3)),
        length = 5L),
    "stored values cannot be zero"
  )

  # pos not strictly increasing for length > 2
  expect_error(
    new("sparse_numeric",
        value = c(1, 2, 3),
        pos = as.integer(c(1, 3, 3)),
        length = 5L),
    "strictly increasing"
  )

  # NA length
  expect_error(
    new("sparse_numeric",
        value = numeric(),
        pos = integer(),
        length = as.integer(NA)),
    "single nonnegative integer"
  )
})

test_that("internal helpers exercised via edge arithmetic", {
  # totally disjoint nonzeros
  x <- as(c(5, 0, 0, 0), "sparse_numeric")
  y <- as(c(0, 0, 7, 0), "sparse_numeric")

  # merge_addsub path where both have nonzeros but at different positions
  expect_equal(as(x + y, "numeric"), c(5, 0, 7, 0))
  expect_equal(as(x - y, "numeric"), c(5, 0, -7, 0))

  # intersect_mul: disjoint → returns all zeros
  expect_equal(as(x * y, "numeric"), c(0, 0, 0, 0))
})

test_that("standardize handles mixed zero and nonzero centered vals", {
  # this vector produces centered values s.t. some become zero
  x <- as(c(0, 0, 10, 10), "sparse_numeric")

  y <- standardize(x)
  dense <- as(y, "numeric")

  expect_true(abs(mean(dense)) < 1e-6)   # mean close to zero
  expect_true(sd(dense) > 0)             # variance non-zero
})

test_that("standardize handles many implicit zeros", {
  # long vector with only one nonzero
  x <- as(c(0, 0, 0, 50, rep(0, 20)), "sparse_numeric")

  y <- standardize(x)
  dense <- as(y, "numeric")

  expect_true(abs(mean(dense)) < 1e-6)
  expect_true(sd(dense) > 0)
})

test_that("sparse_crossprod works with and without overlap", {
  # no overlap
  x <- as(c(0, 5, 0, 2), "sparse_numeric")
  y <- as(c(1, 0, 3, 0), "sparse_numeric")
  expect_equal(sparse_crossprod(x, y), 0)

  # some overlap
  z <- as(c(0, 5, 0, 0), "sparse_numeric")
  w <- as(c(0, 2, 0, 0), "sparse_numeric")
  expect_equal(sparse_crossprod(z, w), 10)

  # both completely zero
  u <- as(c(0, 0, 0, 0), "sparse_numeric")
  expect_equal(sparse_crossprod(u, u), 0)
})

test_that("coercion from empty sparse_numeric to numeric works", {
  x <- new("sparse_numeric",
           value  = numeric(),
           pos    = integer(),
           length = 5L)
  dense <- as(x, "numeric")
  expect_equal(dense, rep(0, 5))
})

test_that("sum handles empty sparse vectors", {
  x <- new("sparse_numeric",
           value  = numeric(),
           pos    = integer(),
           length = 5L)
  expect_equal(sum(x), 0)
})
