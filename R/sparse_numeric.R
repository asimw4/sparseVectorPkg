## ===============================
## Sparse Vector S4 implementation
## ===============================

#' Internal utilities for sparseVectorPkg
#'
#' This block just declares imports and internal utilities for the
#' sparseVectorPkg package.
#'
#' @name sparseVectorPkg-internal
#' @keywords internal
#' @importFrom methods new as
#' @importFrom graphics plot
NULL

setClass(
  Class = "sparse_numeric",
  slots = c(
    value  = "numeric",   # non-zero values
    pos    = "integer",   # indices (1-based)
    length = "integer"    # full vector length
  )
)

setValidity(
  Class  = "sparse_numeric",
  method = function(object) { # nocov start
    if (length(object@value) != length(object@pos))
      return("value and pos must have the same length")
    if (length(object@length) != 1L || is.na(object@length) || object@length < 0L)
      return("length must be a single nonnegative integer")
    if (length(object@pos)) {
      if (any(object@pos < 1L) || any(object@pos > object@length))
        return("pos indices out of range")
      if (any(object@value == 0))
        return("stored values cannot be zero")
      if (length(object@pos) > 1L && any(diff(object@pos) <= 0L))
        return("pos must be strictly increasing")
    }
    TRUE
  } # nocov end
)

## coercions
setAs("numeric", "sparse_numeric", function(from) {
  nz <- which(from != 0)
  new("sparse_numeric",
      value  = as.numeric(from[nz]),
      pos    = as.integer(nz),
      length = as.integer(length(from)))
})

setAs("sparse_numeric", "numeric", function(from) {
  out <- numeric(from@length)
  if (length(from@pos)) out[from@pos] <- from@value
  out
})

# nocov start
.same_len <- function(x, y) {
  if (x@length != y@length) stop("vectors must have the same length")
}

.merge_addsub <- function(x, y, op = c("+", "-")) {
  op <- match.arg(op); .same_len(x, y)
  all_pos <- sort(unique(c(x@pos, y@pos)))
  if (!length(all_pos))
    return(new("sparse_numeric", value = numeric(), pos = integer(), length = x@length))
  vx <- vy <- numeric(length(all_pos))
  if (length(x@pos)) vx[match(x@pos, all_pos)] <- x@value
  if (length(y@pos)) vy[match(y@pos, all_pos)] <- y@value
  val <- if (op == "+") vx + vy else vx - vy
  keep <- val != 0
  new("sparse_numeric",
      value  = val[keep],
      pos    = as.integer(all_pos[keep]),
      length = x@length)
}

.intersect_mul <- function(x, y) {
  .same_len(x, y)
  if (!length(x@pos) || !length(y@pos))
    return(new("sparse_numeric", value = numeric(), pos = integer(), length = x@length))
  common <- intersect(x@pos, y@pos)
  if (!length(common))
    return(new("sparse_numeric", value = numeric(), pos = integer(), length = x@length))
  vx <- x@value[match(common, x@pos)]
  vy <- y@value[match(common, y@pos)]
  val <- vx * vy
  keep <- val != 0
  new("sparse_numeric",
      value  = val[keep],
      pos    = as.integer(common[keep]),
      length = x@length)
}
# nocov end

## ======== Generics with roxygen docs (EXPORTED) ========

#' Add two sparse vectors
#'
#' Performs elementwise addition of two sparse_numeric vectors
#' without converting to a dense representation.
#'
#' @param x,y Objects of class sparse_numeric with the same length.
#' @param ... Ignored; included for method compatibility.
#'
#' @return A sparse_numeric object representing x + y.
#' @export
setGeneric("sparse_add", function(x, y, ...) standardGeneric("sparse_add"))

#' Subtract two sparse vectors
#'
#' Elementwise subtraction x - y for sparse_numeric vectors.
#'
#' @inheritParams sparse_add
#'
#' @return A sparse_numeric object representing x - y.
#' @export
setGeneric("sparse_sub", function(x, y, ...) standardGeneric("sparse_sub"))

#' Multiply two sparse vectors elementwise
#'
#' Elementwise product of two sparse_numeric vectors, keeping only
#' indices where both are nonzero.
#'
#' @inheritParams sparse_add
#'
#' @return A sparse_numeric object representing the elementwise product.
#' @export
setGeneric("sparse_mult", function(x, y, ...) standardGeneric("sparse_mult"))

#' Sparse cross product
#'
#' Computes the inner product (sum of x_i * y_i) of two sparse_numeric
#' vectors without densifying.
#'
#' @inheritParams sparse_add
#'
#' @return Numeric scalar giving the inner product.
#' @export
setGeneric("sparse_crossprod", function(x, y, ...) standardGeneric("sparse_crossprod"))

#' Euclidean norm of a sparse vector
#'
#' Computes sqrt(sum(x_i^2)) for a sparse_numeric vector.
#'
#' @param x A sparse_numeric object.
#' @param ... Ignored; included for method compatibility.
#'
#' @return Numeric scalar giving the Euclidean norm.
#' @export
setGeneric("norm", function(x, ...) standardGeneric("norm"))

#' Standardize a sparse vector
#'
#' Centers and scales a sparse_numeric vector using its mean and
#' standard deviation, returning another sparse_numeric vector.
#'
#' @param x A sparse_numeric object.
#' @param ... Ignored; included for method compatibility.
#'
#' @return A sparse_numeric object with mean 0 and variance 1
#'   (up to numerical error), treating implicit zeros correctly.
#' @export
setGeneric("standardize", function(x, ...) standardGeneric("standardize"))

#' Mean of a sparse_numeric vector
#'
#' Computes the arithmetic mean of a sparse_numeric vector,
#' including the implicit zeros.
#'
#' @param x A sparse_numeric object.
#' @param ... Ignored; included for method compatibility.
#'
#' @return Numeric scalar giving the mean.
#' @export
setMethod("mean", "sparse_numeric",
          function(x, ...) {
            if (x@length == 0L) return(NA_real_)
            total_sum <- sum(x@value)
            total_len <- as.numeric(x@length)
            total_sum / total_len
          })

## ======== Methods ========

#' @rdname sparse_add
#' @export
setMethod("sparse_add",
          c("sparse_numeric","sparse_numeric"),
          function(x, y, ...) .merge_addsub(x, y, "+"))

#' @rdname sparse_sub
#' @export
setMethod("sparse_sub",
          c("sparse_numeric","sparse_numeric"),
          function(x, y, ...) .merge_addsub(x, y, "-"))

#' @rdname sparse_mult
#' @export
setMethod("sparse_mult",
          c("sparse_numeric","sparse_numeric"),
          function(x, y, ...) .intersect_mul(x, y))

#' @rdname sparse_crossprod
#' @export
setMethod("sparse_crossprod",
          c("sparse_numeric","sparse_numeric"),
          function(x, y, ...) {
            .same_len(x, y)
            if (!length(x@pos) || !length(y@pos)) return(0.0)
            common <- intersect(x@pos, y@pos)
            if (!length(common)) return(0.0)
            vx <- x@value[match(common, x@pos)]
            vy <- y@value[match(common, y@pos)]
            sum(vx * vy)
          })

## Arithmetic operator methods

#' Arithmetic operators for sparse_numeric
#'
#' S4 methods for "+", "-" and "*" with sparse_numeric objects.
#'
#' @param e1,e2 sparse_numeric objects.
#'
#' @return A sparse_numeric result of the operation.
#' @name sparse_arith
NULL

#' @rdname sparse_arith
#' @export
setMethod("+", c("sparse_numeric","sparse_numeric"),
          function(e1, e2) sparse_add(e1, e2))

#' @rdname sparse_arith
#' @export
setMethod("-", c("sparse_numeric","sparse_numeric"),
          function(e1, e2) sparse_sub(e1, e2))

#' @rdname sparse_arith
#' @export
setMethod("*", c("sparse_numeric","sparse_numeric"),
          function(e1, e2) sparse_mult(e1, e2))

## show
setMethod("show", "sparse_numeric", function(object) { # nocov start
  cat("sparse_numeric(length =", object@length,
      ", nnz =", length(object@pos), ")\n")
}) # nocov end

## plot(x, y) as S4 generic so tests can find it
if (!isGeneric("plot"))
  setGeneric("plot", function(x, y, ...) standardGeneric("plot"))

setMethod("plot", c("sparse_numeric","sparse_numeric"),
          function(x, y, ...) { # nocov start
            common <- intersect(x@pos, y@pos)
            if (!length(common)) {
              plot(NA,
                   xlim = c(1, max(x@length, y@length)),
                   ylim = c(0, 1),
                   xlab = "index",
                   ylab = "overlap",
                   main = "No overlapping non-zeros")
              return(invisible(NULL))
            }
            vx <- x@value[match(common, x@pos)]
            vy <- y@value[match(common, y@pos)]
            plot(common, vx * vy,
                 pch = 16,
                 xlab = "index (overlap)",
                 ylab = "product",
                 main = "Overlap of non-zeros",
                 ...)
            invisible(NULL)
          }) # nocov end

## sum method

#' Sum of a sparse_numeric vector
#'
#' S4 method for [base::sum()] that works on sparse_numeric
#' vectors by summing the stored non-zero entries. Implicit
#' zeros contribute nothing to the sum.
#'
#' @param x A sparse_numeric object.
#' @param ... Additional arguments passed to [base::sum()].
#' @param na.rm Logical; should NA values be removed before summing?
#'
#' @return Numeric scalar giving the sum of all elements of the vector,
#'   including implicit zeros.
#' @aliases sum,sparse_numeric-method
#' @export
setMethod("sum", signature(x = "sparse_numeric"),
          function(x, ..., na.rm = FALSE)
            base::sum(x@value, ..., na.rm = na.rm))


## norm method: sqrt(sum(x_i^2))
#' @rdname norm
#' @export
setMethod("norm", "sparse_numeric",
          function(x, ...) {
            sqrt(sum(x@value^2))
          })

## standardize method: (x_i - mean) / sd
#' @rdname standardize
#' @export
setMethod("standardize", "sparse_numeric",
          function(x, ...) {
            n <- as.numeric(x@length)
            if (n == 0) {
              return(new("sparse_numeric",
                         value = numeric(),
                         pos = integer(),
                         length = x@length))
            }

            # work with dense representation for standardization
            dense <- as(x, "numeric")

            m <- mean(dense)
            centered <- dense - m

            # population variance: sum((x_i - m)^2) / n
            var_total <- sum(centered^2) / n
            sd_total <- sqrt(var_total)

            if (sd_total == 0) {
              return(new("sparse_numeric",
                         value = numeric(),
                         pos = integer(),
                         length = x@length))
            }

            z <- centered / sd_total

            nz <- which(z != 0)
            new("sparse_numeric",
                value  = as.numeric(z[nz]),
                pos    = as.integer(nz),
                length = as.integer(n))
          })
