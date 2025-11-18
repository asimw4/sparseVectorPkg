
# sparseVectorPkg

`SparseNumericPkg` implements an S4 `sparse_numeric` class for storing
numeric vectors with many zeros.

The package provides:

- Efficient storage of sparse numeric vectors
- Basic arithmetic: `+`, `-`, `*`
- Operations: `sparse_add()`, `sparse_sub()`, `sparse_mult()`,
  `sparse_crossprod()`
- Statistics: `mean()`, `norm()`, `standardize()`

## Installation

``` r
# after you push this repo to GitHub, install with:
# install.packages("remotes")
remotes::install_github("your-github-username/sparseVectorPkg")

```r
library(sparseVectorPkg)

x <- as(c(0, 5, 0, 2), "sparse_numeric")
y <- as(c(1, 0, 3, 0), "sparse_numeric")

x        # prints sparse info
mean(x)  # mean including zeros
norm(x)  # Euclidean norm

z <- sparse_add(x, y)
cp <- sparse_crossprod(x, y)

xs <- standardize(x)
as(xs, "numeric")  # dense standardized vector
```
