# W8edMPGEE: Two-Stage Cluster Weighted GEE for Informative Cluster Sizes

<!-- badges: start -->
<!-- badges: end -->

The `W8edMPGEE` package implements a two-stage weighted Generalized Estimating Equations (GEE) approach to handle informative cluster sizes in longitudinal or clustered data analysis.

## Overview

In many clustered data settings, the size of a cluster (number of observations) may be related to the outcome of interest. Standard GEE methods can be biased in such "informative cluster size" scenarios. `W8edMPGEE` addresses this by:
1.  **Stage 1**: Estimating the correlation parameters using an unweighted GEE.
2.  **Stage 2**: Applying inverse cluster-size weights to ensure consistent estimation of regression parameters.

## Installation

You can install the development version of W8edMPGEE from GitHub (once available):

```r
# install.packages("devtools")
# devtools::install_github("username/W8edMPGEE")
```

## Basic Usage

```r
library(W8edMPGEE)

# Example with simulated data
set.seed(123)
n_clusters <- 50
cluster_sizes <- rpois(n_clusters, lambda = 5) + 1
id <- rep(1:n_clusters, times = cluster_sizes)
x <- rnorm(length(id))
y <- rpois(length(id), lambda = exp(0.5 + 0.3 * x))
data <- data.frame(id = id, x = x, y = y)

# Fit a two-stage weighted GEE
fit <- cwgee_2stg(y ~ x, data = data, id = "id", family = poisson())

# View results
summary(fit)
```

## License

This package is licensed under the [GPL (>= 3)](https://www.gnu.org/licenses/gpl-3.0.en.html) license.
