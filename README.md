mvHeckman
================

## mvHeckman

An R package for estimating multivariate Heckman selection models under
matrix-variate normal distributions.

## Installation

You can install mvHeckman from GitHub with:

``` r
remotes::install_github("heeju-lim/mvHeckman")
```

## Basic Features mvHeckman()

The package contains main function named mvHeckman() for R response
variables and n samples.

``` r
 fit <- mvHeckman(
   cdata     = prep$cdata,
   X.c       = X.c,
   X.list    = X.list,
   cc        = prep$cc,
   LS        = prep$LS,
   precision = 1e-3,
   MaxIter   = 10
 )
```

- cdata 3D array (2 x R x n): observed data (use 0 where missing).
- X.c 3D array (2 x (p+q) x n): concatenated block design (from
  build_design).
- X.list list of length R: per-response 3D design blocks .
- cc 3D array (2 x R x n): 1 if censored/missing, 0 if observed.
- LS 3D array (2 x R x n): upper limits for interval censoring.
- precision Convergence tolerance for the Aitken-accelerated loglik.
- MaxIter Max number of EM iterations.

## Example

This is a basic example which shows you how to fit the multiple Heckman
Model.

``` r
library(mvHeckman)
library(AER)

 data("PSID1976")
 ## Selection indicator
 cc <- ifelse(PSID1976$participation == "yes", 1, 0)

 ## Raw variables
 education  <- PSID1976$education
 heducation <- PSID1976$heducation
 city       <- ifelse(PSID1976$city == "yes", 1, 0)
 youngkids  <- PSID1976$youngkids
 tax        <- PSID1976$tax

 ## Multivariate responses (log-transformed, 0 if censored)
 y_wage  <- ifelse(PSID1976$wage  > 0, log(PSID1976$wage), 0)
 y_hour <- ifelse(PSID1976$hour > 0, log(PSID1976$hour), 0)

 ## Build multivariate response array
 Ylist <- list(y_wage, y_hour)
 Y     <- build_response(Ylist)

 ## Prepare data for the EM algorithm
 prep <- build_setup(Y)

 ## Design matrices
 x1 <- cbind(1, education, city)
 w1 <- cbind(1, education, city, youngkids, tax)

 x2 <- cbind(1, heducation, city)
 w2 <- cbind(1, heducation, city, youngkids, tax)

 x_list <- list(x1, x2)
 w_list <- list(w1, w2)

 design <- build_design(x_list, w_list)
 X.c    <- design$X.c
 X.list <- design$X.list

 ## Fit the multivariate Heckman model (reduced iterations for speed)
 fit <- mvHeckman(
   cdata     = prep$cdata,
   X.c       = X.c,
   X.list    = X.list,
   cc        = prep$cc,
   LS        = prep$LS,
   precision = 1e-3,
   MaxIter   = 1
 )
```

    ## [1] 1

``` r
 ## Print estimated Beta blocks and covariance matrices
 fit$Beta
```

    ##              [,1]        [,2]
    ##  [1,] -0.66175946  0.00000000
    ##  [2,]  0.11113376  0.00000000
    ##  [3,] -0.01364482  0.00000000
    ##  [4,] -0.02072717  0.00000000
    ##  [5,]  0.06417751  0.00000000
    ##  [6,] -0.10639593  0.00000000
    ##  [7,] -0.34172099  0.00000000
    ##  [8,] -0.81541695  0.00000000
    ##  [9,]  0.00000000  3.51274864
    ## [10,]  0.00000000  0.03759394
    ## [11,]  0.00000000 -0.12324261
    ## [12,]  0.00000000  1.01082093
    ## [13,]  0.00000000  0.00756453
    ## [14,]  0.00000000 -0.09250698
    ## [15,]  0.00000000 -0.32000685
    ## [16,]  0.00000000 -1.26776935

``` r
 fit$Sigma
```

    ##           [,1]      [,2]
    ## [1,] 3.5041888 0.5441983
    ## [2,] 0.5441983 1.0000000

``` r
 fit$Psi
```

    ##           [,1]      [,2]
    ## [1,] 1.0000000 0.4152963
    ## [2,] 0.4152963 1.0000000
