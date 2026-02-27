#' Generate multiple Heckman selection data
#'
#' `GeraHeckmanMulti()` generates a random sample from the multiple
#' Heckman selection model.
#'
#' @param n Number of observations to generate.
#' @param X A 3D design array of shape \eqn{(2, p+q, n)}.
#' @param Beta A block-diagonal regression coefficient matrix of dimension \eqn{(p+q, R)}.
#' @param Psi A positive definite correlation matrix \eqn{(R \times R)}.
#' @param rho Numeric in \eqn{(-1,1)}. Correlation parameter.
#' @param sigma Positive numeric standard deviation.
#' @param miss_rate Missing rate.
#'
#' @return A list with component:
#' \item{Y}{An array of shape \code{(2, R, n)} containing the generated data.}
#'
#' @examples
#' \donttest{
#' n <- 500
#' x1 <- cbind(1, rnorm(n))
#' w1 <- cbind(1, rnorm(n), rnorm(n))
#' x2 <- cbind(1, rnorm(n))
#' w2 <- cbind(1, rnorm(n), rt(n, 6))
#' x_list <- list(x1, x2)
#' w_list <- list(w1, w2)
#' beta_list  <- list(c(1, 0.5), c(1, 1.0))
#' gamma_list <- list(c(1, 0.3, -0.5), c(1, 0.5, -1.0))
#' design <- build_design(x_list, w_list)
#' X.c    <- design$X.c
#' Beta.c <- build_beta(beta_list, gamma_list)
#' phi <- 0.4; rho <- 0.7; sigma <- 2
#' q <- ncol(Beta.c)
#' Psi <- matrix(c(1, 0.7, 0.4, 0.7, 1 ,0.1,0.4, 0.1, 1),3,3)
#' cdata <- GeraHeckmanMulti(
#'   n = n, X = X.c, Beta = Beta.c,
#'   Psi = Psi, rho = rho, sigma = sigma, miss_rate=0.25
#' )
#' }
#'
#' @importFrom LaplacesDemon rmatrixnorm
#' @export
GeraHeckmanMulti <- function(n, X, Beta, Psi, rho, sigma, miss_rate = NULL) {
  p <- 2
  q <- ncol(Beta)
  rhoa   <- sigma * rho
  sigma2 <- sigma^2
  Sigma  <- matrix(c(sigma2, rhoa, rhoa, 1), ncol = 2)
  Psi    <- Psi

  X.or <- array(NA, dim = c(p, q, n))

  # ---------
  delta <- rep(0, q)
  if (!is.null(miss_rate)) {
    mr <- pmin(pmax(miss_rate, 1e-6), 1 - 1e-6)       # 0/1
    if (length(mr) == 1L) mr <- rep(mr, q)


    eta_mat <- matrix(NA_real_, n, q)
    for (i in 1:n) {
      Mi <- X[,,i] %*% Beta   # 2 x q
      eta_mat[i, ] <- Mi[2, ] #
    }

    # find delta for Pr(S<=0) = mean(pnorm(-(eta + delta))) = mr
    for (r in 1:q) {
      f <- function(d) mean(pnorm(-(eta_mat[, r] + d))) - mr[r]
      # 넉넉한 구간에서 root 찾기
      delta[r] <- uniroot(f, interval = c(-10, 10))$root
    }
  }

  # -------- data generation
  for (i in 1:n) {
    M <- X[,,i] %*% Beta        # 2 x q
    M[2, ] <- M[2, ] + delta    #
    X.or[,, i] <- LaplacesDemon::rmatrixnorm(M = M, U = Sigma, V = Psi)
  }

  #
  X.or[2,, ] <- (X.or[2,, ] > 0) + 0
  for (k in 1:n) {
    aa <- X.or[1,, k]
    idx0 <- which(X.or[2,, k] == 0)
    if (length(idx0) > 0) aa[idx0] <- 0
    X.or[1,, k] <- aa
  }

  list(Y = X.or)
}
