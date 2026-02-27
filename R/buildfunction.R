# =============================
# R/build_design.R
# =============================
#' Build block-structured 3D design array
#'
#' Constructs per-response 3D blocks
#'
#'
#' @param x_list A list of covariate vectors for the outcome equation. \eqn{p = \sum_{r=1}^{R} p_r}
#'
#' @param w_list A list of covariate vectors for the selection equation. \eqn{q = \sum_{r=1}^{R} q_r}
#'
#' @return A list with the following components:
#' \describe{
#'   \item{X.c}{
#'   A 3-dimensional numeric array of dimension \eqn{2 \times (p+q)\times n}.
#' The first array corresponds to outcome equations and the second array corresponds to selection equations.
#'}
#'   \item{X.list}{
#' R lists of 3-dimensional numeric arrays of dimension  \eqn{2 \times (p_r+q_r)\times n}
#'   }
#'}
#' @examples
#' \donttest{
#' set.seed(1)
#' w1 <- cbind(1, rnorm(n), rnorm(n))
#' x1<- cbind(w1[,1:2])
#' w2 <- cbind(1, rnorm(n), rt(n, 6))
#' x2<- cbind(w2[,1:2])
#' x_list <- list(x1, x2)
#' w_list <- list(w1, w2)
#' design <- build_design(x_list, w_list)
#' X.c    <- design$X.c
#' X.list <- design$X.list
#' }
#'
#' @export
build_design <- function(x_list, w_list) {
  stopifnot(length(x_list) == length(w_list))
  q <- length(x_list)
  n <- nrow(x_list[[1]])
  X.list <- vector("list", q)
  for (r in seq_len(q)) {
    x_r <- x_list[[r]]        # n x p_r
    w_r <- w_list[[r]]        # n x q_r
    pr  <- ncol(x_r); qr <- ncol(w_r)
    Xr  <- array(NA_real_, dim = c(2, pr + qr, n))
    for (i in 1:n) {
      Xr[,,i] <- rbind(c(x_r[i, ], rep(0, qr)),
                       c(rep(0, pr), w_r[i, ]))
    }
    X.list[[r]] <- Xr
  }
  total_cols <- sum(vapply(X.list, function(A) dim(A)[2], 0L))
  X.c <- array(NA_real_, dim = c(2, total_cols, n))
  col_start <- 1
  for (r in seq_len(q)) {
    k <- dim(X.list[[r]])[2]
    X.c[, col_start:(col_start + k - 1), ] <- X.list[[r]]
    col_start <- col_start + k
  }
  list(X.c = X.c, X.list = X.list)
}
# =============================
# R/build_beta.R
# =============================
#' Construct a block-diagonal coefficient matrix by columns
#'
#' @param beta_list A list of true parameter vectors for outcome equation
#'
#' @param gamma_list A list of true parameter vectors for selection equation
#'
#' @return A block-diagonal \eqn{(p+q) \times R} matrix for the \eqn{R} responses
#'   containing the stacked coefficient vectors,
#'   where \eqn{p = \sum_{r=1}^{R} p_r} and
#'   \eqn{q = \sum_{r=1}^{R} q_r}.
#'
#' @examples
#' \donttest{
#' beta_list  <- list(c(1, 0.5), c(1, 1.0), c(1, 2.0))
#' gamma_list <- list(c(1, 0.3, -0.5), c(1, 0.5, -1.0), c(1, 0.5,1))
#' Beta<-build_beta(beta_list, gamma_list)
#' }
#'
#' @export
build_beta <- function(beta_list, gamma_list) {
  stopifnot(length(beta_list) == length(gamma_list))
  q <- length(beta_list)
  blocks <- lapply(seq_len(q), function(r) c(beta_list[[r]], gamma_list[[r]]))
  as.matrix(Matrix::bdiag(blocks))
}


#' Build 3D response array
#'
#' @param y_list A list of the R multiple response vectors.
#' @return Numeric 3D array of shape \eqn{(2 \times R \times n)}.
#' @examples
#' \donttest{
#' library(AER)
#' data("PSID1976")
#' y_wage   <- ifelse(PSID1976$wage > 0, log(PSID1976$wage), 0)
#' y_h   <- ifelse(PSID1976$hours > 0, log(PSID1976$hours), 0)
#' Ylist <- list(y_wage, y_hwage)
#' Y <-build_response(Ylist)
#' }
#'
#' @export
build_response <- function(y_list) {
  stopifnot(length(y_list) >= 1)
  n <- length(y_list[[1]])
  for (r in seq_along(y_list)) stopifnot(length(y_list[[r]]) == n)

  q <- length(y_list)
  Y <- array(NA_real_, dim = c(2, q, n))

  for (r in seq_len(q)) {
    y <- y_list[[r]]
    d <- as.integer(y > 0)
    Y[1, r, ] <- y
    Y[2, r, ] <- d
  }
  Y
}


### preparing the data for the EM
#'
#' prepares the data for EM estimation by identifying censored observations.
#'
#' @param cdata list of preparing the data
#' @return A list containing:
#'   \describe{
#'     \item{cdata}{A modified 3D array of dimension (2 × R × n)
#'       storing the transformed response values used in the
#'       truncated normal E-step.}
#'     \item{cc}{A 3D censoring indicator array of dimension (2 × R × n) ,
#'       where 1 indicates censored/missing and 0 indicates observed.}
#'     \item{LS}{A (2 × R × n) array of upper truncation limits.
#' \code{Inf} indicates no censoring; the value 10 is an initial value.}
#'     \item{cont}{An (n × 1) vector giving the number of censored
#'       entries for each observation.}
#'   }
#' @examples
#' \donttest{
#' library(AER)
#' data("PSID1976")
#' y_wage   <- ifelse(PSID1976$wage > 0, log(PSID1976$wage), 0)
#' y_h   <- ifelse(PSID1976$hours > 0, log(PSID1976$hours), 0)
#' Ylist <- list(y_wage, y_hwage)
#' Y <-build_response(Ylist)
#' prep <- build_setup(Y)
#' }
#'
#' @export
build_setup<-function(cdata){
  p<-dim(cdata)[1]
  q<-dim(cdata)[2]
  n<-dim(cdata)[3]

  cc <-  array(data = 1, dim = c(p,q,n))
  LS <-array(data = 10, dim = c(p,q,n))
  cont<- matrix(0,n,1)
  for (k in 1:n) {
    aa<- cdata[1,,k]
    bb<- cc[1,,k]
    dd<- LS[1,,k]
    aa[which(cdata[2,,k] == 0)] <- -Inf # zero for missing
    dd[which(cdata[2,,k] == 0)] <- +Inf
    LS[1,,k]<-dd
    cdata[1,,k]<-aa
    bb[which(cdata[2,,k] == 1)] <-0
    cc[1,,k]<-bb

    dd<- LS[2,,k]
    dd[which(cdata[2,,k] == 0)] <- 0
    LS[2,,k]<-dd
    dd[which(cdata[2,,k] == 1)] <- Inf
    LS[2,,k]<-dd


    aa<- cdata[2,,k]

    aa[which(cdata[2,,k] == 0)] <- -Inf
    cdata[2,,k]<-aa
    aa[which(cdata[2,,k] == 1)] <- 0
    cdata[2,,k]<-aa
    cont[k]<-sum(cc[,,k])
  }

  return(list(cdata=cdata,cc=cc, LS=LS,cont=cont))
}

