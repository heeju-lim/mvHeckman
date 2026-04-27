#' EM for Multiple Heckman (Beta block-diagonal)
#'
#' Fits the multiple Heckman selection model via the EM algorithm.
#'
#' @param cdata 3D array (2 x R x n): observed data (use 0 where missing).
#' @param X.c 3D array (2 x (p+q) x n): concatenated block design (from build_design).
#' @param X.list list of length R: per-response 3D design blocks \eqn{(2 \times (p_r+q_r)\times n)}.
#' @param cc 3D array (2 x R x n): 1 if censored/missing, 0 if observed.
#' @param LS 3D array (2 x R x n): upper limits for interval censoring.
#' @param precision Convergence tolerance for the Aitken-accelerated loglik.
#' @param MaxIter Max number of EM iterations.
#' @return An object of class with components Beta, Sigma, Psi, cdataPred, loglik, BIC, iter.
#' @examples
#' \donttest{
#' @examples
#' \donttest{
#' ##------------------------------------------------------------
#' ## Example: Multivariate Heckman Selection Model on PSID1976
#' ##------------------------------------------------------------
#' if (requireNamespace("AER", quietly = TRUE)) {
#' data("PSID1976", package = "AER")
#' ## Selection indicator
#' cc <- ifelse(PSID1976$participation == "yes", 1, 0)
#'
#' ## Raw variables
#' education  <- PSID1976$education
#' heducation <- PSID1976$heducation
#' city       <- ifelse(PSID1976$city == "yes", 1, 0)
#' youngkids  <- PSID1976$youngkids
#' tax        <- PSID1976$tax
#'
#' ## Multivariate responses (log-transformed, 0 if censored)
#' y_wage  <- ifelse(PSID1976$wage  > 0, log(PSID1976$wage), 0)
#' y_hour <- ifelse(PSID1976$hour > 0, log(PSID1976$hour), 0)
#'
#' ## Build multivariate response array
#' Ylist <- list(y_wage, y_hour)
#' Y     <- build_response(Ylist)
#'
#' ## Prepare data for the EM algorithm
#' prep <- build_setup(Y)
#'
#' ## Design matrices
#' x1 <- cbind(1, education, city)
#' w1 <- cbind(1, education, city, youngkids, tax)
#'
#' x2 <- cbind(1, heducation, city)
#' w2 <- cbind(1, heducation, city, youngkids, tax)
#'
#' x_list <- list(x1, x2)
#' w_list <- list(w1, w2)
#'
#' design <- build_design(x_list, w_list)
#' X.c    <- design$X.c
#' X.list <- design$X.list
#'
#' ## Fit the multivariate Heckman model (reduced iterations for speed)
#' fit <- mvHeckman(
#'   cdata     = prep$cdata,
#'   X.c       = X.c,
#'   X.list    = X.list,
#'   cc        = prep$cc,
#'   LS        = prep$LS,
#'   precision = 1e-3,
#'   MaxIter   = 10
#' )
#'
#' ## Print estimated Beta blocks and covariance matrices
#' fit$Beta
#' fit$Sigma
#' fit$Psi
#' }}
#' @import Matrix
#' @importFrom stats optimize
#' @importFrom matrixNormal vec
#' @importFrom MomTrunc meanvarTMD
#' @importFrom Matrix bdiag nearPD chol
#' @export
mvHeckman<-function(cdata, X.c, X.list, cc, LS, precision=0.0000001, MaxIter=50){

  ## cdata: if censoring it should contain the lower limit, if missing use 0 (array)
  ## cc: indicator matrix 1: censoring 0: observed    (array)
  ## LS: superior Limit of the interval censoring, if missing then use +Inf   (array)
  ## precision:  is the precision used in the convergence
  ## MaxIter: Maximum number of iterations
  ### X matrix of covariates with structure of dimension

  p<-dim(cdata)[1]
  q<-dim(cdata)[2]
  n<-dim(cdata)[3]
  s<- dim(X.c)[2]
  pp<-matrix(0,q,1)
  cdata1<-cdata
  for(r in 1:q){
    pp[r]<-dim(X.list[[r]])[2]
  }

  loglik<-numeric()
  criterio<-1
  count<-0

  # initial values
  Beta<-matrix(0,s,q)

  mu<-array(data = 0, dim = c(p,q,n))

  Psi<-diag(q)
  Sigma<-diag(p)

  Vari<- kronecker(Psi,Sigma)

  while(criterio > precision){

    count <- count + 1
    print(count)

    suma0<-list()
    suma00<-list()
    for(r in 1:q){
      suma0[[r]]<-matrix(0,pp[r],1)
      suma00[[r]]<-matrix(0,pp[r],pp[r])
    }
    suma2<-matrix(0,q,q)
    suma3<-matrix(0,p,p)


    for (j in 1:n){
      cc1<-as.vector(matrixNormal::vec(cc[,,j]))
      LS1<-as.vector(matrixNormal::vec(LS[,,j]))
      y1<-as.vector(matrixNormal::vec(cdata[,,j]))
      mu1<- as.vector(matrixNormal::vec(mu[,,j]))
      X1<- X.c[,,j]

      for(r in 1:q){
        suma00[[r]]<- suma00[[r]]+  t(X.list[[r]][,,j])%*%solve(Sigma)%*%X.list[[r]][,,j]
      }


      if(sum(cc1)==0){
        omega<- matrix(y1,p,q)
        for(r in 1:q){
          suma0[[r]]<- suma0[[r]] + t(X.list[[r]][,,j])%*%solve(Sigma)%*%matrix(omega[,r],p,1)
        }
      }

      if(sum(cc1) >= 1){

        if(sum(cc1) == p*q) {
          muc  <- mu1
          Sc   <- Vari
          aux  <- MomTrunc::meanvarTMD(y1,LS1,muc,Sc,dist="normal")
          tuy  <- aux$mean
          cdata1[,,j]<- matrix(tuy,p,q)

        } else {
          muc <- mu1[cc1==1]+Vari[cc1==1,cc1==0]%*%solve(Vari[cc1==0,cc1==0])%*%(y1[cc1==0]-mu1[cc1==0])
          Sc  <- Vari[cc1==1,cc1==1]-Vari[cc1==1,cc1==0]%*%solve(Vari[cc1==0,cc1==0])%*%Vari[cc1==0,cc1==1]
          Sc  <- (Sc+t(Sc))/2
          aux <- MomTrunc::meanvarTMD(y1[cc1==1],LS1[cc1==1],muc,Sc,dist="normal")
          tuy <- matrix(y1,p*q,1)
          tuy[cc1==1] <- aux$mean
          cdata1[,,j]<- matrix(tuy,p,q)
        }
        omega<- matrix(tuy,p,q)
        for(r in 1:q){
          suma0[[r]]<- suma0[[r]] + t(X.list[[r]][,,j])%*%solve(Sigma)%*%matrix(omega[,r],p,1)
        }
      }

    }

    betaaux<-list()
    for(r in 1:q){
      betaaux[[r]]<- solve(suma00[[r]])%*%suma0[[r]]
    }

    Beta <- as.matrix(do.call(Matrix::bdiag, betaaux))
    L1<-list()
    for (j in 1:n){

      cc1<-as.vector(matrixNormal::vec(cc[,,j]))
      LS1<-as.vector(matrixNormal::vec(LS[,,j]))
      y1<-as.vector(matrixNormal::vec(cdata[,,j]))
      X1<- X.c[,,j]
      mu[,,j]<- X1%*%Beta
      mu1<- as.vector(matrixNormal::vec(mu[,,j]))

      if(sum(cc1)==0){
        omega<- matrix(y1,p,q)
        suma2<-suma2+t(omega-mu[,,j])%*%solve(Sigma)%*%(omega - mu[,,j])

      }

      if(sum(cc1) >= 1){

        if(sum(cc1) == p*q) {
          muc  <- mu1
          Sc   <- Vari
          aux  <- MomTrunc::meanvarTMD(y1,LS1,muc,Sc,dist="normal")
          tuy  <- aux$mean
          tuyy <- aux$EYY
          cdata1[,,j]<- matrix(tuy,p,q)

        } else {
          muc <- mu1[cc1==1]+Vari[cc1==1,cc1==0]%*%solve(Vari[cc1==0,cc1==0])%*%(y1[cc1==0]-mu1[cc1==0])
          Sc  <- Vari[cc1==1,cc1==1]-Vari[cc1==1,cc1==0]%*%solve(Vari[cc1==0,cc1==0])%*%Vari[cc1==0,cc1==1]
          Sc  <- (Sc+t(Sc))/2
          aux <- MomTrunc::meanvarTMD(y1[cc1==1],LS1[cc1==1],muc,Sc,dist="normal")
          tuy <- matrix(y1,p*q,1)
          tuy[cc1==1] <- aux$mean
          tuyy <- matrix(0,p*q,p*q)
          tuyy[cc1==1,cc1==1] <- aux$varcov
          tuyy <- tuyy+tuy%*%t(tuy)
          cdata1[,,j]<- matrix(tuy,p,q)
        }

        L1[[j]]<- tuyy-(tuy)%*%t(mu1)-(mu1)%*%t(tuy)+mu1%*%t(mu1)

        omega<- as.matrix(Matrix::nearPD(L1[[j]])$mat)
        omega<- (omega+t(omega))/2
        aux2<- t(Matrix::chol(omega))
        aux<- somaL3(aux2,Sigma,Psi)
        suma2<-suma2+aux$sPsi
      }

    }

    Psi <- suma2/(p*n)
    # Psi<-  cov2cor(Psi)

    #Ephi<-optimize(LoglikPhi, c(0.0001,0.999), tol = 0.0000000001, maximum = TRUE, L1,Sigma, q)
    #phi<-Ephi$maximum
    #Psi <- compound_cor (q, phi)

    Vari<- kronecker(Psi,Sigma)

    for (j in 1:n){
      cc1<-as.vector(matrixNormal::vec(cc[,,j]))
      LS1<-as.vector(matrixNormal::vec(LS[,,j]))
      y1<-as.vector(matrixNormal::vec(cdata[,,j]))


      mu1<- as.vector(matrixNormal::vec(mu[,,j]))
      if(sum(cc1)==0){
        omega<- matrix(y1,p,q)
        suma3<-suma3+(omega- mu[,,j])%*%solve(Psi)%*%t(omega- mu[,,j])

      }

      if(sum(cc1)>= 1){

        if(sum(cc1) == p*q) {
          muc  <- mu1
          Sc   <- Vari
          aux  <- MomTrunc::meanvarTMD(y1,LS1,muc,Sc,dist="normal")
          tuy  <- aux$mean
          tuyy <- aux$EYY
          cdata1[,,j]<- matrix(tuy,p,q)

        } else {
          muc <- mu1[cc1==1]+Vari[cc1==1,cc1==0]%*%solve(Vari[cc1==0,cc1==0])%*%(y1[cc1==0]-mu1[cc1==0])
          Sc  <- Vari[cc1==1,cc1==1]-Vari[cc1==1,cc1==0]%*%solve(Vari[cc1==0,cc1==0])%*%Vari[cc1==0,cc1==1]
          Sc  <- (Sc+t(Sc))/2
          aux <- MomTrunc::meanvarTMD(y1[cc1==1],LS1[cc1==1],muc,Sc,dist="normal")
          tuy <- matrix(y1,p*q,1)
          tuy[cc1==1] <- aux$mean
          tuyy <- matrix(0,p*q,p*q)
          tuyy[cc1==1,cc1==1] <- aux$varcov
          tuyy <- tuyy+tuy%*%t(tuy)
          cdata1[,,j]<- matrix(tuy,p,q)
        }

        omega1<- tuyy-(tuy)%*%t(mu1)-(mu1)%*%t(tuy)+mu1%*%t(mu1)
        omega<- as.matrix(Matrix::nearPD(omega1)$mat)
        omega<- (omega+t(omega))/2
        L1<- t(Matrix::chol(omega))
        aux<- somaL3(L1,Sigma,Psi)
        suma3<-suma3+aux$sSigma

      }

    }

    Sigma <- suma3/(q*n)
    Sigma[2,2]<-1
    Vari<- kronecker(Psi,Sigma)

    loglik[count]<- logLikCens(cc, LS, cdata, mu, Sigma, Psi)

    if (count>2){
      at<- (loglik[count]-loglik[count-1])/(loglik[count-1]-loglik[count-2])
      criterio<-(loglik[count]-loglik[count-1])/(1-at)
    }

    if (count==MaxIter){
      criterio <- 0.000000000000001
    }


  }

  npar <- (p*q)+(p*(p+1)/2)+(q*(q+1)/2)-1
  BIC   <- -2*loglik[count] + npar*log(n)    # to be minimized

  obj.out <- list(Beta=Beta,Sigma=Sigma, Psi=Psi, cdataPred=cdata1, loglik=loglik, BIC = BIC, iter = count)

  class(obj.out) <- "EM.MatrixN"
  return(obj.out)

}

