################################################################################
.libPaths("~/rlibs")
if(!require(matrixNormal))   install.packages("matrixNormal");   library(matrixNormal) #must be installed
if(!require(MixMatrix))   install.packages("MixMatrix");  library(MixMatrix) #must be installed
if(!require(mvtnorm))   install.packages("mvtnorm");  library(mvtnorm)
if(!require(MomTrunc))   install.packages("MomTrunc");  library(MomTrunc) #must be installed
if(!require(mnormt))   install.packages("mnormt");  library(mnormt) #must be installed
if(!require(Matrix))   install.packages("Matrix");  library(Matrix) #must be installed
if(!require(LaplacesDemon))   install.packages("LaplacesDemon");  library(LaplacesDemon)
if(!require(HeckmanEM))   install.packages("HeckmanEM");  library(HeckmanEM)

################################################################################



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
    
    # 각 outcome r에 대해, i별 선택식 선형예측치 eta_{ir}를 모으기
    eta_mat <- matrix(NA_real_, n, q)
    for (i in 1:n) {
      Mi <- X[,,i] %*% Beta   # 2 x q (행1: 결과식 평균, 행2: 선택식 평균)
      eta_mat[i, ] <- Mi[2, ] # 선택식 평균만 저장
    }
    
    # 평균 Pr(S<=0) = mean(pnorm(-(eta + delta))) = mr 가 되도록 delta 찾기
    for (r in 1:q) {
      f <- function(d) mean(pnorm(-(eta_mat[, r] + d))) - mr[r]
      # 넉넉한 구간에서 root 찾기
      delta[r] <- uniroot(f, interval = c(-10, 10))$root
    }
  }
  
  # -------- 데이터 생성 --------
  for (i in 1:n) {
    M <- X[,,i] %*% Beta        # 2 x q
    M[2, ] <- M[2, ] + delta    # 선택식 평균 shift로 미싱률 맞추기
    X.or[,, i] <- LaplacesDemon::rmatrixnorm(M = M, U = Sigma, V = Psi)
  }
  
  # 선택지시자 만들고, 미싱(선택=0)인 곳은 y를 0으로
  X.or[2,, ] <- (X.or[2,, ] > 0) + 0
  for (k in 1:n) {
    aa <- X.or[1,, k]
    idx0 <- which(X.or[2,, k] == 0)
    if (length(idx0) > 0) aa[idx0] <- 0
    X.or[1,, k] <- aa
  }
  
  list(Y = X.or)
}


### preparing the data for the EM

Preparing.data<-function(dados){
  p<-dim(dados)[1]
  q<-dim(dados)[2]
  n<-dim(dados)[3]

  cc <-  array(data = 1, dim = c(p,q,n))
  LS <-array(data = 10, dim = c(p,q,n))
  cont<- matrix(0,n,1)
  for (k in 1:n) {
    aa<- dados[1,,k]
    bb<- cc[1,,k]
    dd<- LS[1,,k]
    aa[which(dados[2,,k] == 0)] <- -Inf # zero for missing
    dd[which(dados[2,,k] == 0)] <- +Inf
    LS[1,,k]<-dd
    dados[1,,k]<-aa
    bb[which(dados[2,,k] == 1)] <-0
    cc[1,,k]<-bb

    dd<- LS[2,,k]
    dd[which(dados[2,,k] == 0)] <- 0
    LS[2,,k]<-dd
    dd[which(dados[2,,k] == 1)] <- Inf
    LS[2,,k]<-dd


    aa<- dados[2,,k]

    aa[which(dados[2,,k] == 0)] <- -Inf
    dados[2,,k]<-aa
    aa[which(dados[2,,k] == 1)] <- 0
    dados[2,,k]<-aa
    cont[k]<-sum(cc[,,k])
  }

  return(list(dados=dados,cc=cc, LS=LS,cont=cont))
}


################################################################################
################# ECM algorithm for Multivariate Heckman #######################
################################################################################


loglikel<-function(dados, muM, SigmaM, PsiM){

  p<-dim(dados)[1]
  q<-dim(dados)[2]
  n<-dim(dados)[3]
  suma1<-0

  for(j in 1:n){

    suma1<-suma1 + matrixNormal::dmatnorm(dados[,,j], muM[,,j], SigmaM, PsiM, tol = .Machine$double.eps^0.5, log = TRUE)

  }

  return(suma1)
}

somaL3<-function(L1,Sigma,Psi){
  n<-ncol(L1)
  p<-ncol(Sigma)
  q<-ncol(Psi)
  suma2<-matrix(0,q,q)
  suma3<-matrix(0,p,p)
  for(j in 1:n){
    aux<- matrix(L1[,j],p,q)
    suma2<-suma2+t(aux)%*%solve(Sigma)%*%aux
    suma3<-suma3+aux%*%solve(Psi)%*%t(aux)
  }
  return(list(sPsi=suma2,sSigma=suma3))
}


LoglikPhi<-function(phi, L1, Sigma, q){
  n<-length(L1)
  p<-ncol(Sigma)
  Psi<-compound_cor(q, phi)
  loglik<-0
  Vari<- kronecker(Psi,Sigma)
  for(j in 1:n){
    aux<-L1[[j]]
    loglik<-loglik-0.5*p*log(det(Psi))-0.5*sum(diag(solve(Vari)%*%aux))
  }
  return(loglik)
}

logLikCens1 <- function(cc, LS, dados, muM, SigmaM, PsiM){

  p<-dim(dados)[1]
  q<-dim(dados)[2]
  n<-dim(dados)[3]
  ver <- matrix(0,n,1)

  Vari<- kronecker(PsiM,SigmaM)

  for (j in 1:n){

    cc1<-as.vector(matrixNormal::vec(cc[,,j]))
    LS1<-as.vector(matrixNormal::vec(LS[,,j]))
    y1<-as.vector(matrixNormal::vec(dados[,,j]))
    mu1<- as.vector(matrixNormal::vec(muM))

    if(sum(cc1)==0){

      ver[j]<-matrixNormal::dmatnorm(dados[,,j], muM, SigmaM, PsiM, tol = .Machine$double.eps^0.5, log = TRUE)
    }

    if(sum(cc1)>=1){
      if(sum(cc1)==p*q){
        arss<-MomTrunc::pmvnormt(lower = y1,upper = LS1,mean = mu1,sigma = Vari, nu = NULL)
        if(arss==0)  arss <- .Machine$double.xmin
        ver[j]<-log(arss)
      }
      else{
        muc <- mu1[cc1==1]+Vari[cc1==1,cc1==0]%*%solve(Vari[cc1==0,cc1==0],tol = .Machine$double.eps^0.5)%*%(y1[cc1==0]-mu1[cc1==0])
        Sc  <- Vari[cc1==1,cc1==1]-Vari[cc1==1,cc1==0]%*%solve(Vari[cc1==0,cc1==0],tol = .Machine$double.eps^0.5)%*%Vari[cc1==0,cc1==1]
        Sc  <- (Sc+t(Sc))/2

        auxM<- Vari[cc1==0,cc1==0]
        auxM<-(auxM+t(auxM))/2

        auxcdf<-mnormt::sadmvn(lower=as.vector(y1[cc1==1]), upper=as.vector(LS1[cc1==1]), as.vector(muc), Sc, abseps=.Machine$double.eps^0.5)
        if(auxcdf==0)  auxcdf <- .Machine$double.xmin

        ver[j]<- mnormt::dmnorm(as.vector(y1[cc1==0]),as.vector(mu1[cc1==0]),auxM, log = TRUE)+log(auxcdf)
      }
    }
  }


  if(length(which(ver == 0)) > 0) ver[which(ver == 0)] <- .Machine$double.xmin

  return(sum(ver))

}

logLikCens <- function(cc, LS, dados, muM, SigmaM, PsiM){
  SigmaM<-(SigmaM+t(SigmaM))/2
  PsiM<-(PsiM+t(PsiM))/2

  p<-dim(dados)[1]
  q<-dim(dados)[2]
  n<-dim(dados)[3]
  ver <- matrix(0,n,1)

  Vari<- kronecker(PsiM,SigmaM)

  for (j in 1:n){

    cc1<-as.vector(matrixNormal::vec(cc[,,j]))
    LS1<-as.vector(matrixNormal::vec(LS[,,j]))
    y1<-as.vector(matrixNormal::vec(dados[,,j]))
    mu1<- as.vector(matrixNormal::vec(muM[,,j]))

    if(sum(cc1)==0){

      ver[j]<-matrixNormal::dmatnorm(dados[,,j], muM[,,j], SigmaM, PsiM, tol = .Machine$double.eps^0.5, log = TRUE)
    }

    if(sum(cc1)>=1){
      if(sum(cc1)==p*q){
        arss<-MomTrunc::pmvnormt(lower = y1,upper = LS1,mean = mu1,sigma = Vari, nu = NULL)
        if(arss==0)  arss <- .Machine$double.xmin
        ver[j]<-log(arss)

      }
      else{
        muc <- mu1[cc1==1]+Vari[cc1==1,cc1==0]%*%solve(Vari[cc1==0,cc1==0],tol = .Machine$double.eps^0.5)%*%(y1[cc1==0]-mu1[cc1==0])
        Sc  <- Vari[cc1==1,cc1==1]-Vari[cc1==1,cc1==0]%*%solve(Vari[cc1==0,cc1==0],tol = .Machine$double.eps^0.5)%*%Vari[cc1==0,cc1==1]
        Sc  <- (Sc+t(Sc))/2

        auxM<- Vari[cc1==0,cc1==0]
        auxM<-(auxM+t(auxM))/2

        auxcdf<-mnormt::sadmvn(lower=as.vector(y1[cc1==1]), upper=as.vector(LS1[cc1==1]), as.vector(muc), Sc, abseps=.Machine$double.eps^0.5)
        if(auxcdf==0)  auxcdf <- .Machine$double.xmin

        ver[j]<- mnormt::dmnorm(as.vector(y1[cc1==0]),as.vector(mu1[cc1==0]),auxM, log = TRUE)+log(auxcdf)
      }
    }
  }


  if(length(which(ver == 0)) > 0) ver[which(ver == 0)] <- .Machine$double.xmin

  return(sum(ver))

}

################################################################################
# Including Covariates
################################################################################

EM.MatrixN.HeckmanBeta<-function(dados, X.c, X.list, cc, LS, precision=0.0000001, MaxIter=50){

  ## dados: if censoring it should contain the lower limit, if missing use 0 (array)
  ## cc: indicator matrix 1: censoring 0: observed    (array)
  ## LS: superior Limit of the interval censoring, if missing then use +Inf   (array)
  ## precision:  is the precision used in the convergence
  ## MaxIter: Maximum number of iterations
  ### X matrix of covariates with structure of dimension

  p<-dim(dados)[1]
  q<-dim(dados)[2]
  n<-dim(dados)[3]
  s<- dim(X.c)[2]
  pp<-matrix(0,q,1)
  dados1<-dados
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
      y1<-as.vector(matrixNormal::vec(dados[,,j]))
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
          dados1[,,j]<- matrix(tuy,p,q)

        } else {
          muc <- mu1[cc1==1]+Vari[cc1==1,cc1==0]%*%solve(Vari[cc1==0,cc1==0])%*%(y1[cc1==0]-mu1[cc1==0])
          Sc  <- Vari[cc1==1,cc1==1]-Vari[cc1==1,cc1==0]%*%solve(Vari[cc1==0,cc1==0])%*%Vari[cc1==0,cc1==1]
          Sc  <- (Sc+t(Sc))/2
          aux <- MomTrunc::meanvarTMD(y1[cc1==1],LS1[cc1==1],muc,Sc,dist="normal")
          tuy <- matrix(y1,p*q,1)
          tuy[cc1==1] <- aux$mean
          dados1[,,j]<- matrix(tuy,p,q)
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
      y1<-as.vector(matrixNormal::vec(dados[,,j]))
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
          dados1[,,j]<- matrix(tuy,p,q)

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
          dados1[,,j]<- matrix(tuy,p,q)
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
    # Psi<-cov2cor(Psi)
    #Ephi<-optimize(LoglikPhi, c(0.0001,0.999), tol = 0.0000000001, maximum = TRUE, L1,Sigma, q)
    #phi<-Ephi$maximum
    #Psi <- compound_cor (q, phi)

    Vari<- kronecker(Psi,Sigma)

    for (j in 1:n){
      cc1<-as.vector(matrixNormal::vec(cc[,,j]))
      LS1<-as.vector(matrixNormal::vec(LS[,,j]))
      y1<-as.vector(matrixNormal::vec(dados[,,j]))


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
          dados1[,,j]<- matrix(tuy,p,q)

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
          dados1[,,j]<- matrix(tuy,p,q)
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

    loglik[count]<- logLikCens(cc, LS, dados, mu, Sigma, Psi)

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

  obj.out <- list(Beta=Beta,Sigma=Sigma, Psi=Psi, dadosPred=dados1, loglik=loglik, BIC = BIC, iter = count)

  class(obj.out) <- "EM.MatrixN"
  return(obj.out)

}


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

build_beta <- function(beta_list, gamma_list) {
  stopifnot(length(beta_list) == length(gamma_list))
  q <- length(beta_list)
  blocks <- lapply(seq_len(q), function(r) c(beta_list[[r]], gamma_list[[r]]))
  as.matrix(Matrix::bdiag(blocks))
}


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
compound_cor <- function(q, phi) {
  M <- matrix(phi, q, q); diag(M) <- 1; M
}

########################################
