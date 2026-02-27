################################################################################
################# ECM algorithm for Multivariate Heckman #######################
################################################################################
#' @importFrom matrixNormal dmatnorm vec
#' @importFrom MomTrunc meanvarTMD pmvnormt
#' @importFrom mnormt sadmvn dmnorm
#' @keywords internal
#' @noRd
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
#' @keywords internal
#' @noRd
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

#' @keywords internal
#' @noRd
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
#' @keywords internal
#' @noRd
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
#' @keywords internal
#' @noRd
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
#' @keywords internal
#' @noRd
compound_cor <- function(q, phi) {
  M <- matrix(phi, q, q); diag(M) <- 1; M
}
