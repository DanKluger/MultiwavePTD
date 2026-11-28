# Strategies for computing (unnormalized, unclipped) sampling probabilities for each wave
# of Phase 2 labeling. Used by Phase2RunWave() in TwoPhaseSamplingArchitecture.R.

library(FNN)

# Greedy-optimal sampling probabilities per stratum (Section 4.2.2 in paper)
NeymanLikeSampling <- function(DiffInfluenceFunctionsCalib,DatObsCurrInp,WCurrInp){
  StrataVec <- DatObsCurrInp$StrataVec
  NperStrata <- table(StrataVec)
  NSamp <- nrow(DatObsCurrInp$ProxyDat)
  NStrata <- length(NperStrata)
  IdxCompleteCurr <- rowSums(DatObsCurrInp$Iobs)>0
  WCalib <- WCurrInp[IdxCompleteCurr]
  StrataVecCalib <- StrataVec[IdxCompleteCurr]

  if(ncol(DatObsCurrInp$Pi)==1){
    PiMat <- matrix(DatObsCurrInp$Pi,ncol = 1)
  } else {
    PiMat <- DatObsCurrInp$Pi
  }

  OneMinusPiProd <- (1-PiMat[,1])
  if(ncol(PiMat)>1){
    for(k in 2:ncol(PiMat)){
      OneMinusPiProd <- OneMinusPiProd*(1-PiMat[,k])
    }
  }

   HatCursiveRhoStrat <- rep(NA,NStrata)

  for(l in 1:NStrata){
    HatCursiveRhoStrat[l] <- sum(WCalib*as.numeric(I(StrataVecCalib==l))*(DiffInfluenceFunctionsCalib^2))/(NperStrata[l])
  }

  #Print warning if conditional expectations in some strata cannot be evaluated
  #Imputing conditional expectations in such cases
  if(sum(is.na(HatCursiveRhoStrat))>0){
    print("HatCursiveRhoStrat has NaN values. Setting to 1 (if all NaN values) or the mean from other strata (if not)")
    if(mean(is.na(HatCursiveRhoStrat))==1){
      HatCursiveRhoStrat <- rep(1,NStrata)
    } else{
      HatCursiveRhoStrat[is.na(HatCursiveRhoStrat)] <- mean(HatCursiveRhoStrat,na.rm = T)
    }
  }

   HatCursiveRhoStratVec <- rep(NA,NSamp)
  for(l in 1:NStrata){
    HatCursiveRhoStratVec[StrataVec==l] <- HatCursiveRhoStrat[l]
  }

  piCurrWaveNonNormalized <- sqrt(HatCursiveRhoStratVec/OneMinusPiProd)

  return(piCurrWaveNonNormalized)
}


# KNN-based estimate of greedy optimal sampling probabilities (Section 4.2.1 in paper)
KNNActivePTDWave <- function(DiffInfluenceFunctionsCalib, DatObsCurrInp, WCurrInp, kInp = 20){
  NSamp <- nrow(DatObsCurrInp$ProxyDat)
  IdxCompleteCurr <- rowSums(DatObsCurrInp$Iobs) > 0
  ProxyDatStd <- scale(DatObsCurrInp$ProxyDat)

  OneMinusPiProd <- ComputeOneMinusPiProd(DatObsCurrInp$Pi, NSamp)

  DiffInfluenceSq <- DiffInfluenceFunctionsCalib^2
  DatProxyCalibStd <- ProxyDatStd[IdxCompleteCurr, ]
  hat_cursiveRhoVec <- knn.reg(train = DatProxyCalibStd, test = ProxyDatStd,
                                y = DiffInfluenceSq, k = kInp)$pred
  piUnstd <- sqrt(hat_cursiveRhoVec / OneMinusPiProd)
  return(piUnstd)
}


# Isotonic regression-based estimate of greedy optimal sampling probabilities (Appendix H.2.1),
# specialized to quantile tasks. Estimates p(ytil) = P(Y <= theta | Ytil = ytil)
# via monotone isotonic regression, then plugs into the closed-form varrho.
# lambda_fixed: lambda carried over from the previous wave's PTD fit (lambdaPrev).
IsotonicActivePTDWaveQuantile <- function(DatObsCurrInp, WCurrInp, q,
                                          thetaHatInp, gammaHatInp,
                                          proxyVar,
                                          lambda_fixed = NULL){

  xtil_all <- DatObsCurrInp$ProxyDat[[proxyVar]]
  N        <- length(xtil_all)

  OneMinusPiProd <- ComputeOneMinusPiProd(DatObsCurrInp$Pi, N)

  IdxCompleteCurr <- rowSums(DatObsCurrInp$Iobs) > 0
  xtil_calib <- xtil_all[IdxCompleteCurr]
  Y_calib    <- DatObsCurrInp$GoodDat[[proxyVar]][IdxCompleteCurr]

  A_calib <- as.numeric(Y_calib   <= thetaHatInp)
  b_all   <- as.numeric(xtil_all  <= gammaHatInp)

  o  <- order(xtil_calib)
  xs <- xtil_calib[o]
  phat_sorted <- 1 - isoreg(xs, 1 - A_calib[o])$yf
  phat_all <- approx(x = xs, y = phat_sorted, xout = xtil_all,
                     method = "linear", rule = 2, ties = mean)$y
  phat_all <- pmin(pmax(phat_all, 1e-6), 1 - 1e-6)

  lambda_star <- if(is.null(lambda_fixed)) 1 else lambda_fixed

  rho_hat <- phat_all * (1 - phat_all) + ((phat_all - q) - lambda_star * (b_all - q))^2
  piUnstd <- sqrt(rho_hat / OneMinusPiProd)
  return(piUnstd)
}


# Proxy-only first-wave allocation based on a Gaussian copula prior for p(ytil).
# Uses rank-based normal scores; rho0 controls assumed proxy-outcome correlation.
# See Appendix H.2.3.
PriorGuessFirstWave <- function(ProxyDatInp, q, rho0 = 0.55, lambda = 1,
                                floor_frac = 0, proxyVar){
  xtil     <- ProxyDatInp[[proxyVar]]; N <- length(xtil)
  gammaHat <- as.numeric(quantile(xtil, q))
  z        <- qnorm(pmin(pmax((rank(xtil) - 0.5) / N, 1e-6), 1 - 1e-6))
  zq       <- qnorm(q)
  ptil     <- pnorm((zq - rho0 * z) / sqrt(1 - rho0^2))
  b        <- as.numeric(xtil <= gammaHat)
  rho_tilde <- ptil * (1 - ptil) + ((ptil - q) - lambda * (b - q))^2
  shape    <- sqrt(rho_tilde); shape <- shape / mean(shape)
  return((1 - floor_frac) * shape + floor_frac)
}


.fit_copula_rho <- function(z, A, zq,WCalibCurrInp){
  nll <- function(rho){
    pr <- pnorm((zq - rho * z) / sqrt(1 - rho^2))
    pr <- pmin(pmax(pr, 1e-9), 1 - 1e-9)
    -sum(WCalibCurrInp*(A * log(pr) + (1 - A) * log(1 - pr))) 
  }
  optimize(nll, interval = c(-0.98, 0.98))$minimum
}

# Gaussian copula active sampler: re-fits rho via MLE from the calibration sample each
# wave, falling back to the prespecified rho0 prior when there aren't enough labels yet.
# lambda is fixed from the previous wave's fit (lambdaPrev), consistent with
# IsotonicActivePTDPrevlambdaOpt. See Appendix H.2.2.
FittedCopulaActivePTDWaveQuantile <- function(DatObsCurrInp, WCurrInp, q,
                                               thetaHatInp, gammaHatInp,
                                               proxyVar,
                                               lambda_fixed    = NULL,
                                               rho0            = 0.55,
                                               minLabelsForMLE = 10){

  xtil_all <- DatObsCurrInp$ProxyDat[[proxyVar]]
  N        <- length(xtil_all)
  z_all    <- qnorm(pmin(pmax((rank(xtil_all) - 0.5) / N, 1e-6), 1 - 1e-6))

  OneMinusPiProd <- ComputeOneMinusPiProd(DatObsCurrInp$Pi, N)
  b_all       <- as.numeric(xtil_all <= gammaHatInp)
  zq          <- qnorm(q)
  lambda_star <- if(is.null(lambda_fixed)) 1 else lambda_fixed

  IdxCompleteCurr <- rowSums(DatObsCurrInp$Iobs) > 0
  n_labeled       <- sum(IdxCompleteCurr)

  if(n_labeled < minLabelsForMLE){
    phat_all <- pnorm((zq - rho0 * z_all) / sqrt(1 - rho0^2))
  } else {
    z_calib <- z_all[IdxCompleteCurr]
    A_calib <- as.numeric(DatObsCurrInp$GoodDat[[proxyVar]][IdxCompleteCurr] <= thetaHatInp)
    WCalibCurr <- WCurrInp[IdxCompleteCurr] 
    rho_mle <- .fit_copula_rho(z_calib, A_calib, zq,WCalibCurr)
    phat_all <- pnorm((zq - rho_mle * z_all) / sqrt(1 - rho_mle^2))
  }
  phat_all <- pmin(pmax(phat_all, 1e-6), 1 - 1e-6)

  varrho  <- phat_all * (1 - phat_all) + ((phat_all - q) - lambda_star * (b_all - q))^2
  piUnstd <- sqrt(varrho / OneMinusPiProd)
  return(piUnstd)
}
