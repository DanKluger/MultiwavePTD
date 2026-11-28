# Helper utilities for two-phase multiwave sampling experiments.

# Compute the multiwave survival factor prod_{k=1}^{K}(1 - pi_k) for all N units.
# When Pi is NULL (before any wave), returns a vector of 1s of length N.
ComputeOneMinusPiProd <- function(PiMat, N){
  if(is.null(PiMat)) return(rep(1, N))
  if(!is.matrix(PiMat)) PiMat <- matrix(PiMat, ncol = 1)
  prod <- 1 - PiMat[, 1]
  if(ncol(PiMat) > 1){
    for(k in 2:ncol(PiMat)) prod <- prod * (1 - PiMat[, k])
  }
  return(prod)
}

# Calculate multiwave inverse probability weights (Equation (18) and (2) in paper)
ExtractWCurr <- function(DatObsCurrInp2, cVec){
  Kcurr <- ncol(DatObsCurrInp2$Iobs)
  cVecNormalized <- cVec[1:Kcurr]/sum(cVec[1:Kcurr])
  WkMat <- matrix(NA, nrow = nrow(DatObsCurrInp2$Iobs), ncol = ncol(DatObsCurrInp2$Iobs))
  WkMat[,1] <- DatObsCurrInp2$Iobs[,1]/DatObsCurrInp2$Pi[,1]

  if(Kcurr > 1){
    ProdPrev <- (1 - DatObsCurrInp2$Iobs[,1])/(1 - DatObsCurrInp2$Pi[,1])
    for(k in 2:Kcurr){
      WkMat[,k] <- ProdPrev * DatObsCurrInp2$Iobs[,k]/DatObsCurrInp2$Pi[,k]
      ProdPrev <- ProdPrev * (1 - DatObsCurrInp2$Iobs[,k])/(1 - DatObsCurrInp2$Pi[,k])
    }
  }

  WVec <- rowSums(WkMat * matrix(rep(cVecNormalized, nrow(WkMat)), nrow = nrow(WkMat), byrow = TRUE))
  return(WVec)
}

# Neyman-optimal lambda from Phase I proxy data alone (no labels needed), assuming a
# Gaussian copula model with correlation rho0 for p(ytil), minimizing the Neyman variance
# proxy (mean(sqrt(varrho)))^2 over lambda.
lambda_copula_init <- function(xtil, q, rho0){
  N  <- length(xtil)
  z  <- qnorm(pmin(pmax((rank(xtil) - 0.5) / N, 1e-6), 1 - 1e-6))
  zq <- qnorm(q)
  p  <- pnorm((zq - rho0 * z) / sqrt(1 - rho0^2))
  b  <- as.numeric(xtil <= quantile(xtil, q))
  rho_tilde <- function(lam) p * (1 - p) + ((p - q) - lam * (b - q))^2
  optimize(function(lam) mean(sqrt(rho_tilde(lam)))^2, c(-1, 4))$minimum
}

# Marginal inclusion probability for each unit across K waves, then WIPW weight = 1/prob.
compute_WIPW_marginal <- function(PiMat) {
  K             <- ncol(PiMat)
  marginal_prob <- PiMat[, 1]
  if (K > 1) {
    survival <- 1 - PiMat[, 1]
    for (k in 2:K) {
      marginal_prob <- marginal_prob + survival * PiMat[, k]
      survival      <- survival * (1 - PiMat[, k])
    }
  }
  return(1 / marginal_prob)
}

# Same marginal inclusion probability as compute_WIPW_marginal, without the reciprocal --
# used where the raw probability itself is needed (e.g. survey::twophase()'s `probs` arg
# in GeneralizedRaking.R).
compute_probs_marginal <- function(PiMat) {
  1 / compute_WIPW_marginal(PiMat)
}

# Optimal labeling probabilities subject to budget and overlap constraints (see Equation (17) and Lemma F.1). 
# Follows procedure in Appendix F.3 to finds tau* (referred to as lambda* in manuscript) such that
# mean_{i in unlabeled}(clip(sqrt_h_i / sqrt(tau*), a, b)) = D,
# then returns pi*_i = clip(sqrt_h_i / sqrt(tau*), a, b) for all i.
# sqrt_h_vec : unnormalized importance weights (proportional to sqrt(h_i)) for all N units
# idxIncompInp: logical vector (length N) marking unlabeled units
# a, b        : overlap bounds; must satisfy 0 < a < D < b < 1, D = nTargInp / sum(idxIncompInp)
find_OptimWith_overlap_budgetConst <- function(sqrt_h_vec, idxIncompInp, a, b, nTargInp,
                                               tol = .Machine$double.eps^0.5) {
  N_inc <- sum(idxIncompInp)
  D     <- nTargInp / N_inc
  sqrt_h_inc <- sqrt_h_vec[idxIncompInp]

  stopifnot(a > 0, a < b, b < 1, D >= a, D <= b, all(sqrt_h_vec >= 0))

  budget <- function(tau) mean(pmin(b, pmax(a, sqrt_h_inc / sqrt(tau))))

  sh_pos <- sqrt_h_vec[sqrt_h_vec > 0]
  tau_lo <- (min(sh_pos) / b)^2 / 100
  tau_hi <- (max(sqrt_h_vec) / a)^2 * 100

  if (budget(tau_lo) < D)
    stop(sprintf("D = %.4g exceeds the maximum attainable budget %.4g", D, budget(tau_lo)),
         " (too much mass in sqrt_h_vec is zero/small).")
  if (budget(tau_hi) > D)
    stop("D is below the minimum attainable budget; check inputs.")

  tauStar    <- uniroot(function(tau) budget(tau) - D, lower = tau_lo, upper = tau_hi, tol = tol)$root
  pi_star    <- pmin(b, pmax(a, sqrt_h_vec / sqrt(tauStar)))

  if ((min(pi_star) < a * (1 - tol)) | (max(pi_star) > b * (1 + tol)))
    stop(sprintf("pi_star out of [a,b]: range [%.5g, %.5g]", min(pi_star), max(pi_star)))

  ExpectedNumLabs <- sum(pi_star[idxIncompInp])
  if (abs(ExpectedNumLabs - nTargInp) > 0.001)
    stop(sprintf("Expected labels %.4g does not match nTargInp %.4g", ExpectedNumLabs, nTargInp))

  return(list(tauStar = tauStar, ExpectedNumLabs = ExpectedNumLabs, pi_star_vec = pi_star))
}

# Extract row or column of interest from a matrix (no-op if InputDat isn't a matrix --
# e.g. quantile/mean estimands, where there's only one parameter of interest).
ExtractPOI <- function(InputDat, POI, row = T){
  if(is.matrix(InputDat)){
    if(row){
      OutputDat <- InputDat[POI,]
    } else {
      OutputDat <- InputDat[,POI]
    }
  } else {
    OutputDat <- InputDat
  }
  return(OutputDat)
}

# Cartesian product of per-variable quantile (or discrete-level) bins, for stratified
# (Neyman) labelling.
selectStrata <- function(ProxyDatInp,varsForStratif,nStratVar){
  StartsForEachVar <- list()
  for(i in 1:length(varsForStratif)){
    currVarProxy <- ProxyDatInp[[varsForStratif[i]]]
    StartsCurVar <- rep(NA,length(currVarProxy))

    #Discrete case
    if(length(unique(currVarProxy))==nStratVar[i]){
      CurrVarVals <- unique(currVarProxy)
      for(j in 1:length(CurrVarVals)){
        StartsCurVar[currVarProxy==CurrVarVals[j]] <- j
      }

    #Continuous case
    } else{
      QuantsCurrVar <- quantile(currVarProxy,probs = seq(0,1,length.out = (nStratVar[i]+1)))

      for(j in 1:(length(QuantsCurrVar)-1)){
          StartsCurVar[(currVarProxy < QuantsCurrVar[j+1]) & (currVarProxy >= QuantsCurrVar[j])] <- j
      }
        StartsCurVar[currVarProxy== QuantsCurrVar[j+1]] <- j

    }

    StartsForEachVar[[i]] <- StartsCurVar
  }

  ## Combining Strata across variables
  StratOutCurr <- rep(0,nrow(ProxyDatInp))
  for(i in 1:length(varsForStratif)){
    StratOutCurr <- StratOutCurr + (StartsForEachVar[[i]]-1)*prod(nStratVar[i:length(nStratVar)])/nStratVar[i]
  }
  return(StratOutCurr+1)
}

# First wave is a large uniform random sample; subsequent waves are adaptive with an
# evenly distributed labelling budget.
BurnUniformThenSingleStrategy <- function(nTargTot,BurnFrac,KPostBrun,StrategyPostBurn="NeymanUntunedPTD"){
  nTargOut <- c(nTargTot*BurnFrac,rep(nTargTot*(1-BurnFrac)/KPostBrun,KPostBrun))
  cVecOut <- nTargOut/sum(nTargOut)
  P2StrategyVecOut <- c("uniform",rep(StrategyPostBurn,KPostBrun))
  return(list(nTargVec=nTargOut,cVec=cVecOut,P2StrategiesVec=P2StrategyVecOut))
}

# Runs a suite of simulations across multiple K values, for both the stratified adaptive
# strategy (Section 4.2.2) and the kNN-based adaptive strategy (Section 4.2.1). Works for
# both GLM/mean estimands (quantileEstimationInputArgs = NULL, the default) and quantile
# estimands (quantileEstimationInputArgs = list(q=, proxyVar=, rho0PrespecInp=)) -- see
# Run2PhaseMultiWaveSims in TwoPhaseSamplingArchitecture.R for how this switches behavior.
runSimsGridK_method <- function(nTargTotInp,NP1Inp,BurnFracInp,KPostBurnGrid,StrategyPostBurnGrid,GoodDatAllInp3,ProxyDatAllInp3,StrataAllInp3,ParamOfInterestInp,RunPTDFuncInp,nSimPerSpec,
                                 quantileEstimationInputArgs=NULL,overlapThreshFactor=0.25,
                                 computeRakingCIs=FALSE,RakingFamily=NULL,OutcomeVarName=NULL,gamma0=NULL,computeRakingUniform=FALSE){

  SimsOut <- list()
  idxSimCurr <- 0
  for(i in 1:length(StrategyPostBurnGrid)){
    if(StrategyPostBurnGrid[i]=="NeymanUntunedPTD"){
      StrataAllCurr <- StrataAllInp3
    } else{
      StrataAllCurr <- NULL
    }
    for(j in 1:length(KPostBurnGrid)){
      print(paste0(StrategyPostBurnGrid[i]," with K= 1+",KPostBurnGrid[j]))
      idxSimCurr <- idxSimCurr+1
      P2ParamsCurr <- BurnUniformThenSingleStrategy(nTargTot = nTargTotInp,BurnFrac = BurnFracInp,KPostBrun = KPostBurnGrid[j],StrategyPostBurn = StrategyPostBurnGrid[i])

      SimsCurr <- list()
      SimsCurr$Results <- Run2PhaseMultiWaveSims(NP1 = NP1Inp,nTargVecInp = P2ParamsCurr$nTargVec,cVecInp = P2ParamsCurr$cVec,
                   P2StrategyVec = P2ParamsCurr$P2StrategiesVec,
                   StrataAll = StrataAllCurr,nSim = nSimPerSpec,
                   GoodDatAllInp = GoodDatAllInp3,ProxyDatAllInp = ProxyDatAllInp3,
                   PTDRunLocal = RunPTDFuncInp,ParamOfInterest = ParamOfInterestInp,
                   quantileEstimationInputArgs = quantileEstimationInputArgs,overlapThreshFactor = overlapThreshFactor,
                   computeRakingCIs = computeRakingCIs,RakingFamily = RakingFamily,OutcomeVarName = OutcomeVarName,gamma0 = gamma0,
                   computeRakingUniform = computeRakingUniform
                  )

      SimsCurr$NPhase1 <- NP1Inp
      SimsCurr$P2Params <- P2ParamsCurr
      SimsCurr$StrategyPostBurn <- StrategyPostBurnGrid[i]
      SimsCurr$K <- KPostBurnGrid[j]+1
      SimsCurr$BurnFrac <- BurnFracInp
      SimsCurr$ParamOfInterest <- ParamOfInterestInp
      SimsOut[[idxSimCurr]] <- SimsCurr
    }
  }
  return(SimsOut)
}

# ─────────────────────────────────────────────────────────────────────────
# Historical-baseline helpers: transferring a varrho estimate learned on one
# dataset onto a different pool of units. Used by the pilot-and-discard baseline (learn
# varrho on a small labelled pilot, apply to a disjoint final pool) and the
# historical-varrho baseline (learn varrho on a historical population, apply to the target
# population actually being studied) -- both are a "fit on dataset A, predict varrho onto
# dataset B" operation, just with different definitions of A and B.
# ─────────────────────────────────────────────────────────────────────────

# Stratified (Neyman-like) varrho transfer: computes the per-stratum varrho estimate from
# a fully-labelled "pilot" sample, then broadcasts it onto a different pool's own strata.
# Returns the raw (pre-sqrt, pre-OneMinusPiProd) per-final-unit quantity -- i.e. what
# NeymanLikeSampling calls HatCursiveRhoStratVec -- so the caller applies
# sqrt(.../OneMinusPiProd) itself.
#
# Unlike NeymanLikeSampling (which normalizes by the CURRENT pool's own stratum counts,
# always safe since that pool is large), this normalizes by the PILOT's stratum counts,
# which can be small enough that some strata have zero coverage -- handled with the same
# "set to 1 if all missing, else mean of the other strata" fallback NeymanLikeSampling uses.
# No weight term is needed: the pilot is a full census (every drawn unit is labelled, so
# its own IPW weights are all exactly 1), so this reduces to the per-stratum mean of
# DiffInfluencePilot^2 among the pilot units in that stratum.
NeymanVarrhoFromPilot <- function(DiffInfluencePilot, StrataPilot, StrataFinal){
  StrataLevels <- sort(unique(StrataFinal))
  NStrata <- length(StrataLevels)

  HatCursiveRhoStrat <- rep(NA, NStrata)
  for(j in seq_len(NStrata)){
    l <- StrataLevels[j]
    idxPilotStratum <- StrataPilot == l
    NlPilot <- sum(idxPilotStratum)
    if(NlPilot == 0){
      HatCursiveRhoStrat[j] <- NA
    } else {
      HatCursiveRhoStrat[j] <- mean(DiffInfluencePilot[idxPilotStratum]^2)
    }
  }

  if(sum(is.na(HatCursiveRhoStrat)) > 0){
    print("NeymanVarrhoFromPilot: some strata have zero pilot coverage. Setting to 1 (if all strata missing) or the mean from other strata (if not)")
    if(mean(is.na(HatCursiveRhoStrat)) == 1){
      HatCursiveRhoStrat[] <- 1
    } else {
      HatCursiveRhoStrat[is.na(HatCursiveRhoStrat)] <- mean(HatCursiveRhoStrat, na.rm = TRUE)
    }
  }

  HatCursiveRhoStratVec <- rep(NA, length(StrataFinal))
  for(j in seq_len(NStrata)){
    HatCursiveRhoStratVec[StrataFinal == StrataLevels[j]] <- HatCursiveRhoStrat[j]
  }
  return(HatCursiveRhoStratVec)
}


# kNN analogue of NeymanVarrhoFromPilot: trains a kNN regression of DiffInfluencePilot^2 on
# the pilot's (standardized) proxy covariates, then predicts onto a different pool's proxy
# covariates. Both proxy datasets are standardized using the PILOT's own mean/sd (NOT each
# dataset's own scale(), which is what KNNActivePTDWave does when train/test come from the
# same pool) -- since train and test are different datasets here, inconsistent per-dataset
# standardization would make the KNN distances meaningless.
KNNVarrhoFromPilot <- function(DiffInfluencePilot, ProxyDatPilot, ProxyDatFinal, kInp = 20){
  ProxyDatPilotStd <- scale(ProxyDatPilot)
  pilotCenter <- attr(ProxyDatPilotStd, "scaled:center")
  pilotScaleAttr <- attr(ProxyDatPilotStd, "scaled:scale")
  ProxyDatFinalStd <- scale(ProxyDatFinal, center = pilotCenter, scale = pilotScaleAttr)

  DiffInfluenceSqPilot <- DiffInfluencePilot^2
  hat_cursiveRhoVec <- knn.reg(train = ProxyDatPilotStd, test = ProxyDatFinalStd,
                                y = DiffInfluenceSqPilot, k = kInp)$pred
  return(hat_cursiveRhoVec)
}


# Extracts a row-subset of an already-drawn Phase 1 sample (as returned by
# Phase1Sampling()) into its own P1Dat-shaped object -- used to split ONE combined draw
# into disjoint pieces (e.g. pilot/final for the pilot-and-discard baseline) rather than
# drawing the pieces independently, so a baseline arm can be coupled to a reference arm
# drawn from the exact same Phase 1 sample.
SubsetP1Dat <- function(P1Dat, idx){
  list(GoodDatUnobs = P1Dat$GoodDatUnobs[idx, , drop = FALSE],
       datObs = list(GoodDat   = P1Dat$datObs$GoodDat[idx, , drop = FALSE],
                      ProxyDat  = P1Dat$datObs$ProxyDat[idx, , drop = FALSE],
                      Pi        = NULL,
                      Iobs      = NULL,
                      StrataVec = P1Dat$datObs$StrataVec[idx]))
}


# Computes a "historical" varrho from a separate (e.g. geographically disjoint) historical
# population ONCE per dataset (not per replicate), then predicts it onto the FULL target
# population actually being studied (population-indexed, so a later Phase 1 draw from that
# population can just look up each drawn unit's precomputed value by row index).
#
# Fits PTDRunLocal on the historical population (weight=1 for every unit, i.e. as if the
# whole population were labelled -- the historical study is assumed complete), subsampling
# to maxFitN first if that population is very large.
#
# ParamOfInterest: NULL for quantile/mean estimands (ExtractPOI is a no-op on a non-matrix
# input regardless of POI); the target GLM coefficient's name for GLM estimands.
EstimateHistoricalVarrho <- function(GoodDatHistoricalInp, ProxyDatHistoricalInp, ProxyDatTargetAllInp, PTDRunLocal,
                                ParamOfInterest = NULL, alphaInp2 = 0.1, kInp = 20, maxFitN = 100000){

  NHistorical <- nrow(GoodDatHistoricalInp)
  if(NHistorical > maxFitN){ 
    idxFit <- sample(seq_len(NHistorical), size = maxFitN, replace = FALSE)
    } else {
      idxFit <-  seq_len(NHistorical)
    }
  GoodDatFit <- GoodDatHistoricalInp[idxFit, , drop = FALSE]
  ProxyDatFit <- ProxyDatHistoricalInp[idxFit, , drop = FALSE]
  NFit <- length(idxFit)

  HistoricalFit <- PTDRunLocal(ProxyDatInp = ProxyDatFit, GoodDatInp = GoodDatFit,
                          WeightsInp = rep(1, NFit), alphaInp = alphaInp2)
  DiffInfluenceHistorical <- ExtractPOI(HistoricalFit$datForLabelingRule$DiffInfluenceCalib, POI = ParamOfInterest, row = FALSE)

  HistoricalVarrhoOnAllTargSamples <- KNNVarrhoFromPilot(DiffInfluencePilot = DiffInfluenceHistorical,
                                          ProxyDatPilot = ProxyDatFit,
                                          ProxyDatFinal = ProxyDatTargetAllInp, kInp = kInp)
  return(HistoricalVarrhoOnAllTargSamples)
}
