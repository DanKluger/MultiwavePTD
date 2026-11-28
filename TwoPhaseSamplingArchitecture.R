# Core architecture for proxy-assisted two-phase multiwave sampling experiments. 
#
# Depends on: helper_function.R and ActiveSamplingStrategies.R

# Phase 1: draw a with-replacement sample of size N from the full population. Tracks all
# data (including unobserved labels) for collection in Phase 2. StrataAll is optional; when
# supplied, strata membership is tracked in datObs$StrataVec for use by NeymanLikeSampling.
Phase1Sampling <- function(GoodDatAll,ProxyDatAll,StrataAll=NULL,N){
  idxPhase1 <- sample(1:nrow(GoodDatAll),size = N,replace = T)
  GoodDatUnobs <- GoodDatAll[idxPhase1,]
  GoodDatObs <- data.frame(matrix(NA,nrow=nrow(GoodDatUnobs),ncol=ncol(GoodDatUnobs)))
  names(GoodDatObs) <- names(GoodDatUnobs)
  datObs <- list(GoodDat=GoodDatObs,ProxyDat=ProxyDatAll[idxPhase1,],Pi=NULL,Iobs=NULL,StrataVec=StrataAll[idxPhase1])
  DatPhase1 <- list(GoodDatUnobs=GoodDatUnobs,datObs=datObs)

  return(DatPhase1)
}


# Phase 2: run a single labeling wave.
# Supported strategies: "uniform", "NeymanUntunedPTD", "ActiveKNNUntunedPTD",
#   "IsotonicActivePTD", "IsotonicActivePTDPrevlambdaOpt", "FittedCopulaActivePTD",
#   "GaussianBivariateCopula", "PrespecVarrho"
#
# "PrespecVarrho": the caller supplies an already-computed, per-unit "cursive rho" varrho
# estimate directly via argsStrategy$varrhoPrespec (length N, row-aligned with DatObsInp --
# e.g. predicted from a historical dataset via KNNVarrhoFromPilot(), rather than estimated
# in-situ the way NeymanLikeSampling()/KNNActivePTDWave() do). This lets any externally
# computed varrho drive a Lemma F.1-constrained wave, at any position in a wave schedule, by
# reusing the same budget/overlap-constraint machinery below.
Phase2RunWave <- function(DatObsInp,GoodDatUnobsInp,nTarg,strategy="uniform",argsStrategy=NULL,overlapThreshFactor=0.25,OverlapUB=0.95,proxyVar=NULL){

  GoodDatObsCurr <- DatObsInp$GoodDat
  idxIncomplete <- !complete.cases(GoodDatObsCurr)
  N <- nrow(GoodDatObsCurr)

  NUnlabled <- sum(idxIncomplete)

  if(strategy=="uniform"){
    PiCurrWave <- rep(nTarg/NUnlabled,N)
    IdxToLabel <- idxIncomplete & (runif(N) < PiCurrWave)
  }

  if(strategy %in% c("NeymanUntunedPTD","ActiveKNNUntunedPTD","IsotonicActivePTD",
                     "IsotonicActivePTDPrevlambdaOpt","FittedCopulaActivePTD",
                     "GaussianBivariateCopula","PrespecVarrho")){

     if(strategy=="NeymanUntunedPTD"){
     PiCurrWaveNonnormalized <- NeymanLikeSampling(DiffInfluenceFunctionsCalib = argsStrategy$DiffInfluenceCalib,DatObsCurrInp = DatObsInp,WCurrInp = argsStrategy$WCurrWave)
     } else if(strategy=="ActiveKNNUntunedPTD"){
      PiCurrWaveNonnormalized <- KNNActivePTDWave(DiffInfluenceFunctionsCalib = argsStrategy$DiffInfluenceCalib,DatObsCurrInp = DatObsInp,WCurrInp = argsStrategy$WCurrWave)
     } else if(strategy=="PrespecVarrho"){
      PiCurrWaveNonnormalized <- sqrt(argsStrategy$varrhoPrespec / ComputeOneMinusPiProd(DatObsInp$Pi, N))
     } else if(strategy=="IsotonicActivePTD"){
      PiCurrWaveNonnormalized <- IsotonicActivePTDWaveQuantile(
        DatObsCurrInp = DatObsInp, WCurrInp = argsStrategy$WCurrWave,
        q = argsStrategy$q, thetaHatInp = argsStrategy$thetaPTDestCurr,
        gammaHatInp = argsStrategy$gammaHatAll, proxyVar = proxyVar,
        lambda_fixed = argsStrategy$lambdaPrespecified)
     } else if(strategy=="IsotonicActivePTDPrevlambdaOpt"){
      PiCurrWaveNonnormalized <- IsotonicActivePTDWaveQuantile(
        DatObsCurrInp = DatObsInp, WCurrInp = argsStrategy$WCurrWave,
        q = argsStrategy$q, thetaHatInp = argsStrategy$thetaPTDestCurr,
        gammaHatInp = argsStrategy$gammaHatAll, proxyVar = proxyVar,
        lambda_fixed = argsStrategy$lambdaPrev)
     } else if(strategy=="FittedCopulaActivePTD"){
      PiCurrWaveNonnormalized <- FittedCopulaActivePTDWaveQuantile(
        DatObsCurrInp = DatObsInp, WCurrInp = argsStrategy$WCurrWave,
        q = argsStrategy$q, thetaHatInp = argsStrategy$thetaPTDestCurr,
        gammaHatInp = argsStrategy$gammaHatAll, proxyVar = proxyVar,
        lambda_fixed = argsStrategy$lambdaPrev, rho0 = argsStrategy$rho0Prespecified)
     } else if(strategy=="GaussianBivariateCopula"){
      PiCurrWaveNonnormalized <- PriorGuessFirstWave(
        ProxyDatInp = DatObsInp$ProxyDat, q = argsStrategy$q,
        rho0 = argsStrategy$rho0Prespecified, lambda = argsStrategy$lambdaPrespecified,
        proxyVar = proxyVar)
     }

 ######################################################################################
 ########### Enforcing budget and overlap constraints (Lemma F.1) #####################
 ######################################################################################

    #Since bTarg=overlapThreshFactor*nTarg/NUnlabled the following statement
    #checks that bTarg < nTarg/NUnlabled < 1 - bTarg and that the trimming strategy is feasible
     if((nTarg/NUnlabled) > OverlapUB){print("Warning not enough unlabelled points remain for proposed sampling scheme")}

     OverlapLB <- overlapThreshFactor * nTarg/NUnlabled

    OverlapBudgeIncorp <- find_OptimWith_overlap_budgetConst(sqrt_h_vec = PiCurrWaveNonnormalized,idxIncompInp = idxIncomplete,nTargInp = nTarg,a = OverlapLB ,b = OverlapUB)

     PiCurrWave <- OverlapBudgeIncorp$pi_star_vec
     #Selecting points for labelling in current wave
     IdxToLabel <- idxIncomplete & (runif(N) < PiCurrWave)
  }

  #Storing quantities for next round
  DatObsUpdated <- DatObsInp
  DatObsUpdated$GoodDat[IdxToLabel,] <- GoodDatUnobsInp[IdxToLabel,] #Collecting Labels
  DatObsUpdated$Iobs <- cbind(DatObsInp$Iobs,IdxToLabel)
  DatObsUpdated$Pi <- cbind(DatObsInp$Pi,PiCurrWave)
  colnames(DatObsUpdated$Iobs) <- paste0("Wave",seq(1,ncol(DatObsUpdated$Iobs)))
  colnames(DatObsUpdated$Pi) <- paste0("Wave",seq(1,ncol(DatObsUpdated$Pi)))

  return(list(GoodDatUnobs=GoodDatUnobsInp,datObs=DatObsUpdated))
}


# Runs the K-wave adaptive Phase 2 procedure starting from the Phase 1 data
RunPhase2Multiwave <- function(P1Dat,nTargVecInp,cVecInp,P2StrategyVec,PTDRunLocal,ParamOfInterest,alphaInp2=0.1,
                                quantileEstimationInputArgs=NULL,overlapThreshFactor=0.25){

  argsStrategyCurr <- list()

  if(!is.null(quantileEstimationInputArgs)){
    q <- quantileEstimationInputArgs$q
    proxyVar <- quantileEstimationInputArgs$proxyVar
    rho0PrespecInp <- quantileEstimationInputArgs$rho0PrespecInp
    N <- nrow(P1Dat$datObs$ProxyDat)
    argsStrategyCurr$q <- q
    argsStrategyCurr$gammaHatAll <- weighted_quantile(x = P1Dat$datObs$ProxyDat[[proxyVar]], probs = q, weights = rep(1, N))
    argsStrategyCurr$rho0Prespecified <- rho0PrespecInp
    if(any(P2StrategyVec %in% c("IsotonicActivePTD", "GaussianBivariateCopula"))){
      argsStrategyCurr$lambdaPrespecified <- lambda_copula_init(xtil = P1Dat$datObs$ProxyDat[[proxyVar]], q = q, rho0 = rho0PrespecInp)
    }
  } else {
    proxyVar <- NULL # irrelevant for GLM/mean strategies; just matches Phase2RunWave's own default
  }

  P2WcurrDat <- P1Dat

  for(k in 1:length(nTargVecInp)){
    P2WcurrDat <-  Phase2RunWave(DatObsInp = P2WcurrDat$datObs,GoodDatUnobs = P2WcurrDat$GoodDatUnobs,nTarg = nTargVecInp[k],strategy = P2StrategyVec[k],argsStrategy = argsStrategyCurr,overlapThreshFactor = overlapThreshFactor,proxyVar = proxyVar)
    WCurrWave <- ExtractWCurr(DatObsCurrInp2 = P2WcurrDat$datObs,cVec = cVecInp)

    FitWaveCurr <- PTDRunLocal(ProxyDatInp=P2WcurrDat$datObs$ProxyDat,
                                  GoodDatInp=P2WcurrDat$datObs$GoodDat,
                                  WeightsInp=WCurrWave,
                                  alphaInp=alphaInp2)

    argsStrategyCurr$DiffInfluenceCalib <- ExtractPOI(InputDat = FitWaveCurr$datForLabelingRule$DiffInfluenceCalib, POI = ParamOfInterest,row = F)
    argsStrategyCurr$WCurrWave <- WCurrWave
    # Quantile-only fields; no-op for GLM/mean (FitWaveCurr$datForLabelingRule simply has
    # no q/thetaPTDestCurr/gammaHatAll/lambdaTuned for those estimands, so these assign NULL,
    # which is the same as never setting them).
    argsStrategyCurr$q <- FitWaveCurr$datForLabelingRule$q
    argsStrategyCurr$thetaPTDestCurr <- FitWaveCurr$datForLabelingRule$thetaPTDestCurr
    argsStrategyCurr$gammaHatAll <- FitWaveCurr$datForLabelingRule$gammaHatAll
    argsStrategyCurr$lambdaPrev <- FitWaveCurr$datForLabelingRule$lambdaTuned
  }

  return(list(datObs=P2WcurrDat$datObs,WFinal=WCurrWave,lastWaveFit=FitWaveCurr))
}


# Runs nSim simulation replicates of the two-phase multiwave procedure: once for the
# uniform baseline, once for the active multiwave schedule, both starting from the same
# Phase 1 draw. Based on input parameters it may also compute raking estimators 
# on the collected Phase 1 and Phase 2 data. Note that for quantile estimation 
# quantileEstimationInputArgs should be set to a list of the form list(q=, proxyVar=, rho0PrespecInp=)
# although rho0PrespecInp is only used for methods where the first wave of Phase 2 is not a uniform random sample. Set quantileEstimationInputArgs=NULL when estimating other quantities besides quantiles  
Run2PhaseMultiWaveSims <- function(NP1,nTargVecInp,cVecInp,P2StrategyVec,nSim=5,GoodDatAllInp,ProxyDatAllInp,StrataAll=NULL,PTDRunLocal,ParamOfInterest,alphaInp2=0.1,
                                    quantileEstimationInputArgs=NULL,overlapThreshFactor=0.25,
                                    computeRakingCIs=FALSE,RakingFamily=NULL,OutcomeVarName=NULL,gamma0=NULL,computeRakingUniform=FALSE){

  FinalRefitWithPiMat <- !is.null(quantileEstimationInputArgs)

  CIsActivePTD <- matrix(NA,nrow = nSim,ncol = 3)
  colnames(CIsActivePTD) <- c("Estimate","CI_lb","CI_ub")

  CIsPTDUniform <- CIsActivePTD
  CIsClassicalUniform <- CIsActivePTD
  nLabelActive <- rep(NA,nSim)
  nLabelUniform  <- rep(NA,nSim)

  if(computeRakingCIs){
    CIsActivePTDFullOptimal <- CIsActivePTD
    CIsRakingSurveyActive <- CIsActivePTD
    CIsRakingTheoryActive <- CIsActivePTD
    if(computeRakingUniform){
      CIsRakingSurveyUniform <- CIsActivePTD
      CIsRakingTheoryUniform <- CIsActivePTD
    }
  }

  StartTime <- proc.time()[3]

  for(i in 1:nSim){

    if((i %% 100)==1){
      print(paste0("Simulation ",i," out of ",nSim,".  Time elapsed = ", (proc.time()[3]-StartTime)/60," minutes"))
    }
    P1Dat <- Phase1Sampling(GoodDatAll = GoodDatAllInp,ProxyDatAll = ProxyDatAllInp,N = NP1,StrataAll = StrataAll)

    ###### Uniform Baseline (degenerate 1-wave call to RunPhase2Multiwave) #####################
    BaseP2 <- RunPhase2Multiwave(P1Dat = P1Dat,nTargVecInp = sum(nTargVecInp),cVecInp = 1,P2StrategyVec = "uniform",
                                  PTDRunLocal = PTDRunLocal,ParamOfInterest = ParamOfInterest,alphaInp2 = alphaInp2,
                                  quantileEstimationInputArgs = quantileEstimationInputArgs,overlapThreshFactor = overlapThreshFactor)

    CIsPTDUniform[i,] <- ExtractPOI(BaseP2$lastWaveFit$CIsPTD,POI = ParamOfInterest)
    CIsClassicalUniform[i,] <-  ExtractPOI(BaseP2$lastWaveFit$CIsClassical,POI = ParamOfInterest)
    nLabelUniform[i] <- sum(complete.cases(BaseP2$datObs$GoodDat))

    ####### Multiwave labelling ##############
    ActiveP2 <- RunPhase2Multiwave(P1Dat = P1Dat,nTargVecInp = nTargVecInp,cVecInp = cVecInp,P2StrategyVec = P2StrategyVec,
                                    PTDRunLocal = PTDRunLocal,ParamOfInterest = ParamOfInterest,alphaInp2 = alphaInp2,
                                    quantileEstimationInputArgs = quantileEstimationInputArgs,overlapThreshFactor = overlapThreshFactor)

    if(FinalRefitWithPiMat){
      FitFinal <- PTDRunLocal(ProxyDatInp = ActiveP2$datObs$ProxyDat,GoodDatInp = ActiveP2$datObs$GoodDat,
                               WeightsInp = ActiveP2$WFinal,alphaInp = alphaInp2,PiMat = ActiveP2$datObs$Pi)
      CIsActivePTD[i,] <- ExtractPOI(FitFinal$CIsPTD,POI = ParamOfInterest)
    } else {
      CIsActivePTD[i,] <- ExtractPOI(ActiveP2$lastWaveFit$CIsPTD,POI = ParamOfInterest)
    }
    nLabelActive[i] <- sum(complete.cases(ActiveP2$datObs$GoodDat))

    ####### Generalized raking baselines + FullOptimal-tuned refit (GLM estimands only) ##############
    if(computeRakingCIs){
      CIsActivePTDFullOptimal[i,] <- ExtractPOI(
        PTDRunLocal(ProxyDatInp = ActiveP2$datObs$ProxyDat,GoodDatInp = ActiveP2$datObs$GoodDat,
                    WeightsInp = ActiveP2$WFinal,alphaInp = alphaInp2,TuningScheme = "FullOptimal")$CIsPTD,
        POI = ParamOfInterest)

      if(computeRakingUniform){
        CIsRakingSurveyUniform[i,] <- rake_glm_fit_twophase_poisson(P2DatInp = BaseP2,familyInp = RakingFamily,OutcomeVarName = OutcomeVarName,VOI = ParamOfInterest,alphaInp = alphaInp2)[ParamOfInterest,]
        CIsRakingTheoryUniform[i,] <- rake_glm_fit_MIPW_theory(P2DatInp = BaseP2,familyInp = RakingFamily,OutcomeVarName = OutcomeVarName,alphaInp = alphaInp2,gamma0 = gamma0,cVec = 1)[ParamOfInterest,]
      }
      CIsRakingSurveyActive[i,] <- rake_glm_fit_twophase_poisson(P2DatInp = ActiveP2,familyInp = RakingFamily,OutcomeVarName = OutcomeVarName,VOI = ParamOfInterest,alphaInp = alphaInp2)[ParamOfInterest,]
      CIsRakingTheoryActive[i,] <- rake_glm_fit_MIPW_theory(P2DatInp = ActiveP2,familyInp = RakingFamily,OutcomeVarName = OutcomeVarName,alphaInp = alphaInp2,gamma0 = gamma0,cVec = cVecInp)[ParamOfInterest,]
    }
  }

  ResultsOut <- list(CIsActivePTD=CIsActivePTD,CIsPTDUniform=CIsPTDUniform,CIsClassicalUniform=CIsClassicalUniform,nLabelActive=nLabelActive,nLabelUniform=nLabelUniform)

  if(computeRakingCIs){
    ResultsOut$CIsActivePTDFullOptimal <- CIsActivePTDFullOptimal
    ResultsOut$CIsRakingSurveyActive <- CIsRakingSurveyActive
    ResultsOut$CIsRakingTheoryActive <- CIsRakingTheoryActive
    if(computeRakingUniform){
      ResultsOut$CIsRakingSurveyUniform <- CIsRakingSurveyUniform
      ResultsOut$CIsRakingTheoryUniform <- CIsRakingTheoryUniform
    }
  }

  return(ResultsOut)
}


# ─────────────────────────────────────────────────────────────────────────
# Pilot-and-discard baseline splits the Phase-2 label budget into a small
# full-census pilot (used only to learn varrho) and a single Lemma F.1-constrained final
# wave that treats the pilot-learned varrho as known/historical. Both the Phase-1 pool
# size and the label budget shrink by nPilot; the final estimator never reuses the
# pilot's Phase 1 or Phase 2 data.


# Runs one replicate. Returns list(datObs, WFinal, lastWaveFit, nPilot, nFinal, NFinal,
# pilotFit) -- same shape as RunPhase2Multiwave()'s output (datObs/WFinal/lastWaveFit) plus
# a few diagnostic fields.
#
# Two ways to supply the Phase 1 data:
#  - P1CombinedInp: an already-drawn Phase1Sampling()-shaped object of size NP1. Split into
#    the first nPilot rows (pilot) and the remaining NFinal rows (final) via SubsetP1Dat().
#    Use this to COUPLE pilot-discard to a reference arm drawn from the exact same Phase 1
#    sample -- an arbitrary row-order split of an iid with-replacement draw is a valid
#    sample split.
#  - GoodDatAllInp/ProxyDatAllInp/StrataAllInp/NP1: draw the pilot and final pools as two
#    independent Phase1Sampling() calls instead (standalone use, uncoupled).
RunPhase2PilotDiscard <- function(GoodDatAllInp = NULL, ProxyDatAllInp = NULL, StrataAllInp = NULL, NP1 = NULL,
                                   nTargTot, pilotFrac = 0.25, PTDRunLocal, ParamOfInterest = NULL, alphaInp2 = 0.1,
                                   varrhoStrategy = "NeymanUntunedPTD", kInp = 20,
                                   overlapThreshFactor = 0.25, OverlapUB = 0.95,
                                   P1CombinedInp = NULL){

  nPilot <- round(pilotFrac * nTargTot)
  nFinal <- nTargTot - nPilot

  if(!is.null(P1CombinedInp)){
    NP1 <- nrow(P1CombinedInp$datObs$ProxyDat)
    NFinal <- NP1 - nPilot
    stopifnot(nPilot > 0, NFinal > nFinal, nFinal > 0)
    PilotP1 <- SubsetP1Dat(P1CombinedInp, seq_len(nPilot))
    FinalP1 <- SubsetP1Dat(P1CombinedInp, (nPilot + 1):NP1)
  } else {
    stopifnot(!is.null(NP1), !is.null(GoodDatAllInp), !is.null(ProxyDatAllInp))
    NFinal <- NP1 - nPilot
    stopifnot(nPilot > 0, NFinal > nFinal, nFinal > 0)
    PilotP1 <- Phase1Sampling(GoodDatAll = GoodDatAllInp, ProxyDatAll = ProxyDatAllInp,
                               StrataAll = StrataAllInp, N = nPilot)
    FinalP1 <- Phase1Sampling(GoodDatAll = GoodDatAllInp, ProxyDatAll = ProxyDatAllInp,
                               StrataAll = StrataAllInp, N = NFinal)
  }

  ## 1. Pilot: full-census labelling, PTD fit -> learn varrho. Every pilot unit is labelled
  ## (GoodDatUnobs already IS the label), so IPW weights are trivially all 1.
  ProxyDatPilot <- PilotP1$datObs$ProxyDat
  GoodDatPilot <- PilotP1$GoodDatUnobs
  StrataPilot <- PilotP1$datObs$StrataVec

  PilotFit <- PTDRunLocal(ProxyDatInp = ProxyDatPilot, GoodDatInp = GoodDatPilot,
                           WeightsInp = rep(1, nPilot), alphaInp = alphaInp2)
  DiffInfluencePilot <- ExtractPOI(PilotFit$datForLabelingRule$DiffInfluenceCalib, POI = ParamOfInterest, row = FALSE)

  ## 2. Final: single wave using the pilot-learned varrho (disjoint from the pilot either way)
  GoodDatObsCurr <- FinalP1$datObs$GoodDat
  N <- nrow(GoodDatObsCurr)
  idxIncomplete <- !complete.cases(GoodDatObsCurr)          # all TRUE: fresh pool
  NUnlabled <- sum(idxIncomplete)
  OneMinusPiProdFinal <- ComputeOneMinusPiProd(FinalP1$datObs$Pi, N)  # all 1's: fresh pool

  if(varrhoStrategy == "NeymanUntunedPTD"){
    HatCursiveRhoStratVec <- NeymanVarrhoFromPilot(DiffInfluencePilot = DiffInfluencePilot,
                                                     StrataPilot = StrataPilot,
                                                     StrataFinal = FinalP1$datObs$StrataVec)
  } else if(varrhoStrategy == "ActiveKNNUntunedPTD"){
    HatCursiveRhoStratVec <- KNNVarrhoFromPilot(DiffInfluencePilot = DiffInfluencePilot,
                                                  ProxyDatPilot = ProxyDatPilot,
                                                  ProxyDatFinal = FinalP1$datObs$ProxyDat, kInp = kInp)
  } else {
    stop("varrhoStrategy must be 'NeymanUntunedPTD' or 'ActiveKNNUntunedPTD'")
  }

  PiCurrWaveNonnormalized <- sqrt(HatCursiveRhoStratVec / OneMinusPiProdFinal)

  if((nFinal / NUnlabled) > OverlapUB){
    print("Warning not enough unlabelled points remain for proposed sampling scheme")
  }
  OverlapLB <- overlapThreshFactor * nFinal / NUnlabled

  OverlapBudgeIncorp <- find_OptimWith_overlap_budgetConst(sqrt_h_vec = PiCurrWaveNonnormalized,
                                                             idxIncompInp = idxIncomplete,
                                                             nTargInp = nFinal, a = OverlapLB, b = OverlapUB)
  PiCurrWave <- OverlapBudgeIncorp$pi_star_vec
  IdxToLabel <- idxIncomplete & (runif(N) < PiCurrWave)

  FinalDatObsUpdated <- FinalP1$datObs
  FinalDatObsUpdated$GoodDat[IdxToLabel, ] <- FinalP1$GoodDatUnobs[IdxToLabel, ]
  FinalDatObsUpdated$Iobs <- matrix(IdxToLabel, ncol = 1, dimnames = list(NULL, "Wave1"))
  FinalDatObsUpdated$Pi   <- matrix(PiCurrWave, ncol = 1, dimnames = list(NULL, "Wave1"))

  WFinal <- ExtractWCurr(DatObsCurrInp2 = FinalDatObsUpdated, cVec = 1)
  # No PiMat passed here -- for a single (K=1) wave, ExtractWCurr's weights and
  # compute_WIPW_marginal(PiMat) are mathematically identical (both reduce to 1/Pi), so
  # the final refit done elsewhere for multiwave quantile estunation is the same in these settings.
  FinalFit <- PTDRunLocal(ProxyDatInp = FinalDatObsUpdated$ProxyDat, GoodDatInp = FinalDatObsUpdated$GoodDat,
                           WeightsInp = WFinal, alphaInp = alphaInp2)

  return(list(datObs = FinalDatObsUpdated, WFinal = WFinal, lastWaveFit = FinalFit,
              nPilot = nPilot, nFinal = nFinal, NFinal = NFinal, pilotFit = PilotFit))
}



# Draws a Phase 1 sample of size N exclusively from the target population (mirrors
# Phase1Sampling()'s exact with-replacement draw, since Phase1Sampling() itself doesn't
# expose which rows it drew), additionally tracking each drawn unit's precomputed
# historical varrho (population-indexed, from EstimateHistoricalVarrho()).
Phase1SamplingTargetWithHistoricalVarrho <- function(GoodDatTargetAll, ProxyDatTargetAll, HistoricalVarrhoOnAllTargSamples,HistoricalUVecAllTargSamplesBatchActive=NULL, N){
  idxPhase1 <- sample(seq_len(nrow(GoodDatTargetAll)), size = N, replace = TRUE)
  GoodDatUnobs <- GoodDatTargetAll[idxPhase1, ]
  GoodDatObs <- data.frame(matrix(NA, nrow = nrow(GoodDatUnobs), ncol = ncol(GoodDatUnobs)))
  names(GoodDatObs) <- names(GoodDatUnobs)
  datObs <- list(GoodDat = GoodDatObs, ProxyDat = ProxyDatTargetAll[idxPhase1, ], Pi = NULL, Iobs = NULL,
                 StrataVec = NULL)
  return(list(GoodDatUnobs = GoodDatUnobs, datObs = datObs, HistoricalVarrho = HistoricalVarrhoOnAllTargSamples[idxPhase1],
              HistoricalUVecBatchActive=HistoricalUVecAllTargSamplesBatchActive[idxPhase1]))
}


# Runs ONE replicate of a Multiwave Phase II sample given an input Phase I sample 
# and a historical estimate of varrho as input to determine the sampling rule for the first wave.
#Later waves are implemented via ActiveKNNUntunedPTD, but in our numerical experiments we consider the case
# where there is just one big wave in Phase II that is informed by the historical data (accomplished by setting cVecInp=1 and nTargVecInp to be a scalar) )
RunPhase2MultiwaveHistoricalVarrhoFirstWave <- function(P1Dat, nTargVecInp, cVecInp, PTDRunLocal,
                                                   ParamOfInterest = NULL, alphaInp2 = 0.1,
                                                   overlapThreshFactor = 0.25,
                                                   quantileEstimationInputArgs = NULL){

  P2StrategyVec <- c("PrespecVarrho", rep("ActiveKNNUntunedPTD", length(nTargVecInp) - 1))

  argsStrategyCurr <- list(varrhoPrespec = P1Dat$HistoricalVarrho)

  if(!is.null(quantileEstimationInputArgs)){
    q <- quantileEstimationInputArgs$q
    proxyVar <- quantileEstimationInputArgs$proxyVar
    N <- nrow(P1Dat$datObs$ProxyDat)
    argsStrategyCurr$q <- q
    argsStrategyCurr$gammaHatAll <- weighted_quantile(x = P1Dat$datObs$ProxyDat[[proxyVar]], probs = q, weights = rep(1, N))
  } else {
    proxyVar <- NULL # irrelevant for GLM/mean strategies; just matches Phase2RunWave's own default
  }

  P2WcurrDat <- P1Dat

  for(k in seq_along(nTargVecInp)){
    P2WcurrDat <- Phase2RunWave(DatObsInp = P2WcurrDat$datObs, GoodDatUnobsInp = P2WcurrDat$GoodDatUnobs,
                                 nTarg = nTargVecInp[k], strategy = P2StrategyVec[k],
                                 argsStrategy = argsStrategyCurr, overlapThreshFactor = overlapThreshFactor,
                                 proxyVar = proxyVar)
    WCurrWave <- ExtractWCurr(DatObsCurrInp2 = P2WcurrDat$datObs, cVec = cVecInp)

    FitWaveCurr <- PTDRunLocal(ProxyDatInp = P2WcurrDat$datObs$ProxyDat,
                                GoodDatInp  = P2WcurrDat$datObs$GoodDat,
                                WeightsInp  = WCurrWave, alphaInp = alphaInp2)

    argsStrategyCurr$DiffInfluenceCalib <- ExtractPOI(InputDat = FitWaveCurr$datForLabelingRule$DiffInfluenceCalib,
                                                       POI = ParamOfInterest, row = FALSE)
    argsStrategyCurr$WCurrWave <- WCurrWave
    argsStrategyCurr$q <- FitWaveCurr$datForLabelingRule$q
    argsStrategyCurr$thetaPTDestCurr <- FitWaveCurr$datForLabelingRule$thetaPTDestCurr
    argsStrategyCurr$gammaHatAll <- FitWaveCurr$datForLabelingRule$gammaHatAll
    argsStrategyCurr$lambdaPrev <- FitWaveCurr$datForLabelingRule$lambdaTuned
  }

  return(list(datObs = P2WcurrDat$datObs, WFinal = WCurrWave, lastWaveFit = FitWaveCurr))
}
