# No-revisit variant of the two-phase multiwave architecture. Built to answer a
# question of how much does the ability to revisit earlier (unlabeled) Phase-1 units across waves buy an active
# method, relative to an otherwise identical procedure that commits to ordered pools of units that can be labeled in each wave
#
# Design: partition the NP1 Phase-1 units into length(nTargVec) disjoint "arrival batches"
# up front, batch_k sized proportional to nTargVec[k]

# The following function randomly assigns each of the N Phase-1 units to exactly one wave in 1:length(nTargVec),
# with batch sizes proportional to nTargVec.
AssignNoRevisitBatches <- function(N, nTargVec){
  nTargTot   <- sum(nTargVec)
  batchSizes <- round(N * nTargVec / nTargTot)
  diff       <- N - sum(batchSizes)
  # Dealing with rounding errors to ensure that each Phase I unit is assigned to a batch
  if (diff != 0) batchSizes[length(batchSizes)] <- batchSizes[length(batchSizes)] + diff
  stopifnot(all(batchSizes > 0), sum(batchSizes) == N)

  perm   <- sample(1:N)
  waveOf <- integer(N)
  startIdx <- 1
  for (k in seq_along(batchSizes)) {
    endIdx <- startIdx + batchSizes[k] - 1
    waveOf[perm[startIdx:endIdx]] <- k
    startIdx <- endIdx + 1
  }
  return(waveOf)
}


# No-revisit analog of Phase2RunWave. Supports "uniform" (the burn wave),
# "ActiveKNNUntunedPTD", "IsotonicActivePTDPrevlambdaOpt", and "FittedCopulaActivePTD"
# (post-burn waves). In this sampling scheme for wave k one can only label units where (waveOf==k).
# units outside the current batch get Pi forced to 0,
# i.e. zero probability of being removed from contention this wave
# See ExtractWCurrNoRevisit for how this Pi structure is turned into IPW weights.
Phase2RunWaveNoRevisit <- function(DatObsInp, GoodDatUnobsInp, nTarg, waveOf, waveNum,
                                   strategy            = "uniform",
                                   argsStrategy        = NULL,
                                   overlapThreshFactor = 0.25,
                                   OverlapUB           = 0.95,
                                   proxyVar            = "Yield"){

  GoodDatObsCurr <- DatObsInp$GoodDat
  N              <- nrow(GoodDatObsCurr)
  idxEligible    <- (waveOf == waveNum) & !complete.cases(GoodDatObsCurr)
  NEligible      <- sum(idxEligible)

  if(strategy == "uniform"){
    PiCurrWave <- rep(0, N)
    PiCurrWave[idxEligible] <- nTarg / NEligible
    IdxToLabel <- idxEligible & (runif(N) < PiCurrWave)

  } else if(strategy %in% c("ActiveKNNUntunedPTD", "IsotonicActivePTDPrevlambdaOpt", "FittedCopulaActivePTD")){

   if(strategy == "ActiveKNNUntunedPTD"){
     PiCurrWaveNonnormalized <-  KNNActivePTDWave(
        DiffInfluenceFunctionsCalib = argsStrategy$DiffInfluenceCalib,
        DatObsCurrInp = DatObsInp,
        WCurrInp      = argsStrategy$WCurrWave)
    } else if(strategy == "IsotonicActivePTDPrevlambdaOpt"){
      PiCurrWaveNonnormalized <-  IsotonicActivePTDWaveQuantile(
        DatObsCurrInp = DatObsInp,
        WCurrInp      = argsStrategy$WCurrWave,
        q             = argsStrategy$q,
        thetaHatInp   = argsStrategy$thetaPTDestCurr,
        gammaHatInp   = argsStrategy$gammaHatAll,
        proxyVar      = proxyVar,
        lambda_fixed  = argsStrategy$lambdaPrev)
    } else {
      PiCurrWaveNonnormalized <-  FittedCopulaActivePTDWaveQuantile(
        DatObsCurrInp = DatObsInp,
        WCurrInp      = argsStrategy$WCurrWave,
        q             = argsStrategy$q,
        thetaHatInp   = argsStrategy$thetaPTDestCurr,
        gammaHatInp   = argsStrategy$gammaHatAll,
        proxyVar      = proxyVar,
        lambda_fixed  = argsStrategy$lambdaPrev,
        rho0          = argsStrategy$rho0Prespecified)
    }

    if (nTarg / NEligible > OverlapUB)
      print("Warning: not enough eligible points remain in this wave's batch for proposed sampling scheme")

    OverlapLB <- overlapThreshFactor * nTarg / NEligible

    result <- find_OptimWith_overlap_budgetConst(
                sqrt_h_vec   = PiCurrWaveNonnormalized,
                idxIncompInp = idxEligible,
                nTargInp     = nTarg,
                a            = OverlapLB,
                b            = OverlapUB)

    PiCurrWave <- rep(0, N)
    PiCurrWave[idxEligible] <- result$pi_star_vec[idxEligible]
    IdxToLabel <- idxEligible & (runif(N) < PiCurrWave)

  } else {
    stop(paste0("Phase2RunWaveNoRevisit: unsupported strategy '", strategy, "'"))
  }

  DatObsUpdated <- DatObsInp
  DatObsUpdated$GoodDat[IdxToLabel, ] <- GoodDatUnobsInp[IdxToLabel, ]

  if(is.null(DatObsInp$Iobs)){
    DatObsUpdated$Iobs <- matrix(IdxToLabel, ncol = 1, dimnames = list(NULL, "Wave1"))
    DatObsUpdated$Pi   <- matrix(PiCurrWave, ncol = 1, dimnames = list(NULL, "Wave1"))
  } else {
    K <- ncol(DatObsInp$Iobs) + 1
    wname <- paste0("Wave", K)
    DatObsUpdated$Iobs <- cbind(DatObsInp$Iobs, IdxToLabel);  colnames(DatObsUpdated$Iobs)[K] <- wname
    DatObsUpdated$Pi   <- cbind(DatObsInp$Pi,   PiCurrWave);  colnames(DatObsUpdated$Pi)[K]   <- wname
  }

  return(list(GoodDatUnobs = GoodDatUnobsInp, datObs = DatObsUpdated))
}


# IPW weights for the no-revisit setting. Because batch assignment is fixed within a
# simulation, each unit has exactly one wave in which it is ever at risk of selection
# (Pi==0 in every other wave), so the standard single-draw IPW weight W_i = I_i / pi_i
# applies
# compute_WIPW_marginal(PiMat) already reduces to exactly pi_{i,currBatch} under this Pi structure (survival probability is 1 before the
# unit's own batch-wave and Pi is 0 after it), so it directly gives 1/pi_i; multiplying by
# the "ever selected" indicator gives the full IPW weight.
#
# 1/pi_i alone is only calibrated relative to the unit's own batch (batches are disjoint,
# unlike the revisit setting where every unlabeled unit is eligible every wave), so before
# the last wave sum(W) collapses to NConsideredSoFar (size of the batches processed so
# far) rather than N. Rescaling by N/NConsideredSoFar restores E[W]=1 over the full
# population -- the no-revisit analog of ExtractWCurr's cVecNormalized renormalization. At
# the final wave NConsideredSoFar==N (batches partition all N units), so this is a no-op.
ExtractWCurrNoRevisit <- function(DatObsCurrInp2, waveOf){
  N <- length(waveOf)
  Kcurr <- ncol(as.matrix(DatObsCurrInp2$Iobs))
  NConsideredSoFar <- sum(waveOf <= Kcurr)

  IobsAny <- rowSums(as.matrix(DatObsCurrInp2$Iobs)) > 0
  # Units not yet (or never) selected can have marginal Pi==0 (not yet in play), so
  # 1/marginal_prob is Inf there; but those units should have 0 weight since their Phase II data isn't used in any estimator
  W <- rep(0, length(IobsAny))
  W[IobsAny] <- compute_WIPW_marginal(DatObsCurrInp2$Pi)[IobsAny] * (N / NConsideredSoFar)
  return(W)
}
