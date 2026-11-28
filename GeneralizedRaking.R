library(survey)
library(sandwich)

# Fits a GLM coefficient via generalized raking on a two-phase (Poisson/Bernoulli-sampled)
# design, as a baseline to compare against the weighted PTD estimator.
#
# P2DatInp        : labelled Phase-2 dataset (P2DatInp$datObs$ProxyDat / GoodDat / Pi),
#                   e.g. as returned by Phase2RunWave()/RunPhase2Multiwave().
# familyInp       : "binomial" for logistic regression, anything else -> linear (lm).
# OutcomeVarName  : name of the outcome variable (present in both ProxyDat and GoodDat).
# VOI             : name of the regression coefficient of interest. Only used to select
#                   which influence-function column is the raking variable when
#                   useFullInfluenceVec = FALSE; ignored when TRUE.
# alphaInp        : significance level for the reported CI.
# useFullInfluenceVec : if TRUE (default -- this is what every experiment in this project
#                   actually uses), rakes on the FULL phase-1 influence-function vector --
#                   one raking variable per regression coefficient
#                   (make.formula(colnames(infl))) -- rather than just the coefficient of
#                   interest's influence function. If FALSE, rakes on the single phase-1
#                   influence-function column for VOI only (make.formula("infl")).
rake_glm_fit_twophase_poisson <- function(P2DatInp,
                                      familyInp,OutcomeVarName,VOI,alphaInp,
                                      useFullInfluenceVec = TRUE) {
  varNames <- names(P2DatInp$datObs$ProxyDat)
  covariateNames <- setdiff(varNames, OutcomeVarName)

  RegFormula <- as.formula(
    paste(OutcomeVarName, "~", paste(covariateNames, collapse = " + "))
  )

  ## 1. phase-1 model on the FULL phase-1 sample using imputed/error-prone data
  if (familyInp == "binomial"){
    phase1 <- glm(RegFormula, family = binomial, data = P2DatInp$datObs$ProxyDat)
  }else{
     phase1 <- lm(RegFormula, data = P2DatInp$datObs$ProxyDat)
  }

  ## 2. influence function terms for all regression coefficients, using the proxy data
  inflAll <- sandwich::estfun(phase1) %*% sandwich::bread(phase1)

  ## 3. Format combined dataset for raking

  ProxyDatRenameVars <- P2DatInp$datObs$ProxyDat
  names(ProxyDatRenameVars) <- paste0(names(P2DatInp$datObs$ProxyDat),"_preds")
  datComb <- cbind(ProxyDatRenameVars,P2DatInp$datObs$GoodDat)

  if(useFullInfluenceVec){
    # Rake on the full influence-function vector (one raking variable per coefficient).
    colnames(inflAll) <- paste0("if", seq_len(ncol(inflAll)))
    datComb <- cbind(datComb, as.data.frame(inflAll))
    calibFormula <- make.formula(colnames(inflAll))
  } else {
    # Rake on just the influence function of the coefficient of interest (VOI).
    datComb$infl <- inflAll[,VOI]
    calibFormula <- make.formula("infl")
  }

  datComb$probsMarginal <- compute_probs_marginal(P2DatInp$datObs$Pi)
  datComb$idxP2sample <- complete.cases(P2DatInp$datObs$GoodDat)

  ## 4. two-phase design:
  ##    phase 1 = SRS from an infinite population -> id = ~1, nothing else
  ##    phase 2 = Poisson / Bernoulli, KNOWN probs -> supply them, no strata
   des2phase <- twophase(id     = list(~1, ~1),
                  strata = list(NULL, NULL),
                  probs  = list(NULL, ~probsMarginal),
                  subset = ~idxP2sample,
                  data   = datComb,
                  method = "full")

  ## 5. generalized raking: calibrate phase-2 weights to the ESTIMATED phase-1 IF totals
  cal2phase <- calibrate(des2phase, calibFormula,
                   phase = 2, calfun = "raking")

  ## 6. target model on validated data with raked weights
  if(familyInp == "binomial"){
    svyGLMfit <- svyglm(RegFormula, design = cal2phase, family = quasibinomial())
  } else{
    svyGLMfit <- svyglm(RegFormula, design = cal2phase, family = gaussian())
  }

   resultsOut <- cbind(svyGLMfit$coefficients,confint(svyGLMfit,level = 1-alphaInp))
   colnames(resultsOut) <- c("Estimate","CI_lb","CI_ub")
   return(resultsOut)
}


# Generalized raking baseline implementing the theory-derived procedure from Appendix E.2
#
# P2DatInp       : labelled Phase-2 dataset, same shape as rake_glm_fit_twophase_poisson()'s
#                  argument (P2DatInp$datObs$ProxyDat / GoodDat / Pi / Iobs).
# familyInp      : accepts "linear"/"logistic" (weightedPTD.glm.R's RegType convention) OR
#                  "binomial" (rake_glm_fit_twophase_poisson()'s convention) as a synonym for
#                  logistic.
# OutcomeVarName : name of the outcome variable (present in both ProxyDat and GoodDat).
# alphaInp       : significance level for the reported CI.
# gamma0         : known population-level phase-1 (proxy-model) coefficient vector. If
#                  named, reordered to match the design matrix's column order
#                  (c("(Intercept)", covariate names in ProxyDat's column order, excluding
#                  OutcomeVarName)); if unnamed, must already be in that order and length.
# cVec           : same cVec you'd pass to Phase2RunWave()/ExtractWCurr() for this P2Dat
#                  (needed to compute the multiwave IPW weights via ExtractWCurr()).
#
# Returns a matrix with rownames = regression coefficient names and columns
# Estimate/CI_lb/CI_ub -- same format as rake_glm_fit_twophase_poisson() (no VOI argument
# here -- Z is always the FULL gamma0-based vector; callers extract
# the coefficient of interest's row themselves, e.g. resultsOut[VOI,]).
rake_glm_fit_MIPW_theory <- function(P2DatInp, familyInp, OutcomeVarName, alphaInp,
                                      gamma0, cVec){

  #Setting up psidot/psidotdot, same formulas as weightedPTD.glm.R
  if(familyInp %in% c("linear","Linear","Gaussian","gaussian","Normal","normal","OLS","ols")){
    psidot <- function(s){return(s)}
    psidotdot <- function(s){return(rep(1,length(s)))}
    familyLocal <- gaussian(link = "identity")
  } else if(familyInp %in% c("logistic","Logistic","logit","binomial","Binomial")){
    psidot <- function(s){return(1/(1+exp(-s)))}
    psidotdot <- function(s){return(exp(s)/((1+exp(s))^2))}
    familyLocal <- binomial(link = "logit")
  }

  ProxyDat <- P2DatInp$datObs$ProxyDat
  GoodDat  <- P2DatInp$datObs$GoodDat
  RegFormula <- as.formula(paste0(OutcomeVarName,"~ ."))

  N <- nrow(ProxyDat)
  d <- ncol(GoodDat)

  IdxComplete <- complete.cases(GoodDat)
  GoodDatCalib  <- GoodDat[IdxComplete,]
  ProxyDatCalib <- ProxyDat[IdxComplete,]

  #Design matrices (intercept + covariates, excluding the outcome), same construction as weightedPTD.glm.R
  ProxyDatCovs      <- cbind(rep(1,nrow(ProxyDat)),as.matrix(ProxyDat)[,which(names(ProxyDat) != OutcomeVarName)])
  ProxyDatCovsCalib <- cbind(rep(1,nrow(ProxyDatCalib)),as.matrix(ProxyDatCalib)[,which(names(ProxyDatCalib) != OutcomeVarName)])
  GoodDatCovsCalib  <- cbind(rep(1,nrow(GoodDatCalib)),as.matrix(GoodDatCalib)[,which(names(GoodDatCalib) != OutcomeVarName)])
  colnames(ProxyDatCovs)[1] <- colnames(ProxyDatCovsCalib)[1] <- colnames(GoodDatCovsCalib)[1] <- "(Intercept)"

  #Align gamma0 to the design matrix's column order if it's named; otherwise assume it already matches
  if(!is.null(names(gamma0))){
    stopifnot(all(colnames(ProxyDatCovs) %in% names(gamma0)))
    gamma0 <- gamma0[colnames(ProxyDatCovs)]
  } else {
    stopifnot(length(gamma0)==ncol(ProxyDatCovs))
  }

  ##################### Step 1: Z_i = HessGamma0^{-1} l-dot_gamma0(Xtil_i), all N Phase-1 units ####################
  #Same formulas as HessGamma/dotLossProxyAll in weightedPTD.glm.R, but with gamma0 in place of gammaHatAll

  dotLossProxyAll_gamma0 <- matrix(rep((psidot(ProxyDatCovs %*% gamma0)-ProxyDat[[OutcomeVarName]])
                                        ,d),ncol = d,byrow = F)*ProxyDatCovs

  weightHessGamma0 <- psidotdot(ProxyDatCovs %*% gamma0)
  weightHessGamma0Mat <- matrix(rep(weightHessGamma0,d),ncol=d,byrow=F)
  HessGamma0 <- (t(weightHessGamma0Mat * ProxyDatCovs) %*% ProxyDatCovs)/N

  #Z_i as rows: Z = l-dot_gamma0 %*% HessGamma0^{-1} (valid since HessGamma0 is symmetric)
  Z <- dotLossProxyAll_gamma0 %*% solve(HessGamma0)
  colnames(Z) <- paste0("Z",seq_len(d))

  ##################### Step 2: multiwave IPW weights (via ExtractWCurr) + solve for lambda ####################
  #ExtractWCurr gives W_i = 0 exactly for never-labelled units, so no explicit subsetting to
  #the labelled set is needed below -- their contribution to the raking equation is 0 either way.
  WCurr <- ExtractWCurr(DatObsCurrInp2 = P2DatInp$datObs, cVec = cVec)


  ZcolSums <- colSums(Z)
  dualObj <- function(lambda){
    sum(WCurr * exp(as.vector(Z %*% lambda))) - sum(lambda * ZcolSums)
  }
  dualGrad <- function(lambda){
    as.vector(colSums(WCurr * as.vector(exp(Z %*% lambda)) * Z) - ZcolSums)
  }
  lambdaOpt <- optim(par = rep(0,d), fn = dualObj, gr = dualGrad, method = "BFGS")
  lambdaHat <- lambdaOpt$par

  ##################### Step 3: raking weights ####################
  WStar <- WCurr * as.vector(exp(Z %*% lambdaHat))
  WStarCalib <- WStar[IdxComplete]

  ##################### Step 4: theta-hat^GR via weighted GLM on the good data, using W* ####################
  thetaGRFit <- glm(formula = RegFormula,family = familyLocal,data = GoodDatCalib,weights = WStarCalib)
  thetaGR <- thetaGRFit$coefficients
  CoefNames <- names(thetaGR)

  ##################### Step 5: estimating asymptotic variance (derived in Theorem E.2) ####################

  WCalib <- WCurr[IdxComplete]
  WeightsCalibMat <- matrix(rep(WCalib,d),ncol=d,byrow=F)

  dotLossGoodCalib <- matrix(rep((psidot(GoodDatCovsCalib %*% thetaGR)-GoodDatCalib[[OutcomeVarName]])
                                  ,d),ncol = d,byrow = F)*GoodDatCovsCalib
  dotLossProxyCalib_gamma0 <- matrix(rep((psidot(ProxyDatCovsCalib %*% gamma0)-ProxyDatCalib[[OutcomeVarName]])
                                          ,d),ncol = d,byrow = F)*ProxyDatCovsCalib

  Sig11 <- (t(WeightsCalibMat*dotLossGoodCalib) %*% (WeightsCalibMat*dotLossGoodCalib))/N
  Sig12 <- (t(WeightsCalibMat*dotLossGoodCalib) %*% (WeightsCalibMat*dotLossProxyCalib_gamma0))/N
  Sig22 <- (t(WeightsCalibMat*dotLossProxyCalib_gamma0) %*% (WeightsCalibMat*dotLossProxyCalib_gamma0))/N
  Sig13 <- (t(WeightsCalibMat*dotLossGoodCalib) %*% dotLossProxyCalib_gamma0)/N
  Sig33 <- (t(dotLossProxyAll_gamma0) %*% dotLossProxyAll_gamma0)/N

  weightHessTheta <- WCalib * psidotdot(GoodDatCovsCalib %*% thetaGR)
  weightHessThetaMat <- matrix(rep(weightHessTheta,d),ncol=d,byrow=F)
  HessTheta <- (t(weightHessThetaMat * GoodDatCovsCalib) %*% GoodDatCovsCalib)/N

  InvHessTheta <- solve(HessTheta)
  InvSig33 <- solve(Sig33)

  SigDeltaZ <- Sig11 + Sig13 %*% InvSig33 %*% Sig22 %*% InvSig33 %*% t(Sig13) -
               Sig13 %*% InvSig33 %*% t(Sig12) - Sig12 %*% InvSig33 %*% t(Sig13)
  SigDotlZ <- Sig13 %*% InvSig33 %*% t(Sig13)

  SigmaGR <- InvHessTheta %*% (SigDeltaZ + SigDotlZ) %*% InvHessTheta

  ##################### Step 6: point estimates and CIs ####################
  SEs <- sqrt(diag(SigmaGR)/N)
  CI_lbs <- matrix(thetaGR-qnorm(1-alphaInp/2)*SEs,ncol=1)
  CI_ubs <- matrix(thetaGR+qnorm(1-alphaInp/2)*SEs,ncol=1)

  resultsOut <- cbind(matrix(thetaGR,ncol=1),CI_lbs,CI_ubs)
  rownames(resultsOut) <- CoefNames
  colnames(resultsOut) <- c("Estimate","CI_lb","CI_ub")
  return(resultsOut)
}
