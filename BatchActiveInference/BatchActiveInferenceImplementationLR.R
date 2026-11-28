#Implement Batch Active inference for linear regression from Zrnic and Candes
library(xgboost)

EstimateUvecAll <- function(YHistorical,YhatHistorical,XHistorical,YhatTarg,XTarg ,ParamOfInterest,TuneCV=TRUE){
  #Estimate hessian
  HessInv <- solve(t(XHistorical)%*% XHistorical)
  idxPOI <- which(colnames(XHistorical)==ParamOfInterest)
  HessTermUvec <- as.vector(abs(XTarg %*% HessInv[,idxPOI]))

  #Fit uncertainty model
  XHistoricalNoInt <- XHistorical[,-which(colnames(XHistorical)=="Intercept")]
  XTargNoInt <- XTarg[,-which(colnames(XTarg)=="Intercept")]
  
  xgbParams <- list(eta = 0.3, max_depth = 7, objective = "reg:absoluteerror")
  nroundsXGB <- 2000
  FeatureDatHist <- cbind(YhatHistorical,XHistoricalNoInt)
  colnames(FeatureDatHist)[1] <- "Yhat"
  FeatureDatTarg <- cbind(YhatTarg,XTargNoInt)
  colnames(FeatureDatTarg)[1] <- "Yhat"
  
  
  
  
  absResid <- abs(YHistorical - YhatHistorical)
  dtrainErr <- xgb.DMatrix(FeatureDatHist, label = absResid)
  if(TuneCV){
    #Choose tree depth and number of rounds by 5-fold CV on the historical data only
    cvFits <- lapply(c(2,4,6), function(d) xgb.cv(list(eta = 0.05, max_depth = d, objective = "reg:absoluteerror"), dtrainErr,
                                                  nrounds = 3000, nfold = 5, early_stopping_rounds = 50, verbose = 0))
    best <- which.min(sapply(cvFits, function(cv) cv$evaluation_log$test_mae_mean[cv$best_iteration]))
    xgbParams <- list(eta = 0.05, max_depth = c(2,4,6)[best], objective = "reg:absoluteerror")
    nroundsXGB <- cvFits[[best]]$best_iteration
  }
  tree_err <- xgb.train(xgbParams, dtrainErr, nrounds = nroundsXGB)
  
  predicted_errs <- pmax(predict(tree_err, xgb.DMatrix(FeatureDatTarg)), 0)

  UscoreTargAll <- abs(predicted_errs) *HessTermUvec
  return(UscoreTargAll)
}

BatchActiveLinearReg <- function(XmatTarg,YTarg,YhatTarg,uVecTarg,nb,alpha,tau=0.001){
  N <- nrow(XmatTarg)
  piUnif <- nb/N
  eta <- piUnif/mean(uVecTarg)
  labellingProbsUnclipped <- (1-tau)*eta*uVecTarg + tau*piUnif
  LabellingProbsClipped <- pmin(pmax(labellingProbsUnclipped,0),1)
  
  #Select Phase II labels
  xi <- I(runif(N)<LabellingProbsClipped)
  
  #Fit PPI estimator
  active_labels <- (YTarg-YhatTarg)*xi/LabellingProbsClipped + YhatTarg
  HessInv <- solve((t(XmatTarg) %*% XmatTarg)/N)
  pointEstActive <- (HessInv/N) %*% t(XmatTarg) %*% active_labels
  
  #Calculate asymptotic variance
  resid <- active_labels- XmatTarg %*% pointEstActive
  residMat <- matrix(rep(resid,ncol(XmatTarg)),ncol=ncol(XmatTarg),byrow = FALSE)
  VCovPPI_Meat <- var(residMat*XmatTarg)
  VarPPI <- HessInv %*% VCovPPI_Meat %*% HessInv
  
  
  #Calculating CIs
  SEPPIAsympEst <- sqrt(diag(VarPPI/N))
  CI_lbs <- matrix(pointEstActive-qnorm(1-alpha/2)*SEPPIAsympEst,ncol = 1)
  CI_ubs <- matrix(pointEstActive+qnorm(1-alpha/2)*SEPPIAsympEst,ncol = 1)
  
  CIMatOut <- cbind(matrix(pointEstActive,ncol=1),CI_lbs,CI_ubs)
  rownames(CIMatOut) <- colnames(XmatTarg)
  colnames(CIMatOut) <- c("Estimate","CI_lb","CI_ub")
  ListOut <- list(CIsAndEsts=CIMatOut,nLabelled=sum(xi))
  return(ListOut)
}