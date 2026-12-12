scTenifoldOE <- function(countMatrix,
                         gOE,
                         oe_factor = 10,
                         qc = TRUE,
                         qc_mtThreshold = 0.1,
                         qc_minLSize = 500,
                         qc_minCells = 25,
                         nc_lambda = 0,
                         nc_nNet = 10,
                         nc_nCells = 500,
                         nc_nComp = 3,
                         nc_scaleScores = TRUE,
                         nc_symmetric = FALSE,
                         nc_q = 0.9,
                         td_K = 3,
                         td_maxIter = 1000,
                         td_maxError = 1e-5,
                         td_nDecimal = 3,
                         ma_nDim = 2,
                         nCores = parallel::detectCores()) {
  
  cli::cli_h1("scTenifoldOE")
  cli::cli_alert_info("Simulating {gOE} gene overexpression (factor = {oe_factor})")
  if (!gOE %in% rownames(countMatrix)) {
    cli::cli_alert_danger("{gOE} is not present in the count matrix")
    cli::cli_abort("{gOE} not found")
  }
  if (isTRUE(qc)) {
	countMatrix=as.matrix(countMatrix)
    countMatrix <- scTenifoldNet::scQC(countMatrix, 
                                       maxMTratio = qc_mtThreshold,
								 minPCT = 0,
                                       minLibSize = qc_minLSize)
    #countMatrix <- countMatrix[rowSums(countMatrix != 0) >= qc_minCells, ]
    #cli::cli_alert_success("QC applied: retained {nrow(countMatrix)} genes, {ncol(countMatrix)} cells")
    if (!gOE %in% rownames(countMatrix)) {
      cli::cli_abort("{gOE} lost after QC")
    }
  }
  cli::cli_alert_info("Building {nc_nNet} networks with {nc_nCells} cells each...")
  WT_networks <- scTenifoldNet::makeNetworks(
    X = countMatrix,
    q = nc_q,
    nNet = nc_nNet,
    nCells = nc_nCells,
    scaleScores = nc_scaleScores,
    symmetric = nc_symmetric,
    nComp = nc_nComp,
    nCores = nCores
  )
  cli::cli_alert_info("Tensor decomposition (K = {td_K})...")
  WT_tensor <- scTenifoldNet::tensorDecomposition(
    xList = WT_networks,
    K = td_K,
    maxError = td_maxError,
    maxIter = td_maxIter,
    nDecimal = td_nDecimal
  )
  WT <- WT_tensor$X
  WT <- scTenifoldKnk:::strictDirection(WT, lambda = nc_lambda)
  WT <- as.matrix(WT)
  diag(WT) <- 0
  WT <- t(WT)
  cli::cli_alert_success("Prepared WT adjacency matrix")
  cli::cli_alert_info("Simulating overexpression of {gOE}")
  OE <- WT
  OE[gOE, ] <- OE[gOE, ] * oe_factor
  cli::cli_alert_info("Manifold alignment (d = {ma_nDim})...")
  MA <- scTenifoldNet::manifoldAlignment(WT, OE, d = ma_nDim, nCores = nCores)
  DR <- scTenifoldKnk:::dRegulation(MA, gKO = gOE)
  outputList <- list()
  outputList$tensorNetworks$WT <- Matrix::Matrix(WT)
  outputList$tensorNetworks$OE <- Matrix::Matrix(OE)
  outputList$manifoldAlignment <- MA
  outputList$diffRegulation <- DR
  cli::cli_alert_success("Finished scTenifoldOE for {gOE}")
  return(outputList)
}
scTenifoldOE2 <- function(countMatrix, gOE, nCores = 5) {
  min.cells <- ncol(countMatrix) * 0.05
  countMatrix <- countMatrix[rowSums(countMatrix > 0) >= min.cells, ]
  if(ncol(countMatrix) > 10000){
    set.seed(123)
    countMatrix <- countMatrix[, sample(ncol(countMatrix), 10000)]
  }
  if(!gOE %in% rownames(countMatrix)){
    stop(paste(gOE, "not found or filtered out (expressed in <5% of cells)"))
  }
  oeMatrix <- countMatrix
  oeMatrix[gOE, ] <- oeMatrix[gOE, ] + 1  
  res <- scTenifoldNet::scTenifoldNet(
    X = countMatrix,      
    Y = oeMatrix,         
    qc = FALSE,             
    nc_nNet = 10,         
    nc_nCells = 200,        
    nc_nComp = 3,          
    td_K = 3,              
    nCores = nCores
  )
  message(paste0("Virtual overexpression completed for: ", gOE))
  return(res)
}

