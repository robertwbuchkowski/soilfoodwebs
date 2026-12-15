#' A function to get the parameters for a food web model.
#'
#' @param usin The community you want to simulate.
#' @param DIETLIMITS The diet limits matrix for the stoichiometry correction (proportion of diet)?
#' @param diet_correct Boolean: Does the organism correct it's diet?
#' @param Conly Boolean: Is the model meant for carbon only?
#' @param densitydependence Which nodes have density dependence? NA default means none of them do. Should be a vector of 0 (no DD) and 1 (DD) for each node.
#' @param functionalresponse The type of functional response to be used in the model simulation. Either NA to signify a Type I functional response or a matrix of values of the handling time to use a Type II functional response.
#' @param externalinputs A matrix of parameters with the rows being the nodes in the food web and the columns being the chemical elements. NA means not inputs except the detritus input necessary to meet food web demand.
#' @param forcepositive A TRUE/FALSE parameter that determine if the system of equations zeros any negative pools at each time step. This can be helpful for simulations of complex systems.
#' @param zerosmallchange If NA there is no effect. If a value is given, any absolute change less than this is set ot zero. Useful for avoiding drift.
#' @param tracer Should a tracer for carbon be included in the model? If default NA, then there is no tracer. Otherwise, a data frame that has the number of rows to match the number of nodes in the food web and two columns. The first column contains the input proportions of carbon, while the second contains the biomass proportions of carbon.
#' @return A list with two elements:(1) a vector of equilibrium biomasses that can be modified and passed to the simulator, and (2) a vector of parameters to run the model away from equilibrium.
#' @details
#' A function to get the parameters of a food web model for simulation purposes. It does not correct stoichiometry, so the user must do this beforehand if they want.
#' For external inputs, Non-zero inputs should match the stoichiometry of non-detritus pools. Detritus inputs should meet demands of the food web if provided.
#' @examples
#' # Basic call.
#' ei = rbind(matrix(0, nrow = 4, ncol = 4), c(150.0,7.5,2.4,2.7), c(15.000,0.450,0.150,0.135))
#' getPARAMS(intro_comm, externalinputs = ei)
#' # Can also exclude external inputs and have the function calculate the minimum amount necessary.
#' @export
#'
getPARAMS <- function(usin,
                      DIETLIMITS = NA,
                      diet_correct = TRUE,
                      Conly = FALSE,
                      densitydependence = NA,
                      functionalresponse = NA,
                      externalinputs = NA,
                      forcepositive = FALSE,
                      zerosmallchange = NA,
                      tracer = NA){

  # Set the diet limits if they are not included
  if(any(is.na(DIETLIMITS))){
    DIETLIMITS = usin$imat
    DIETLIMITS[DIETLIMITS > 0] = 1
  }

  # Every node needs positive biomass, because the simulation is standardised by it:
  zeroB <- usin$prop$general$Carbon$ID[!(usin$prop$general$Carbon$B > 0)]
  if (length(zeroB) > 0) {
    stop("All nodes need positive biomass (B). Remove or fix these nodes: ",
         paste(zeroB, collapse = ", "))
  }

  # If the model has other nutrients, correct stoichiometry:
  if(!Conly){
    # If the model allows diet correction, start there:
    if(diet_correct){
      usin = suppressWarnings(correct_diet(usin, dietlimits = DIETLIMITS))
    }

    usin = correct_respiration(usin, output_limitation = F)
  }

  Nnodes = dim(usin$imat)[1] # Number of nodes
  Nelements = length(usin$prop$assimilation) # Number of elements

  # Check to make sure the density-dependence vector is the right length or make a single value a vector of the right length
  if(any(is.na(densitydependence))){
    densitydependence = rep(0, Nnodes)}

  stopifnot(length(densitydependence) == Nnodes)

  death = cbind(d = usin$prop$general$Carbon$d,
                dd = usin$prop$general$Carbon$d/usin$prop$general$Carbon$B,
                densitydependence = densitydependence)

  if(any(is.na(functionalresponse))){
    cij = Cijfcn(usin) # Get the consumption rate matrix for the base parameters (units 1/ (gC * time))
  }else{
    cij = Cijfcn(usin, h = functionalresponse)
  }

  if(any(is.na(functionalresponse))){
    hmat = usin$imat
    hmat[hmat > 0] = 0
  }else{
    hmat = functionalresponse
  }

  # Get the matrix of Q parameters (nodes in rows, elements in columns):
  Qmat = do.call(cbind, lapply(usin$prop$general, function(X) X$Q))

  # Get the matrix of p parameters:
  pmat = sapply(usin$prop$general, FUN = function(X){X$p})

  # Get assimilation parameters:
  assimilation = usin$prop$assimilation

  # Get detritus parameters:
  detplant = usin$prop$general$Carbon[, c("FecalRecycling","NecromassRecycling", "isDetritus", "isPlant")]

  # Immobilization parameters:
  canIMMmat = sapply(usin$prop$general, FUN = function(X){X$canIMM})

  # Save equilibrium fluxes:
  comana_output = comana(usin)

  # Get E parameters:
  biomass_exrete = do.call("cbind",comana_output$mineralization)

  biomass_exrete = biomass_exrete - (1-pmat)*sapply(Map(function(x,y) x*y, comana_output$fmat, usin$prop$assimilation), rowSums) # Remove the production efficiency mineralization to avoid double counting.

  # Confirm net change:
  if (abs(sum(detplant$FecalRecycling) - 1) > 1e-8) {
    stop("FecalRecycling must sum to 1 across nodes (currently ",
         signif(sum(detplant$FecalRecycling), 4), ").")
  }
  if (abs(sum(detplant$NecromassRecycling) - 1) > 1e-8) {
    stop("NecromassRecycling must sum to 1 across nodes (currently ",
         signif(sum(detplant$NecromassRecycling), 4), ").")
  }

  # Gains from consumption:
  net = pmat*sapply(Map(function(x,y) x*y, comana_output$fmat, usin$prop$assimilation), rowSums) -
    # Losses from predation:
    sapply(comana_output$fmat, colSums) -
    # Natural death:
    matrix(usin$prop$general$Carbon$d*usin$prop$general$Carbon$B, nrow = nrow(Qmat), ncol = ncol(Qmat))*sweep(Qmat, 1, Qmat[, 1], "/") -
    # Excretion:
    biomass_exrete +
    # Detritus recycling:

    matrix(detplant$FecalRecycling, nrow = nrow(Qmat), ncol = ncol(Qmat))* # A matrix to allocate the detritus recycling appropriately
    matrix(
      colSums(sapply(Map(function(x,y) x*y, comana_output$fmat, lapply(usin$prop$assimilation, function(X) 1 - X)), rowSums)), # A vector of unassimilated material (i.e., faeces)
      nrow = nrow(Qmat), ncol = ncol(Qmat),byrow = T) +

    matrix(detplant$NecromassRecycling, nrow = nrow(Qmat), ncol = ncol(Qmat))* # A matrix to allocate the detritus recycling appropriately
    matrix(
      colSums(matrix(usin$prop$general$Carbon$d*usin$prop$general$Carbon$B, nrow = nrow(Qmat), ncol = ncol(Qmat))*sweep(Qmat, 1, Qmat[, 1], "/")), # A vector of carcases
      nrow = nrow(Qmat), ncol = ncol(Qmat),byrow = T) # arrange in a matrix by row so that the elements are in the columns.

  net[abs(net) < 1.5e-8] = 0


  # Identify the basal resource pools:
  basalID = unname(which(TLcheddar(usin$imat) == 1))

  # If external inputs are NA, then calculate the minimum required.
  if(any(is.na(externalinputs))){
    externalinputs = matrix(0, nrow = Nnodes, ncol = Nelements)

    for (i in basalID) {
      min_col <- unname(which.min((net/Qmat)[i, ]))

      if(net[i,min_col] < 0){ # Only add inputs if the organism needs them: i.e., the net is negative!
        externalinputs[i, ] <- unname(-(net/Qmat)[i, min_col])*Qmat[i,]
      }
    }
  }

  # Check that inputs meet demand:
  if(any(externalinputs + net + 1.5e-8 < 0)){ # Included a small deviance based on base R tolerance
    print(externalinputs + net)
    stop("External inputs need to be greater than demand. This is probably an issue with one of the basal resource pools for one or more elements. See the net changes above and increase inputs so that they are larger. NOTE: Negative numbers mean net loss, so you don't need to worry about them!")
  }

  nodeloss = matrix(0, nrow = Nnodes, ncol = Nelements)

  nodeloss[basalID,] = (externalinputs[basalID,] + net[basalID,])/c(usin$prop$general$Carbon$B[basalID]*sweep(Qmat, 1, Qmat[, 1], "/")[basalID,])

  nodeloss[abs(nodeloss) < 1.5e-8] = 0

  biomass = usin$prop$general$Carbon$B

  names(biomass) = usin$prop$general$Carbon$ID

  Qmat_in = sweep(Qmat, 1, Qmat[, 1], "/")

  D_element_biomass = c((biomass*Qmat_in)[detplant$isDetritus == 1,-1])

  yeqm = c(biomass,D_element_biomass)

  det_ids <- usin$prop$general$Carbon$ID[detplant$isDetritus == 1]
  other_elements <- colnames(Qmat)[-1]

  det_names <- if (length(other_elements) > 0 && length(det_ids) > 0) {
    paste0(rep(det_ids, length(other_elements)), "_",
           rep(other_elements, each = length(det_ids)))
  } else {
    character(0)
  }

  names(yeqm) = c(usin$prop$general$Carbon$ID, det_names)

  ECarbon = usin$prop$general$Carbon$E + usin$prop$general$Carbon$Ehat

  # Get the names right:
  rownames(death) = usin$prop$general$Carbon$ID
  rownames(detplant) = usin$prop$general$Carbon$ID
  rownames(canIMMmat) = usin$prop$general$Carbon$ID
  rownames(pmat) = usin$prop$general$Carbon$ID
  rownames(Qmat_in) = usin$prop$general$Carbon$ID
  names(ECarbon) = usin$prop$general$Carbon$ID

  rownames(nodeloss) = rownames(externalinputs) = usin$prop$general$Carbon$ID

  colnames(externalinputs) = colnames(nodeloss) = colnames(Qmat)

  if(!any(is.na(tracer))){

    if(length(biomass) != dim(tracer)[1]) stop("Tracer data frame needs to have the same number of rows as the community.")

    if(dim(tracer)[2] != 2) stop("Tracer data frame needs to have two columns.")

    eqm_proportions = tracer[,2]

    tracer = tracer[,1]*externalinputs[,1]

    if(any((externalinputs[,1] == 0) != (tracer ==0))) warning("Tracer is coded as zero input for inputs that are positive.")

    names(tracer) = usin$prop$general$Carbon$ID

    eqm_tracer = eqm_proportions*biomass

    names(eqm_tracer) = paste0(usin$prop$general$Carbon$ID, "_tracer")

    yeqm = c(yeqm, eqm_tracer)
  }

  return(list(yeqm = yeqm/yeqm,
              parameters =
                list(cij = cij,
                     h = hmat,
                     death = death,
                     Qmat = Qmat_in,
                     pmat = pmat,
                     assimilation = assimilation,
                     detplant = detplant,
                     canIMMmat = canIMMmat,
                     ECarbon = ECarbon,
                     externalinputs = externalinputs,
                     nodeloss = nodeloss,
                     forcepositive = ifelse(forcepositive, 1,0),
                     zerosmallchange = zerosmallchange,
                     tracer = tracer,
                     eqmStandard = yeqm)))

}
