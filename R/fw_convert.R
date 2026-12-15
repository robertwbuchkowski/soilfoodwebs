#' A function to identify if the community is in the old format
#'
#' @param usin A community
#' @return TRUE if it is in the old format and FALSE if it is in the new format.
#' @export

fw_old_format <- function(usin){

  is.data.frame(usin$prop) &
    length(names(usin$prop)) != 2

}


#' A function to convert a food web community from the old format to the new format and from the new format to the old format.
#'
#' @param usin A community
#' @return The community in the other format
#' @export

fw_convert <- function(usin){

  # Determine the format of the input community.
  inputold <- fw_old_format(usin)

  if(inputold){

    # CARBON
    nCarbon = usin$prop[, c("ID", "d", "B", "p", "isDetritus", "isPlant")]

    nCarbon[,"FecalRecycling"] = usin$prop[, "DetritusRecycling"]
    nCarbon[,"NecromassRecycling"] = usin$prop[, "DetritusRecycling"]
    warning("Assuming that feces and necromass both go wherever the old model term DetritusRecycling sends materials.")

    nCarbon[,"E"] = 0
    nCarbon[,"Ehat"] = 0
    warning("New model output uses production efficiency not metabolic rate. Use p_to_E() function to switch.")

    nCarbon[,"Q"] = 0.5
    warning("Conversion assumes that percent carbon in the biomass is 50%. Input C:N ratio is maintained.")

    nCarbon[,"canIMM"] = 0

    nCarbon = nCarbon[,c("ID", "E", "Q", "canIMM", "d", "B", "isDetritus", "isPlant", "FecalRecycling", "NecromassRecycling", "p", "Ehat")]

    # NITROGEN
    nNitrogen = usin$prop[, c("ID", "canIMM")]

    nNitrogen[, "Emin"] = 0
    warning("Assuming that minimum nitrogen mineralizaiton is zero.")

    nNitrogen[, "p"] = 1
    warning("Assuming that nitrogen production efficiency is 1.")

    nNitrogen[, "Q"] = nCarbon[,"Q"]/usin$prop[,"CN"]

    nNitrogen = nNitrogen[, c("ID", "Q", "canIMM", "p", "Emin")]

    ngeneral = list(Carbon = nCarbon, Nitrogen = nNitrogen)

    # Assimilation efficiencies:
    warning("Assuming all assimilation efficiencies for carbon are the same, and all nitrogen assimilation efficiencies are 1.")

    nassimilation = list(
      Carbon = usin$imat,
      Nitrogen = usin$imat
    )

    for(r in 1:nrow(usin$imat)){
      nassimilation$Carbon[r,nassimilation$Carbon[r,] > 0] = usin$prop[r,"a"]
    }

    nassimilation$Nitrogen[nassimilation$Nitrogen > 0] = 1

    usinnew = list(
      imat = usin$imat,
      prop = list(
        general = ngeneral,
        assimilation = nassimilation
      )
    )

    usinnew = biomass_weight_preferences(usinnew)
    warning("Default behaviour was biomass_weight_preferneces() so this is applied here.")


  }else{

    warning("Conversion assumes that feeding preferences have NOT been biomass weighted.")

    if(!all(names(usin$prop$general) %in% c("Carbon", "Nitrogen"))){
      warning("Dropping all elements except Carbon and Nitrogen from the model to convert to old format.")
    }

    # Switch to p model for conversion:
    usin = E_to_p(usin)

    nprop = usin$prop$general$Carbon[,c("ID","p","d", "B", "isDetritus", "isPlant")]

    #Combine for DetritusRecycling
    nprop[,"DetritusRecycling"] = rowMeans(usin$prop$general$Carbon[,c("FecalRecycling","NecromassRecycling")])

    # canIMM is for Nitrogen in the old format
    nprop[,"canIMM"] = usin$prop$general$Nitrogen[,"canIMM"]

    # Calculate CN ratio
    nprop[,"CN"] = usin$prop$general$Carbon[,"Q"]/usin$prop$general$Nitrogen[,"Q"]

    # Calculate assimilation efficiency
    warning("Assimilaiton efficiency is calculated as the weighted average of the feeding calculated for the flux.")

    newflux = comana(usin, biomass_weight_preference = TRUE)$fmat$Carbon

    nprop[,"a"] = rowSums(usin$prop$assimilation$Carbon*newflux)/rowSums(newflux)

    nprop[,"a"] = ifelse(is.finite(nprop[,"a"]), nprop[,"a"], 1)

    #Compile in the right order

    nprop = nprop[,c("ID", "B", "CN", "d", "a", "p", "isDetritus", "DetritusRecycling", "isPlant", "canIMM")]

    usinnew = list(imat = usin$imat,
                   prop = nprop)

  }

  return(usinnew)

}
