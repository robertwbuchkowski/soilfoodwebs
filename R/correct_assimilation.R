#' A function to reduce growth by reducing assimilation.
#'
#' Nodes limited by an element other than carbon get rid of their excess carbon
#' by assimilating less of it, so the excess goes to faeces instead of being
#' respired. The carbon assimilation efficiencies of the limited nodes are
#' scaled down. The limiting element for each node can be returned as well.
#'
#' @param usin The input community.
#' @param output_limitation Should the nutrient limitation be included in the output as a second object?
#' @param cannibalism_reduction Should the code be able to reduce cannibalism if no solution is found? If TRUE, the output is a list of the community, the nutrient limitation, the reduction factor applied to cannibalism (\code{redrate}), and the resulting change in each cannibal's diet share (\code{cannibalism_ratio}).
#' @param biomass_weight_preference Should the preference matrix be weighted by biomass inside this function? Default, False, assumes that you have already done this with the function biomass_weight_preferences or don't want to weight by biomass.
#' @return The modified community with a lower carbon assimilation efficiency when necessary.
#' @seealso \code{\link{correct_respiration}} which removes the same excess carbon by respiring it instead.
#' @examples
#' correct_assimilation(intro_comm)
#' @export
correct_assimilation <- function(usin,
                                 output_limitation = FALSE,
                                 cannibalism_reduction = FALSE,
                                 biomass_weight_preference = FALSE) {

  solved <- .solve_overflow_carbon(usin,
                                   cannibalism_reduction = cannibalism_reduction,
                                   biomass_weight_preference = biomass_weight_preference)
  usin <- solved$usin

  # ---- Specific to assimilation: overflow carbon goes to faeces ----
  carbon <- usin$prop$general$Carbon
  Nnodes <- nrow(usin$imat)

  # Feeding rates implied by the solved consumption rates:
  consumout <- usin$imat * solved$consumption

  # Scaling of carbon assimilation that balances each node's carbon budget:
  scale_needed <- (carbon$d * carbon$B + carbon$E * carbon$B + carbon$Ehat * carbon$B +
                     colSums(consumout)) /
    (carbon$p * rowSums(usin$prop$assimilation$Carbon * consumout))
  scale_needed[!is.finite(scale_needed)] <- 1

  assimhat <- rep(1, Nnodes)
  assimhat[solved$species] <- scale_needed[solved$species]

  if (any(assimhat < 0)) {
    stop("Error in correct_assimilation. Producing negative assimilation rates.")
  }

  usin$prop$assimilation$Carbon <- assimhat * usin$prop$assimilation$Carbon
  usin$prop$assimilation$Carbon[usin$imat == 0] <- 1 # Reset non-links to one

  .correction_output(usin, solved,
                     output_limitation = output_limitation,
                     cannibalism_reduction = cannibalism_reduction)
}
