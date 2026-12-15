#' A function to reduce growth by increasing respiration.
#'
#' Nodes limited by an element other than carbon get rid of their excess carbon
#' by respiring it. The extra respiration is stored as the overflow respiration
#' term \code{Ehat} for carbon. The limiting element for each node can be
#' returned as well.
#'
#' @param usin The input community.
#' @param output_limitation Should the nutrient limitation be included in the output as a second object?
#' @param cannibalism_reduction Should the code be able to reduce cannibalism if no solution is found? If TRUE, the output is a list of the community, the nutrient limitation, the reduction factor applied to cannibalism (\code{redrate}), and the resulting change in each cannibal's diet share (\code{cannibalism_ratio}).
#' @param biomass_weight_preference Should the preference matrix be weighted by biomass inside this function? Default, False, assumes that you have already done this with the function biomass_weight_preferences or don't want to weight by biomass.
#' @return The modified community with a higher respiration rate.
#' @seealso \code{\link{correct_assimilation}} which removes the same excess carbon by reducing assimilation instead.
#' @examples
#' correct_respiration(intro_comm)
#' @export
correct_respiration <- function(usin,
                                output_limitation = FALSE,
                                cannibalism_reduction = FALSE,
                                biomass_weight_preference = FALSE) {

  solved <- .solve_overflow_carbon(usin,
                                   cannibalism_reduction = cannibalism_reduction,
                                   biomass_weight_preference = biomass_weight_preference)
  usin <- solved$usin

  # ---- Specific to respiration: overflow carbon is respired (Ehat) ----
  Ehat <- usin$prop$general$Carbon$Ehat
  if (is.null(Ehat)) {
    Ehat <- rep(0, nrow(usin$imat))
    warning("Adding Ehat to the community.")
  }

  Ehat[solved$species] <- solved$overflow
  usin$prop$general$Carbon$Ehat <- Ehat

  .correction_output(usin, solved,
                     output_limitation = output_limitation,
                     cannibalism_reduction = cannibalism_reduction)
}
