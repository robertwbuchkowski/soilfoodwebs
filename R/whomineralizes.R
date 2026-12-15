#' Direct and indirect contributions to mineralizations
#'
#' @param usin The community in which we want to calculate mineralization rates.
#' @param selected A vector of names for which you want to calculate the direct and indirect effects. Default NULL means all of them. Useful for excluding nodes whose removal breaks the community (i.e., basal nodes)
#' @return A table of node effects on mineralization rates.
#' @details
#' The results are labeled as follows with direct contributions calculated from the full food web and indirect contributions calculated from the food web without that node. Indirect contributions do not include the direct contribution (i.e., it is subtracted).
#'
#'\describe{
#'   \item{Direct}{The direct contribution to mineralization.}
#'   \item{Indirect}{The indirect contribution to mineralization when the species is removed at equilibrium.}
#' }
#' The indirect contributions are calculated as the total mineralization of the community with the trophic species minus the trophic species direct mineralization minus the total mineralization without the trophic species all divided by the total mineralizaiton with the trophic species.
#'
#' @examples
#' # Basic example for the introductory community:
#' whomineralizes(intro_comm) # For all nodes
#' whomineralizes(intro_comm, selected = c("Pred", "Prey1")) # For certain nodes only
#' @export
whomineralizes <- function(usin,
                           selected = NULL){
  Nnodes = dim(usin$imat)[1] # Get the number of nodes
  Nnames = usin$prop$general$Carbon$ID # Get the names

  # Select only the chosen nodes:
  if(!is.null(selected)){
    if(!all(selected %in% Nnames)) stop("All selected nodes must be present in the community.")
    Nnames = selected
  }

  res1 = comana(usin) # Calculate fluxes

  # Produce a table of the direct effects:
  mindf = as.data.frame(res1$mineralization)
  colnames(mindf) = paste0("min_",colnames(mindf))


  output_direct = cbind(data.frame(ID = colnames(usin$imat),
                                   consump = res1$consumption,
                                   basal_C_consump = rowSums(res1$fmat$Carbon[,TLcheddar(usin$imat) == 1, drop = FALSE])),
                        mindf)

  rownames(output_direct) = NULL

  output_indirect_static = vector("list", length = length(Nnames))
  names(output_indirect_static) = Nnames

  # Calculate the indirect effects:
  for(rmnode in Nnames){

    # Start with static indirect effect:
    usinmod = removenodes(usin, rmnode) # Remove a node

    # Rescale preferences to 1:
    usinmod$imat = sweep(usinmod$imat, 1, rowSums(usinmod$imat), FUN = "/")
    usinmod$imat[!is.finite(usinmod$imat)] = 0 # Replace non-finite values with 0 because total consumption was zero in this case

    # Calculate the new fluxes:
    res2 = comana(usinmod)

    # Calculate indirect effect on each element:
    mindf_mod = as.data.frame(res2$mineralization)
    colnames(mindf_mod) = paste0("min_",colnames(mindf_mod))

    indirect_static_min = colSums(mindf) - # Flux with the node
      mindf[rmnode,] - # Direct effect of the node
      colSums(mindf_mod) # Flux without the node

    rownames(indirect_static_min) = NULL

    output_indirect_static[[rmnode]] = cbind(
      data.frame(basal_C_consump = sum(res1$fmat$Carbon[,TLcheddar(usin$imat) == 1]) - # Flux with the node
                   sum(res1$fmat$Carbon[rmnode,TLcheddar(usin$imat) == 1]) - # Direct effect of the node
                   sum(res2$fmat$Carbon[,TLcheddar(usinmod$imat) == 1]) # Flux without the node
      ),
      indirect_static_min
    )
  }

  # Clean up data for export:
  output_direct$Effect = "Direct"

  output_indirect_static = do.call("rbind",output_indirect_static)

  output_indirect_static$ID = rownames(output_indirect_static)

  output_indirect_static$consump = NA

  output_indirect_static$Effect = "Indirect"

  rownames(output_indirect_static) = NULL

  output = rbind(output_direct, output_indirect_static)

  return(output)
}
