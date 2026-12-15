#' Solve for the overflow carbon needed to balance nutrient limitation
#'
#' Internal engine shared by \code{\link{correct_respiration}} and
#' \code{\link{correct_assimilation}}. It finds, for every node that is limited
#' by an element other than carbon (negative mineralization of an element it
#' cannot immobilize), how much excess carbon must be removed so that the node
#' is in balance for its most limiting element. It solves for new consumption
#' rates at the same time, because removing carbon usually means more food must
#' be eaten.
#'
#' If no positive solution exists and \code{cannibalism_reduction = TRUE},
#' cannibalism (the diagonal of \code{imat}) is reduced in 1\% steps from the
#' original value until a solution is found.
#'
#' The two public functions differ only in where the overflow carbon goes:
#' \code{correct_respiration} adds it to respiration (\code{Ehat}), and
#' \code{correct_assimilation} reduces carbon assimilation efficiency instead.
#'
#' @param usin The input community.
#' @param cannibalism_reduction Logical. Allow cannibalism to be reduced if no
#'   solution is found?
#' @param biomass_weight_preference Logical. Weight preferences by biomass first?
#' @return A list with:
#'   \describe{
#'     \item{usin}{The community, with \code{imat} modified if cannibalism was reduced.}
#'     \item{imat_orig}{The feeding matrix before any cannibalism reduction.}
#'     \item{species}{Indices of the nodes that needed correction.}
#'     \item{consumption}{Solved consumption rates for every node.}
#'     \item{overflow}{Solved overflow carbon rate (per unit biomass) for each node in \code{species}.}
#'     \item{nutlim}{The limiting element for each node ("Carbon" if none).}
#'     \item{redrate}{The cannibalism reduction factor that was used (1 = none).}
#'   }
#' @keywords internal
#' @noRd
.solve_overflow_carbon <- function(usin,
                                   cannibalism_reduction = FALSE,
                                   biomass_weight_preference = FALSE) {

  # Weight preferences if needed:
  if (biomass_weight_preference) {
    usin <- biomass_weight_preferences(usin)
  }

  Nnodes <- nrow(usin$imat)

  # Limiting element for each node:
  nutlim <- rep(NA_character_, Nnodes)

  # Keep the original feeding matrix so each cannibalism reduction starts fresh:
  imat_orig <- usin$imat

  for (redrate in rev(seq(0.1, 1, 0.01))) {

    if (redrate == 0.99 && !cannibalism_reduction) {
      stop("Correction was unsuccessful. This is likely because cannibalism is ",
           "too large in one of the populations, thus making increased carbon ",
           "loss impossible to maintain. You can allow the function to reduce ",
           "cannibalism to find a solution in the options.")
    }

    if (redrate == 0.99) {
      warning("No solution found with current community. Rates of cannibalism ",
              "are being reduced to make the system solvable.")
    }

    # Reduce cannibalism relative to the ORIGINAL matrix, then renormalize rows:
    usin$imat <- imat_orig
    diag(usin$imat) <- diag(imat_orig) * redrate
    usin$imat <- sweep(usin$imat, 1, rowSums(usin$imat), FUN = "/")
    usin$imat[!is.finite(usin$imat)] <- 0 # Rows with no prey

    imat   <- usin$imat
    prop   <- usin$prop$general
    assim  <- usin$prop$assimilation

    # Fluxes for the current feeding matrix (computed once per pass):
    comana_output <- comana(usin)
    Fij <- comana_output$fmat$Carbon
    AIJ <- comana_output$AIJ

    # Nodes that need correction: negative mineralization of an element they
    # cannot immobilize (canIMM == 1 multiplies the negative value by zero).
    species <- unname(which(apply(
      do.call("rbind", comana_output$mineralization) *
        do.call("rbind", lapply(prop, function(x) 1 - x$canIMM)),
      2, function(x) any(x < 0))))

    # ---- Base carbon balance matrix (same as in comana) ----
    temp_mat <- -1 * t(imat)
    temp_mat[!is.finite(temp_mat)] <- 0

    assimpref <- rowSums(assim$Carbon * imat)
    assimpref[assimpref == 0] <- 1 # Needed for a solution when a node has no prey

    diag(temp_mat) <- prop$Carbon$p * assimpref + diag(temp_mat)

    # ---- Extra rows/columns for the overflow carbon of each limited node ----
    n_sp <- length(species)
    overflow_cols <- matrix(0, nrow = Nnodes, ncol = n_sp)
    overflow_diag <- diag(c(prop$Carbon$B[species]), nrow = n_sp, ncol = n_sp)
    limit_rows    <- matrix(0, nrow = Nnodes, ncol = Nnodes)

    for (k in seq_along(species)) {
      sp <- species[k]

      Ek <- lapply(AIJ, function(x) {
        prop$Carbon$E[sp] * prop$Carbon$B[sp] + sum(x[sp, ] * Fij[sp, ])
      })

      limiting <- which.min(Ek)
      nutlim[sp] <- names(AIJ)[limiting]

      limit_rows[sp, sp]     <- sum(AIJ[[limiting]][sp, ] * imat[sp, ])
      overflow_cols[sp, k]   <- -prop$Carbon$B[sp]
    }

    A_hat <- rbind(temp_mat, limit_rows[species, , drop = FALSE])
    A_hat <- cbind(A_hat, rbind(overflow_cols, overflow_diag))

    bvec <- c(prop$Carbon$d * prop$Carbon$B +
                prop$Carbon$E * prop$Carbon$B +
                prop$Carbon$Ehat * prop$Carbon$B,
              -prop$Carbon$E[species] * prop$Carbon$B[species])

    # Check for singularity BEFORE solving so the user gets a useful message:
    if (rcond(A_hat) < .Machine$double.eps) {
      stop("The food web matrix is singular, so consumption rates are not uniquely ",
           "determined. Check for nodes that are not connected to a basal resource ",
           "or have zero production efficiency (p).")
    }

    solution <- base::solve(A_hat, bvec)

    if (all(solution > 0 | abs(solution) < sqrt(.Machine$double.eps))) {
      break
    }
  }

  if (!all(solution > 0 | abs(solution) < sqrt(.Machine$double.eps))) {
    stop("Solution not found. Reducing cannibalism to zero was not enough to solve the system.")
  }

  rc <- rcond(A_hat)
  if (rc < 1e-8) {
    warning("The food web matrix is nearly singular (rcond = ", signif(rc, 3),
            "). Consumption rates may be very sensitive to small parameter changes.")
  }

  nutlim[is.na(nutlim)] <- "Carbon"

  list(usin        = usin,
       imat_orig   = imat_orig,
       species     = species,
       consumption = solution[seq_len(Nnodes)],
       overflow    = solution[Nnodes + seq_len(n_sp)],
       nutlim      = nutlim,
       redrate     = redrate)
}


#' Build the return value shared by the correct_* functions
#'
#' @param usin The corrected community.
#' @param solved The list returned by \code{.solve_overflow_carbon()}.
#' @param output_limitation Logical. Return the limiting nutrients as well?
#' @param cannibalism_reduction Logical. Return the cannibalism reduction as well?
#' @return The community alone, or a list with the community, the limitation
#'   table and (if \code{cannibalism_reduction}) the cannibalism reduction.
#' @keywords internal
#' @noRd
.correction_output <- function(usin, solved,
                               output_limitation = FALSE,
                               cannibalism_reduction = FALSE) {

  limitation <- data.frame(ID = colnames(usin$imat),
                           Limiting_nutrient = solved$nutlim)

  if (cannibalism_reduction) {
    # Actual change in cannibalism share (after row renormalization), only for
    # nodes that were cannibalistic to begin with:
    cannibal <- diag(solved$imat_orig) > 0
    cannibalism_ratio <- diag(usin$imat)[cannibal] / diag(solved$imat_orig)[cannibal]

    return(list(usin, limitation,
                redrate = solved$redrate,
                cannibalism_ratio = cannibalism_ratio))
  }

  if (output_limitation) {
    return(list(usin, limitation))
  }

  usin
}
