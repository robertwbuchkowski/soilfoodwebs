# Shared helpers for the multnutFW tests. testthat loads helper-*.R files
# automatically before running the tests.

# intro_comm reduced to carbon only:
carbon_only_comm <- function() {
  cc <- intro_comm
  cc$prop$general <- cc$prop$general["Carbon"]
  cc$prop$assimilation <- cc$prop$assimilation["Carbon"]
  cc
}

# intro_comm with nodes in a scrambled order (imat, properties and
# assimilation matrices all reordered consistently):
shuffled_comm <- function(order = c(5, 3, 1, 6, 2, 4)) {
  sh <- intro_comm
  sh$imat <- sh$imat[order, order]
  for (i in seq_along(sh$prop$general)) sh$prop$general[[i]] <- sh$prop$general[[i]][order, ]
  for (i in seq_along(sh$prop$assimilation)) sh$prop$assimilation[[i]] <- sh$prop$assimilation[[i]][order, order]
  sh
}

# Flux balance used by node_flux_view(): for every non-basal node and element,
# intake = faeces + mineralization + predation losses + death.
flux_imbalance <- function(usin) {
  out <- comana(usin)
  consump   <- sapply(out$fmat, rowSums)
  faeces    <- sapply(Map(function(f, a) rowSums(f * (1 - a)), out$fmat, usin$prop$assimilation), identity)
  predation <- sapply(out$fmat, colSums)
  minzn     <- do.call(cbind, out$mineralization)
  ratio     <- sapply(usin$prop$general, function(x) x$Q / usin$prop$general$Carbon$Q)
  death     <- usin$prop$general$Carbon$d * usin$prop$general$Carbon$B * ratio
  net <- faeces + minzn + predation + death - consump
  net[TLcheddar(usin$imat) > 1, , drop = FALSE]
}
