test_that("comana returns fluxes for every element", {
  out <- comana(intro_comm)
  elements <- names(intro_comm$prop$general)

  expect_named(out, c("fmat", "consumption", "AIJ", "mineralization"))
  expect_named(out$fmat, elements)
  expect_named(out$mineralization, elements)
  expect_named(out$consumption, rownames(intro_comm$imat))
  for (el in elements) {
    expect_equal(dim(out$fmat[[el]]), dim(intro_comm$imat))
  }
})

test_that("consumers balance their carbon budget", {
  out <- comana(intro_comm)
  C <- intro_comm$prop$general$Carbon
  consumers <- rowSums(intro_comm$imat) > 0

  gains  <- C$p * rowSums(intro_comm$prop$assimilation$Carbon * out$fmat$Carbon)
  losses <- C$d * C$B + C$E * C$B + C$Ehat * C$B + colSums(out$fmat$Carbon)

  expect_equal(gains[consumers], losses[consumers], tolerance = 1e-10)
})

test_that("every element balances for non-basal nodes", {
  expect_true(all(abs(flux_imbalance(intro_comm)) < 1e-8))
  expect_true(all(abs(flux_imbalance(intro_comm2)) < 1e-8))
})

test_that("element fluxes follow prey stoichiometry", {
  out <- comana(intro_comm)
  QC <- intro_comm$prop$general$Carbon$Q
  for (el in names(intro_comm$prop$general)[-1]) {
    QX <- intro_comm$prop$general[[el]]$Q
    expected <- sweep(out$fmat$Carbon, 2, QX / QC, "*")
    expect_equal(out$fmat[[el]], expected, tolerance = 1e-12)
  }
})

test_that("unnormalised preferences are rescaled with a warning", {
  c2 <- intro_comm
  c2$imat <- c2$imat * 3
  expect_warning(out <- comana(c2), "rescaled")
  expect_equal(out$consumption, comana(intro_comm)$consumption)
})

test_that("biomass_weight_preference argument matches the standalone function", {
  expect_equal(comana(intro_comm, biomass_weight_preference = TRUE),
               comana(biomass_weight_preferences(intro_comm)))
})

test_that("a singular food web gives an informative error", {
  z <- intro_comm
  z$prop$general$Carbon$p[] <- 0
  expect_error(comana(z), "singular")
})

test_that("node order does not change the results", {
  a <- comana(intro_comm)$consumption
  b <- comana(shuffled_comm())$consumption
  expect_equal(b[names(a)], a)
})
