test_that("whomineralizes returns a direct and an indirect row per node", {
  w <- suppressWarnings(whomineralizes(intro_comm))
  n <- nrow(intro_comm$imat)
  expect_equal(nrow(w), 2 * n)
  expect_equal(sum(w$Effect == "Direct"), n)
  expect_equal(sum(w$Effect == "Indirect"), n)
  expect_true(all(paste0("min_", names(intro_comm$prop$general)) %in% names(w)))
})

test_that("direct effects match comana", {
  w <- suppressWarnings(whomineralizes(intro_comm))
  direct <- w[w$Effect == "Direct", ]
  out <- comana(intro_comm)
  expect_equal(direct$consump, unname(out$consumption))
  expect_equal(direct$min_Nitrogen, unname(out$mineralization$Nitrogen))
})

test_that("selected limits the indirect effects to those nodes", {
  w <- whomineralizes(intro_comm, selected = c("Pred", "Prey1"))
  expect_setequal(w$ID[w$Effect == "Indirect"], c("Pred", "Prey1"))
  expect_error(whomineralizes(intro_comm, selected = "Nope"), "present")
})

test_that("indirect basal consumption matches a hand calculation", {
  basal <- TLcheddar(intro_comm$imat) == 1
  full <- comana(intro_comm)

  without <- removenodes(intro_comm, "Prey1")
  without$imat <- sweep(without$imat, 1, rowSums(without$imat), "/")
  without$imat[!is.finite(without$imat)] <- 0
  reduced <- comana(without)

  expected <- sum(full$fmat$Carbon[, basal]) -
    sum(full$fmat$Carbon["Prey1", basal]) -
    sum(reduced$fmat$Carbon[, TLcheddar(without$imat) == 1])

  w <- whomineralizes(intro_comm, selected = "Prey1")
  expect_equal(w$basal_C_consump[w$Effect == "Indirect"], expected)
})
