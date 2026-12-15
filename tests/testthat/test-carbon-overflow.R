test_that("correct_respiration and correct_assimilation agree on limitation", {
  r <- correct_respiration(intro_comm, output_limitation = TRUE)
  a <- correct_assimilation(intro_comm, output_limitation = TRUE)

  # Both use the same shared solver, so they must find the same limiting elements:
  expect_equal(r[[2]], a[[2]])
})

test_that("corrected communities have no forbidden immobilization", {
  for (fn in list(correct_respiration, correct_assimilation)) {
    out <- fn(intro_comm)
    min_mat <- do.call("rbind", comana(out)$mineralization)
    no_imm <- do.call("rbind", lapply(out$prop$general, function(x) 1 - x$canIMM))
    expect_true(all(min_mat * no_imm > -1e-8))
  }
})

test_that("correct_respiration only changes Ehat", {
  out <- correct_respiration(intro_comm)
  expect_equal(out$imat, intro_comm$imat)
  expect_equal(out$prop$assimilation, intro_comm$prop$assimilation)
})

test_that("cannibalism reduction reports the real change for cannibals only", {
  can <- intro_comm
  can$imat["Pred", "Pred"] <- 0.5
  can$imat <- sweep(can$imat, 1, rowSums(can$imat), "/")
  can$imat[!is.finite(can$imat)] <- 0

  expect_error(correct_respiration(can), "cannibalism")

  out <- suppressWarnings(correct_respiration(can, cannibalism_reduction = TRUE))
  expect_named(out$cannibalism_ratio, "Pred")
  expect_true(out$cannibalism_ratio < 1)
  expect_true(out$redrate < 1)
})
