test_that("corrected diets are proportions over the original prey", {
  d <- suppressWarnings(correct_diet(intro_comm))
  consumers <- rowSums(intro_comm$imat) > 0

  expect_equal(unname(rowSums(d$imat)[consumers]), rep(1, sum(consumers)))
  expect_true(all(d$imat >= 0))
  # No new prey are added:
  expect_true(all(d$imat[intro_comm$imat == 0] == 0))
})

test_that("diet correction respects diet limits", {
  dl <- intro_comm$imat
  dl[dl > 0] <- 0.6
  d <- suppressWarnings(correct_diet(intro_comm, dietlimits = dl))
  multi_prey <- rowSums(intro_comm$imat > 0) > 1
  expect_true(all(d$imat[multi_prey, ] <= 0.6 + 1e-8))
})

test_that("diet limits must match imat and be proportions", {
  expect_error(correct_diet(intro_comm, dietlimits = matrix(1, 2, 2)), "dimensions")
  dl <- intro_comm$imat
  dl[] <- 2
  expect_error(correct_diet(intro_comm, dietlimits = dl), "between 0 and 1")
})

test_that("only the diet changes", {
  d <- suppressWarnings(correct_diet(intro_comm))
  expect_equal(d$prop, intro_comm$prop)
})

test_that("diet correction is stable when applied twice", {
  d1 <- suppressWarnings(correct_diet(intro_comm))
  d2 <- suppressWarnings(correct_diet(d1))
  expect_equal(d2$imat, d1$imat, tolerance = 1e-6)
})
