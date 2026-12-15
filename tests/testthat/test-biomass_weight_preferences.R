test_that("weighted preferences sum to 1 for consumers and 0 otherwise", {
  bw <- biomass_weight_preferences(intro_comm)
  rs <- rowSums(bw$imat)
  consumers <- rowSums(intro_comm$imat) > 0
  expect_equal(unname(rs[consumers]), rep(1, sum(consumers)))
  expect_equal(unname(rs[!consumers]), rep(0, sum(!consumers)))
})

test_that("weighting never creates or removes feeding links", {
  bw <- biomass_weight_preferences(intro_comm)
  expect_equal(bw$imat > 0, intro_comm$imat > 0)
})

test_that("equal raw preferences become proportional to prey biomass", {
  eq <- intro_comm
  eq$imat[eq$imat > 0] <- 1
  bw <- biomass_weight_preferences(eq)
  B <- eq$prop$general$Carbon$B
  for (i in which(rowSums(eq$imat) > 0)) {
    prey <- eq$imat[i, ] > 0
    expect_equal(unname(bw$imat[i, prey]), B[prey] / sum(B[prey]))
  }
})

test_that("only imat is changed", {
  bw <- biomass_weight_preferences(intro_comm)
  expect_equal(bw$prop, intro_comm$prop)
})
