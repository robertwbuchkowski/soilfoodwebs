test_that("fw_old_format tells the two formats apart", {
  expect_false(fw_old_format(intro_comm))
  old <- suppressWarnings(fw_convert(intro_comm))
  expect_true(fw_old_format(old))
})

test_that("converting to the old format keeps node properties", {
  old <- suppressWarnings(fw_convert(intro_comm))
  C <- intro_comm$prop$general$Carbon
  N <- intro_comm$prop$general$Nitrogen

  expect_equal(old$prop$ID, C$ID)
  expect_equal(old$prop$B, C$B)
  expect_equal(old$prop$CN, C$Q / N$Q)
  expect_equal(old$imat, intro_comm$imat)
})

test_that("old-format assimilation efficiencies are proportions", {
  old <- suppressWarnings(fw_convert(intro_comm))
  expect_true(all(old$prop$a >= 0 & old$prop$a <= 1))
})

test_that("a round trip keeps the nodes, biomass and C:N ratio", {
  back <- suppressWarnings(fw_convert(suppressWarnings(fw_convert(intro_comm))))
  expect_false(fw_old_format(back))
  expect_named(back$prop$general, c("Carbon", "Nitrogen"))
  expect_equal(back$prop$general$Carbon$ID, intro_comm$prop$general$Carbon$ID)
  expect_equal(back$prop$general$Carbon$B, intro_comm$prop$general$Carbon$B)
  expect_equal(back$prop$general$Carbon$Q / back$prop$general$Nitrogen$Q,
               intro_comm$prop$general$Carbon$Q / intro_comm$prop$general$Nitrogen$Q)
})
