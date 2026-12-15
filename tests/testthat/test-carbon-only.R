test_that("carbon-only community works through getPARAMS and foodwebode", {
  cc <- intro_comm
  cc$prop$general <- cc$prop$general["Carbon"]
  cc$prop$assimilation <- cc$prop$assimilation["Carbon"]

  p <- getPARAMS(cc, Conly = TRUE)
  expect_equal(names(p$yeqm), cc$prop$general$Carbon$ID)
})
