test_that("getPARAMS returns standardised state variables", {
  p <- getPARAMS(intro_comm)
  expect_named(p, c("yeqm", "parameters"))
  expect_true(all(p$yeqm == 1))
  expect_equal(names(p$yeqm), names(p$parameters$eqmStandard))
  expect_equal(names(p$yeqm)[1:6], rownames(intro_comm$imat))
  expect_equal(names(p$yeqm)[7:9], paste0("Detritus_", c("Nitrogen", "Phosphorus", "Calcium")))
})

test_that("the simulation starts at equilibrium for each model option", {
  h <- intro_comm$imat
  h[h > 0] <- 0.01
  ei <- rbind(matrix(0, nrow = 4, ncol = 4), c(150.0, 7.5, 2.4, 2.7), c(15.000, 0.450, 0.150, 0.135))

  option_sets <- list(
    default            = getPARAMS(intro_comm),
    density_dependence = getPARAMS(intro_comm, densitydependence = c(1, 0, 0, 0, 0, 0)),
    type_II            = getPARAMS(intro_comm, functionalresponse = h),
    external_inputs    = getPARAMS(intro_comm, externalinputs = ei),
    second_community   = getPARAMS(intro_comm2)
  )
  for (nm in names(option_sets)) {
    p <- option_sets[[nm]]
    dy <- foodwebode(1, p$yeqm, p$parameters)[[1]]
    expect_true(all(abs(dy) < 1e-8), label = nm)
  }
})

test_that("getPARAMS validates its inputs", {
  expect_error(getPARAMS(intro_comm, densitydependence = c(1, 0)))

  ei <- rbind(matrix(0, nrow = 4, ncol = 4), c(150.0, 7.5, 2.4, 2.7), c(15.000, 0.450, 0.150, 0.135))
  expect_error(utils::capture.output(getPARAMS(intro_comm, externalinputs = ei * 0.01)),
               "greater than demand")

  c2 <- intro_comm
  c2$prop$general$Carbon$NecromassRecycling[c2$prop$general$Carbon$isDetritus == 1] <- 2
  expect_error(getPARAMS(c2), "NecromassRecycling")
})

test_that("a node with zero biomass gives an informative error", {
  c4 <- intro_comm
  c4$prop$general$Carbon$B[1] <- 0
  expect_error(getPARAMS(c4), "biomass")
})

test_that("a tracer adds one state variable per node", {
  tr <- data.frame(input = c(0, 0, 0, 0, 1, 1), biomass = rep(0.5, 6))
  p <- getPARAMS(intro_comm, tracer = tr)
  expect_equal(tail(names(p$yeqm), 6), paste0(rownames(intro_comm$imat), "_tracer"))
  expect_length(foodwebode(1, p$yeqm, p$parameters)[[1]], length(p$yeqm))
  expect_error(getPARAMS(intro_comm, tracer = tr[1:3, ]), "same number of rows")
})

test_that("carbon-only community simulates at equilibrium", {
  p <- getPARAMS(carbon_only_comm(), Conly = TRUE)
  expect_equal(names(p$yeqm), rownames(intro_comm$imat))
  dy <- foodwebode(1, p$yeqm, p$parameters)[[1]]
  expect_length(dy, length(p$yeqm))
  expect_true(all(abs(dy) < 1e-8))
})
