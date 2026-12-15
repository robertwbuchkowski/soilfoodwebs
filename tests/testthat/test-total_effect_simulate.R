test_that("total_effect_simulate returns the three tables", {
  p <- getPARAMS(intro_comm)
  te <- total_effect_simulate(p, IDS = c("Pred", "Prey1"), SIM_TIME = 3, perturbation_factor = 0.5)
  elements <- names(intro_comm$prop$general)

  expect_named(te, c("output_direct", "output_total", "output_baseline"))
  expect_equal(nrow(te$output_total), 2 * 3)
  expect_true(all(c("time", elements, "Node") %in% names(te$output_total)))
  expect_true(all(c("time", elements, "Node") %in% names(te$output_direct)))
  expect_equal(te$output_baseline$Node, c("Pred", "Prey1"))
})

test_that("no perturbation gives no total effect", {
  p <- getPARAMS(intro_comm)
  te <- total_effect_simulate(p, IDS = "Pred", SIM_TIME = 3, perturbation_factor = 1)
  elements <- names(intro_comm$prop$general)
  expect_true(all(abs(as.matrix(te$output_total[, elements])) < 1e-8))
})

test_that("the baseline direct effect matches comana's mineralization", {
  p <- getPARAMS(intro_comm)
  te <- total_effect_simulate(p, IDS = "Prey2", SIM_TIME = 2, perturbation_factor = 1)
  # Carbon direct effect at equilibrium is that node's carbon mineralization:
  expect_equal(te$output_baseline$Carbon,
               unname(comana(correct_respiration(suppressWarnings(correct_diet(intro_comm))))$mineralization$Carbon["Prey2"]),
               tolerance = 1e-8)
})

test_that("total_effect_simulate validates its inputs", {
  p <- getPARAMS(intro_comm)
  expect_error(total_effect_simulate(p), "IDS")
  expect_error(total_effect_simulate(p, IDS = "Nope"), "Missing: Nope")
  expect_error(total_effect_simulate(p, IDS = "Pred", SIM_TIME = 0), "SIM_TIME")
  expect_error(total_effect_simulate(list(), IDS = "Pred"), "PARMSET")
})
