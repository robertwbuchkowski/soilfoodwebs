test_that("prepare_tracer_inputs returns main and tracer output side by side", {
  p <- getPARAMS(intro_comm)
  nodes <- rownames(intro_comm$imat)
  out <- prepare_tracer_inputs(main_parms = p, tracer_init = rep(0, 6),
                               tracer_input_proportion = c(0, 0, 0, 0, 1, 0),
                               SIM_TIME = 1:5)
  expect_equal(nrow(out), 5)
  expect_true(all(paste0(nodes, "_tracer") %in% colnames(out)))
  expect_true(all(nodes %in% colnames(out)))
})

test_that("tracer stays at zero when none is added", {
  p <- getPARAMS(intro_comm)
  out <- prepare_tracer_inputs(main_parms = p, tracer_init = rep(0, 6),
                               tracer_input_proportion = rep(0, 6), SIM_TIME = 1:5)
  tracer <- out[, paste0(rownames(intro_comm$imat), "_tracer")]
  expect_true(all(abs(tracer) < 1e-10))
})

test_that("labelled carbon spreads from the input and never exceeds the pool", {
  p <- getPARAMS(intro_comm)
  nodes <- rownames(intro_comm$imat)
  out <- prepare_tracer_inputs(main_parms = p, tracer_init = rep(0, 6),
                               tracer_input_proportion = c(0, 0, 0, 0, 1, 0),
                               SIM_TIME = 1:5)
  tracer <- out[, paste0(nodes, "_tracer")]
  pools  <- out[, nodes]

  expect_true(tail(tracer[, "Detritus_tracer"], 1) > 0)  # labelled input
  expect_true(tail(tracer[, "Microbe1_tracer"], 1) > 0)  # eats detritus
  expect_true(all(tracer[, "Plant_tracer"] == 0))        # unlabelled, eats nothing
  expect_true(all(tracer <= pools + 1e-8))
})

test_that("prepare_tracer_inputs checks vector lengths", {
  p <- getPARAMS(intro_comm)
  expect_error(prepare_tracer_inputs(main_parms = p, tracer_init = rep(0, 6),
                                     tracer_input_proportion = c(0, 1)), "match")
  expect_error(prepare_tracer_inputs(main_parms = p, tracer_init = c(0, 1),
                                     tracer_input_proportion = rep(0, 6)), "tracer_init")
})
