test_that("node_flux_view draws without error and restores par()", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)

  before <- graphics::par(c("mar", "mfrow"))
  expect_no_error(node_flux_view(intro_comm, node = c("Pred", "Prey1"),
                                 Element = c("Carbon", "Nitrogen"), mfrow_plot = c(2, 2)))
  expect_equal(graphics::par(c("mar", "mfrow")), before)
})
