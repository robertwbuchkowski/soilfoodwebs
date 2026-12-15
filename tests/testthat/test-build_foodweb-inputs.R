test_that("build_foodweb reports missing assimilation columns", {
  fl <- feedinglist
  fl$aNitrogen <- NULL
  expect_error(build_foodweb(fl, properties_example1), "aNitrogen")
})

test_that("build_foodweb allows extra columns", {
  fl <- feedinglist
  fl$note <- "x"
  expect_no_error(build_foodweb(fl, properties_example1))
})

test_that("build_foodweb accepts integer preferences", {
  fl <- feedinglist
  fl$Preference <- as.integer(ceiling(fl$Preference))
  expect_no_error(build_foodweb(fl, properties_example1))
})

test_that("build_foodweb accepts tibbles", {
  skip_if_not_installed("tibble")
  expect_equal(build_foodweb(tibble::as_tibble(feedinglist), properties_example1),
               build_foodweb(feedinglist, properties_example1))
})

test_that("build_foodweb rejects duplicated feeding links", {
  fl <- rbind(feedinglist, feedinglist[1, ])
  fl$Preference[nrow(fl)] <- 99
  expect_error(build_foodweb(fl, properties_example1), "more than once")
})

test_that("build_foodweb error messages name the right column", {
  fl <- feedinglist
  fl$Prey <- seq_len(nrow(fl))
  expect_error(build_foodweb(fl, properties_example1), "Prey")
})

test_that("build_foodweb puts assimilation efficiencies in the right cells", {
  fw <- build_foodweb(feedinglist, properties_example1)
  for (i in seq_len(nrow(feedinglist))) {
    expect_equal(fw$prop$assimilation$Nitrogen[feedinglist$Predator[i], feedinglist$Prey[i]],
                 feedinglist$aNitrogen[i])
  }
})

test_that("build_foodweb_inputs returns templates with the expected columns", {
  b <- build_foodweb_inputs(c("A", "B", "C"), c("Carbon", "Nitrogen"))
  expect_named(b, c("feedinglist", "properties"))
  expect_equal(nrow(b$feedinglist), 9)
  expect_true(all(c("Predator", "Prey", "Preference", "aCarbon", "aNitrogen") %in% names(b$feedinglist)))
  expect_setequal(unique(as.character(b$properties$Element)), c("Carbon", "Nitrogen"))
})

test_that("build_foodweb_inputs templates can be filled in and passed to build_foodweb", {
  b <- build_foodweb_inputs(c("A", "B"), c("Carbon", "Nitrogen"))

  # The templates must use character columns, or build_foodweb() rejects them:
  expect_type(b$feedinglist$Predator, "character")
  expect_type(b$feedinglist$Prey, "character")
  expect_type(b$properties$ID, "character")
  expect_type(b$properties$Element, "character")
  expect_type(b$properties$Parameter, "character")

  # Small helper to fill in one property value:
  set_value <- function(props, id, element, parameter, value) {
    props$Value[props$ID %in% id & props$Element == element & props$Parameter == parameter] <- value
    props
  }

  # A minimal two-node web: A is detritus, B eats A.
  b$feedinglist$Preference[b$feedinglist$Predator == "B" & b$feedinglist$Prey == "A"] <- 1

  p <- b$properties
  p <- set_value(p, "A", "Carbon", "isDetritus", 1)
  p <- set_value(p, "A", "Carbon", "FecalRecycling", 1)      # all faeces go to A
  p <- set_value(p, "A", "Carbon", "NecromassRecycling", 1)  # all carcasses go to A
  p <- set_value(p, "A", "Carbon", "B", 100)
  p <- set_value(p, "B", "Carbon", "B", 5)
  p <- set_value(p, "B", "Carbon", "d", 0.5)
  p <- set_value(p, "B", "Carbon", "E", 0.2)
  p <- set_value(p, c("A", "B"), "Carbon", "Q", 0.5)
  p <- set_value(p, "A", "Nitrogen", "Q", 0.02)
  p <- set_value(p, "B", "Nitrogen", "Q", 0.1)

  fw <- build_foodweb(b$feedinglist, p)
  expect_equal(fw$imat["B", "A"], 1)
  expect_named(fw$prop$general, c("Carbon", "Nitrogen"))

  # The finished community should run all the way through to a simulation:
  pars <- getPARAMS(fw)
  dy <- foodwebode(1, pars$yeqm, pars$parameters)[[1]]
  expect_true(all(abs(dy) < 1e-8))
})

test_that("build_foodweb requires recycling to sum to 1", {
  b <- build_foodweb_inputs(c("A", "B"), c("Carbon", "Nitrogen"))
  b$feedinglist$Preference[b$feedinglist$Predator == "B" & b$feedinglist$Prey == "A"] <- 1
  # Template recycling values are all 0:
  expect_error(build_foodweb(b$feedinglist, b$properties), "FecalRecycling must sum to 1")
})
