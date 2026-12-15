test_that("TLcheddar gives known trophic levels for intro_comm", {
  tl <- TLcheddar(intro_comm$imat)
  expect_equal(unname(tl), c(3.5, 2.5, 2.5, 2, 1, 1))
  expect_named(tl, rownames(intro_comm$imat))
})

test_that("TLcheddar returns NA when a node cannot reach a basal node", {
  W <- matrix(c(0, 1,
                1, 0), 2, byrow = TRUE, dimnames = list(c("A", "B"), c("A", "B")))
  expect_true(all(is.na(TLcheddar(W))))
})

test_that("TLsort puts nodes in trophic order and keeps properties aligned", {
  ts <- TLsort(shuffled_comm())
  expect_equal(colnames(ts$imat), rownames(intro_comm$imat))
  for (el in names(ts$prop$general)) {
    expect_equal(ts$prop$general[[el]]$ID, colnames(ts$imat))
    expect_equal(colnames(ts$prop$assimilation[[el]]), colnames(ts$imat))
  }
  expect_equal(comana(ts)$consumption, comana(intro_comm)$consumption)
})

test_that("can_mutfeed records cannibalism and mutual feeding", {
  m <- intro_comm
  m$imat["Pred", "Pred"] <- 1
  m$imat["Prey2", "Prey1"] <- 1 # Prey1 and Prey2 now eat each other
  mf <- can_mutfeed(m)$prop$general$Carbon$MutualPred
  expect_equal(mf[1], "Pred")
  expect_equal(mf[2], "Prey2")
  expect_equal(mf[3], "Prey1")
  expect_true(all(is.na(mf[4:6])))
})

test_that("Cijfcn reproduces the equilibrium feeding rates (type I)", {
  cij <- Cijfcn(intro_comm)
  B <- intro_comm$prop$general$Carbon$B
  expect_equal(cij * outer(B, B), comana(intro_comm)$fmat$Carbon)
})

test_that("Cijfcn reproduces the equilibrium feeding rates (type II)", {
  h <- intro_comm$imat
  h[h > 0] <- 0.01
  cij <- Cijfcn(intro_comm, h = h)
  B <- intro_comm$prop$general$Carbon$B
  Bpred <- matrix(B, length(B), length(B))
  Bprey <- t(Bpred)
  expect_equal(cij * Bpred * Bprey / (1 + cij * h * Bprey), comana(intro_comm)$fmat$Carbon)
})

test_that("Cijfcn checks handling times", {
  expect_error(Cijfcn(intro_comm, h = matrix(0, 2, 2)), "Dimensions")
  h <- intro_comm$imat
  h[h > 0] <- 1e6
  expect_error(Cijfcn(intro_comm, h = h), "Handling time")
})

test_that("removenodes removes a node everywhere", {
  r <- removenodes(intro_comm, "Pred")
  expect_false("Pred" %in% rownames(r$imat))
  for (el in names(r$prop$general)) {
    expect_false("Pred" %in% r$prop$general[[el]]$ID)
    expect_equal(dim(r$prop$assimilation[[el]]), c(5, 5))
  }
})

test_that("renamenode renames a node everywhere", {
  r <- renamenode(intro_comm, "Pred", "Top")
  expect_equal(rownames(r$imat)[1], "Top")
  expect_equal(colnames(r$imat)[1], "Top")
  for (el in names(r$prop$general)) {
    expect_equal(r$prop$general[[el]]$ID[1], "Top")
    expect_equal(rownames(r$prop$assimilation[[el]])[1], "Top")
  }
  expect_equal(unname(comana(r)$consumption), unname(comana(intro_comm)$consumption))
})

test_that("renamenode refuses a name that is already used", {
  expect_error(renamenode(intro_comm, "Pred", "Prey1"))
})

test_that("removenodes_sim keeps every parameter the same size", {
  p <- getPARAMS(intro_comm)
  r <- removenodes_sim(p, "Pred")
  nodes <- setdiff(rownames(intro_comm$imat), "Pred")

  expect_false(any(grepl("^Pred", names(r$yeqm))))
  expect_equal(names(r$yeqm), names(r$parameters$eqmStandard))
  expect_equal(rownames(r$parameters$cij), nodes)
  expect_equal(rownames(r$parameters$Qmat), nodes)
  expect_equal(nrow(r$parameters$externalinputs), length(nodes))
  expect_length(foodwebode(1, r$yeqm, r$parameters)[[1]], length(r$yeqm))
})

test_that("checkeqm confirms the example communities are at equilibrium", {
  expect_true(checkeqm(intro_comm))
  expect_true(checkeqm(intro_comm2))
})
