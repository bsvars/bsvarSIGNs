
data(optimism)

set.seed(1)
suppressMessages(
  specification_no1 <- specify_bsvarSIGN$new(optimism)
)
run_no1             <- estimate(specification_no1, 3, 1, show_progress = FALSE)
irf                 <- compute_impulse_responses(run_no1, horizon = 2)

set.seed(1)
suppressMessages(
  irf2              <- optimism |>
    specify_bsvarSIGN$new() |>
    estimate(S = 3, thin = 1, show_progress = FALSE) |>
    compute_impulse_responses(horizon = 2)
)


expect_error(
  compute_impulse_responses(run_no1),
  info = "compute_impulse_responses: specify horizon."
)

expect_identical(
  irf[3,3,3,3], irf2[3,3,3,3],
  info = "compute_impulse_responses: identical for normal and pipe workflow."
)


set.seed(1)
suppressMessages(
  specification_no1 <- specify_bsvarSIGN$new(optimism)
)
run_no1             <- estimate(specification_no1, 3, 1, show_progress = FALSE)
irf                 <- compute_impulse_responses(run_no1, horizon = 2, standardise = TRUE)

set.seed(1)
suppressMessages(
  irf2              <- optimism |>
    specify_bsvarSIGN$new() |>
    estimate(S = 3, thin = 1, show_progress = FALSE) |>
    compute_impulse_responses(horizon = 2, standardise = TRUE)
)



expect_equal(
  irf[1,1,1,1], 1,
  info = "compute_impulse_responses: unit own shock at 0 horizon."
)

expect_error(
  compute_impulse_responses(run_no1),
  info = "compute_impulse_responses: specify horizon."
)

expect_identical(
  irf[3,3,3,3], irf2[3,3,3,3],
  info = "compute_impulse_responses: identical for normal and pipe workflow."
)


# zero IRF on the main diagonal 

set.seed(1)
suppressMessages(
  specification_no1 <- specify_bsvarSIGN$new(optimism, sign_irf = matrix(c(0,rep(NA, 24)),5,5))
)
run_no1             <- estimate(specification_no1, 3, 1, show_progress = FALSE)

expect_message(
  compute_impulse_responses(run_no1, horizon = 2, standardise = TRUE),
  pattern = "zero",
  info = "compute_impulse_responses: zero IRF on the main diagonal and IRF standarisation"
)


# cumulative impulse responses
############################################################
# The generic compute_impulse_responses() from bsvars passes the argument
# cumulative to this method only if the generic has this argument. The method
# is called directly to test the computations with any version of bsvars.
irf_method          <- getS3method("compute_impulse_responses", "PosteriorBSVARSIGN")
cumsum_irf          <- function(x) {
  aperm(apply(unclass(x), c(1, 2, 4), cumsum), c(2, 3, 1, 4))
}
irf_recursion       <- function(posterior, horizon, standardise = FALSE) {
  A                 <- posterior$posterior$A
  Theta0            <- posterior$posterior$Theta0
  N                 <- dim(A)[1]
  p                 <- posterior$last_draw$p
  S                 <- dim(A)[3]
  irfs              <- array(0, c(N, N, horizon + 1, S))
  for (s in 1:S) {
    irfs[,,1,s]     <- Theta0[,,s]
    if (standardise) irfs[,,1,s] <- Theta0[,,s] %*% diag(1 / diag(Theta0[,,s]))
    for (h in 1:horizon) {
      for (j in 1:min(p, h)) {
        irfs[,,h + 1,s] <- irfs[,,h + 1,s] + A[, ((j - 1) * N + 1):(j * N), s] %*% irfs[,,h + 1 - j,s]
      }
    }
  }
  irfs
}

set.seed(1)
suppressMessages(
  specification_no1 <- specify_bsvarSIGN$new(optimism, p = 2)
)
run_no1             <- estimate(specification_no1, 3, 1, show_progress = FALSE)
irf                 <- compute_impulse_responses(run_no1, horizon = 4)
irf_std             <- compute_impulse_responses(run_no1, horizon = 4, standardise = TRUE)
irf_false           <- irf_method(run_no1, horizon = 4, cumulative = FALSE)
cirf                <- irf_method(run_no1, horizon = 4, cumulative = TRUE)
cirf_std            <- irf_method(run_no1, horizon = 4, standardise = TRUE, cumulative = TRUE)

# default output unchanged
expect_equal(
  unclass(irf), irf_recursion(run_no1, horizon = 4),
  info = "compute_impulse_responses: default impulse responses implied by the posterior draws."
)
expect_equal(
  unclass(irf_std), irf_recursion(run_no1, horizon = 4, standardise = TRUE),
  info = "compute_impulse_responses: default standardised impulse responses implied by the posterior draws."
)
expect_identical(
  irf, irf_false,
  info = "compute_impulse_responses: cumulative = FALSE is the default."
)
expect_null(
  attr(irf, "cumulative"),
  info = "compute_impulse_responses: no cumulative attribute by default."
)
expect_identical(
  simplify2array(.Call(bsvarSIGNs:::`_bsvarSIGNs_bsvarSIGNs_ir`, aperm(run_no1$posterior$A, c(2, 1, 3)), run_no1$posterior$Theta0, 4L, 2L, FALSE)),
  unclass(irf),
  info = "bsvarSIGNs_ir: five-argument entry point unchanged."
)

# cumulative output
expect_inherits(
  cirf, "PosteriorIR",
  info = "compute_impulse_responses: cumulative output is PosteriorIR."
)
expect_true(
  attr(cirf, "cumulative"),
  info = "compute_impulse_responses: cumulative attribute set."
)
expect_identical(
  dim(cirf), dim(irf),
  info = "compute_impulse_responses: cumulative dimensions."
)
expect_identical(
  unclass(cirf)[,,1,], unclass(irf)[,,1,],
  info = "compute_impulse_responses: cumulative equal at horizon 0."
)
expect_equal(
  unclass(cirf)[,,-1,], unclass(cirf)[,,-5,] + unclass(irf)[,,-1,],
  info = "compute_impulse_responses: cumulative adds the response at each horizon to the previous one."
)
expect_equal(
  as.vector(cirf), as.vector(cumsum_irf(irf)),
  info = "compute_impulse_responses: cumulative sums of impulse responses for each draw."
)
expect_equal(
  as.vector(cirf_std), as.vector(cumsum_irf(irf_std)),
  info = "compute_impulse_responses: cumulative sums of standardised impulse responses."
)
expect_equal(
  apply(cirf_std[,,1,], 3, diag), matrix(1, 5, 3),
  info = "compute_impulse_responses: cumulative standardised unit own shocks at horizon 0."
)
expect_equal(
  summary(cirf)$shock1[[2]][, "mean"], apply(cirf[2,1,,], 1, mean), check.attributes = FALSE,
  info = "summary.PosteriorIR: works with cumulative impulse responses."
)

# cumulative with zero IRF on the main diagonal and IRF standarisation
set.seed(1)
suppressMessages(
  specification_no2 <- specify_bsvarSIGN$new(optimism, sign_irf = matrix(c(0, rep(NA, 24)), 5, 5))
)
run_no2             <- estimate(specification_no2, 3, 1, show_progress = FALSE)
irf_zero            <- suppressMessages(compute_impulse_responses(run_no2, horizon = 2))
cirf_zero           <- suppressMessages(irf_method(run_no2, horizon = 2, standardise = TRUE, cumulative = TRUE))

expect_message(
  irf_method(run_no2, horizon = 2, standardise = TRUE, cumulative = TRUE),
  pattern = "zero",
  info = "compute_impulse_responses: cumulative with zero IRF on the main diagonal and IRF standarisation."
)
expect_equal(
  as.vector(cirf_zero), as.vector(cumsum_irf(irf_zero)),
  info = "compute_impulse_responses: cumulative sums of unstandardised impulse responses with zero IRF on the main diagonal."
)


# cumulative impulse responses through the generic
############################################################
if (!"cumulative" %in% names(formals(compute_impulse_responses))) {
  exit_file("The generic compute_impulse_responses() from bsvars has no argument cumulative.")
}

expect_identical(
  compute_impulse_responses(run_no1, horizon = 4, cumulative = FALSE), irf,
  info = "compute_impulse_responses: generic with cumulative = FALSE."
)
expect_identical(
  compute_impulse_responses(run_no1, horizon = 4, cumulative = TRUE), cirf,
  info = "compute_impulse_responses: generic with cumulative = TRUE."
)
expect_identical(
  compute_impulse_responses(run_no1, horizon = 4, standardise = TRUE, cumulative = TRUE), cirf_std,
  info = "compute_impulse_responses: generic with standardise = TRUE and cumulative = TRUE."
)

set.seed(1)
suppressMessages(
  cirf2             <- optimism |>
    specify_bsvarSIGN$new(p = 2) |>
    estimate(S = 3, thin = 1, show_progress = FALSE) |>
    compute_impulse_responses(horizon = 4, cumulative = TRUE)
)
expect_identical(
  cirf, cirf2,
  info = "compute_impulse_responses: cumulative identical for normal and pipe workflow."
)

expect_error(
  compute_impulse_responses(run_no1, horizon = 2, cumulative = NA),
  pattern = "cumulative",
  info = "compute_impulse_responses: cumulative must not be NA."
)
expect_error(
  compute_impulse_responses(run_no1, horizon = 2, cumulative = "yes"),
  pattern = "cumulative",
  info = "compute_impulse_responses: cumulative must be logical."
)
expect_error(
  compute_impulse_responses(run_no1, horizon = 2, cumulative = c(TRUE, FALSE)),
  pattern = "cumulative",
  info = "compute_impulse_responses: cumulative must be a single value."
)
