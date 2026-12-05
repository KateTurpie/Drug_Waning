# Run with Rscript tests/trial-waning.R from the repository root.
library(tidyverse)
source("R/01_model_sirs_odin.R")
source("R/04_model_analysis.R")

inputs <- list(
  start_S = 900, start_Iu = 100, start_Ip = 0, start_R = 0, start_P = 0,
  start_Sc = 400, start_Stx = 600, tau_start = 3, tau_end = 20,
  contacts = matrix(1), chi = 0.65, omega = 0.2, rho = 0,
  beta = 0.8, gamma = 0.1, delta = 0, immunity = 0.5,
  p_ma = 0.2, offset = 0, alpha = 0, n_age_groups = 1, n_age_groups_trial = 1
)
meta <- list(n_runs = 1, end_time = 25)
simulate <- function(..., deterministic = TRUE) {
  run_model(model_sirs, modifyList(inputs, list(...)), meta, deterministic)
}
equal <- function(x, y) {
  stopifnot(isTRUE(all.equal(x, y, tolerance = 1e-10)))
}

check_conservation <- function(run) {
  equal(run$Ptx + run$Stx + run$Itx, rep(inputs$start_Stx, nrow(run)))
  equal(run$Sc + run$Ic, rep(inputs$start_Sc, nrow(run)))
  equal(run$TotalCases_trial, run$Itx + run$Ic)
  equal(run$n_trial, rep(inputs$start_Stx + inputs$start_Sc, nrow(run)))
  stopifnot(
    all(run$Ptx >= 0), all(run$Stx >= 0), all(diff(run$Itx) >= 0),
    all(diff(run$Ic) >= 0)
  )
}

waning <- simulate()
check_conservation(waning)
check_conservation(simulate(deterministic = FALSE))
stopifnot(
  all(waning$Ptx[waning$t <= inputs$tau_start] == inputs$start_Stx),
  all(waning$Itx[waning$t <= inputs$tau_start] == 0),
  all(is.na(waning$efficacy_measured[waning$t <= inputs$tau_start])),
  n_distinct(waning$Itx[waning$t >= inputs$tau_end]) == 1,
  any(waning$efficacy_survivors > waning$efficacy_true & waning$t <= inputs$tau_end)
)

no_waning <- simulate(omega = 0)
control_risk <- no_waning$Ic / inputs$start_Sc
treatment_risk <- no_waning$Itx / inputs$start_Stx
equal(treatment_risk, 1 - (1 - control_risk)^(1 - inputs$chi))
after_start <- control_risk > 0
measured <- no_waning$efficacy_measured[after_start]
risk <- control_risk[after_start]
equal(1 - log1p(-(1 - measured) * risk) / log1p(-risk), rep(inputs$chi, length(risk)))
stopifnot(all(no_waning$Stx == 0))
equal(waning$Ic, no_waning$Ic)

zero_efficacy <- simulate(chi = 0)
equal(zero_efficacy$Itx / inputs$start_Stx, zero_efficacy$Ic / inputs$start_Sc)
equal(
  zero_efficacy$efficacy_measured[after_start],
  rep(0, sum(after_start))
)
check_conservation(zero_efficacy)

no_infection <- simulate(beta = 0)
during_trial <- no_infection$t <= inputs$tau_end
equal(no_infection$efficacy_survivors[during_trial], no_infection$efficacy_true[during_trial])
stopifnot(all(is.na(no_infection$efficacy_measured)))
message("Trial waning, conservation, zero efficacy and no-waning mapping checks passed.")
