# Drug_Waning

From the repository root, run `Rscript R/00_Go.R` to regenerate manuscript
Figures 2–6, the supplemental plots, and CSVs with the trial endpoints and
180-day contour coordinates. The analysis uses deterministic simulations.
The trial grid covers initial efficacy 0–1 in increments of 0.01 and mean
protection durations 30–1080 days in increments of 5 days. The contour is
linearly interpolated on this grid. The reported extrema are over the simulated
contour vertices within this domain.

## Embedded trial

At enrollment, `Ptx` ($P_T$) contains all $N_T$ treatment participants.
`Stx` ($S_T$) contains participants who have lost protection and are still
infection-free. `Itx` ($I_T$) counts first infections from both compartments.
The control arm starts with $N_C$ susceptible participants.

| Transition | Rate per participant |
|---|---|
| $P_T$ → $S_T$ | $\omega$ |
| $P_T$ → $I_T$ | $(1-\chi)\lambda(t)$ |
| $S_T$ → $I_T$ | $\lambda(t)$ |
| $S_C$ → $I_C$ | $\lambda(t)$ |

The embedded trial holds the force of infection fixed within each simulation
step and integrates these transitions over that step. Trial-measured efficacy
is $1 - (I_T/N_T)/(I_C/N_C)$ and is undefined until control risk is positive.

The nominal protection profiles in Figure 3 show expected susceptibility
reduction absent infection, $\chi e^{-\omega t}$. Among treatment participants
who are still infection-free during follow-up, average susceptibility reduction
is $\chi P_T/(P_T+S_T)$ when the denominator is positive.
With no waning, treatment risk is $1-(1-x)^{1-\chi}$ for control risk $x$, so the
mapping from measured risk-ratio efficacy $v$ to initial efficacy is
$\chi = 1 - \log(1-(1-v)x)/\log(1-x)$ for $0 < x < 1$.

Figure 4 shows the baseline epidemic and pointwise min–max ribbons for
compatible scenarios. Figure 5 shows min–max population impacts across
compatible scenarios for each trial duration and measured efficacy. Figure 6
subtracts each compatible impact from each simplified prediction, so a negative
error indicates underestimation. Figures 5 and 6 use the existing population
impact metric, the daily sum of medically attended infection prevalence,
which measures infection-days. Within the stated grid, 90% measured efficacy
is attainable only at the 90-day trial endpoint.

Run `Rscript tests/trial-waning.R` for the trial-model regression checks.
