# Run from the repository root.
source("R/00_model_set_up.R")

trial_lengths <- c(90, 180, 270, 360)
params <- input_all(trial_duration = max(trial_lengths))
trial_times <- params$inputs$tau_start + trial_lengths

baseline <- run_model(
  model_sirs,
  params$inputs,
  params$meta_params
) %>%
  output_removeburn(burn_in = params$meta_params$burn)

# Keep trial endpoint rows for the contour grid. Use a finer grid than the
# original 0.05 efficacy / 10 day grid to better resolve its extrema.
model_trial_analysis <- run_model(
  model_sirs,
  params$inputs,
  params$meta_params,
  param_one = "chi",
  one_values = seq(0, 1, by = 0.01),
  param_two = "omega",
  two_values = seq(30, 1080, by = 5),
  all_combos = TRUE,
  times = trial_times
) %>%
  output_removeburn(burn_in = params$meta_params$burn)

heatmaps <- trial_lengths %>%
  set_names() %>%
  map(~ figure_1(model_trial_analysis, trial_len = .x))
profiles <- map(heatmaps, ~ figure_2(model_trial_analysis, .x))

fig_2 <- patchwork::wrap_plots(heatmaps, ncol = 2, guides = "collect") &
  theme(legend.position = "bottom")
fig_3 <- profiles[["180"]]$graph

write_csv(model_trial_analysis, "model_trial_analysis.csv")
ggsave("figure_2.png", fig_2, width = 9, height = 7, dpi = 300)
ggsave("figure_3.png", fig_3, width = 9, height = 7, dpi = 300)

# Seed population prophylaxis for the intervention runs.
initial_conditions <- input_initial_conditions(
  demog = params$inputs$demog,
  start_P_seed = TRUE
)
params$inputs$start_S <- initial_conditions$start_S
params$inputs$start_P <- initial_conditions$start_P

ve_colours <- c(
  "25%" = "#F6A6B2",
  "50%" = "#9B8FE7",
  "75%" = "#7ED8C6",
  "90%" = "#D01856"
)

model_population_all <- output_dynamicfiguring(profiles, params, baseline, ve_colours)
epidemic_panel <- plot_epidemic_trajectories(
  model_population_all[["180"]],
  baseline,
  y_max = 20000,
  ve_colours = ve_colours
)
impact_panel <- plot_impact_ranges(model_population_all, baseline, ve_colours = ve_colours)$graph
fig_4 <- patchwork::wrap_plots(epidemic_panel, impact_panel, nrow = 1) +
  patchwork::plot_annotation(tag_levels = "A")
fig_5 <- plot_parameterisation_errors(model_population_all[["180"]], baseline, params)$graph

ggsave("figure_4.png", fig_4, width = 13, height = 6.5, dpi = 300)
ggsave("figure_5.png", fig_5, width = 9, height = 7, dpi = 300)

fig_s1 <- figure_s1(cm = params$inputs$contacts)
fig_s2 <- figure_s2(baseline)
fig_s3 <- figure_s3(baseline)

ggsave("figure_s1.png", fig_s1, width = 9, height = 7, dpi = 300)
ggsave("figure_s2.png", fig_s2, width = 9, height = 7, dpi = 300)
ggsave("figure_s3.png", fig_s3, width = 9, height = 7, dpi = 300)
