naive <- fig_5$fig_5.1_data %>%
  transmute(
    VE = paste0(VE * 100, "%"),
    trial_length,
    naive_impact = proportion_cases_averted
  )

reference <- fig_4$data %>%
  transmute(
    VE = as.character(VE),
    trial_length = as.numeric(as.character(trial_length)),
    run_id,
    reference_impact = proportion_cases_averted
  )

error_data <- reference %>%
  left_join(
    naive,
    by = c("VE", "trial_length")
  ) %>%
  mutate(
    error = naive_impact - reference_impact
  )

plot_data <- error_data %>%
  group_by(VE, trial_length) %>%
  summarise(
    median = median(error),
    lower = min(error),
    upper = max(error),
    .groups = "drop"
  ) %>%
  mutate(
    VE = factor(VE, levels = c("25%", "50%", "75%", "90%")),
    trial_length = factor(
      trial_length,
      levels = c(90, 120, 150, 180),
      labels = c("3 months", "4 months", "5 months", "6 months")
    )
  )


ve_colours <- my_ve_colours

fig_5_1 <- ggplot(
  plot_data,
  aes(y = VE, colour = VE)
) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    colour = "grey40"
  ) +
  geom_segment(
    aes(x = lower, xend = upper, yend = VE),
    linewidth = 2
  ) +
  geom_point(
    aes(x = median),
    size = 3
  ) +
  facet_wrap(~ trial_length, ncol = 2) +
  scale_colour_manual(values = ve_colours) +
  scale_x_continuous(labels = scales::label_percent()) +
  labs(
    x = "Error in predicted population impact (percentage points)",
    y = "RCT-measured VE"
  ) +
  theme_clean() +
  theme(
    legend.position = "none",
    panel.grid.major.y = element_blank(),
    strip.background = element_blank()
  )

print(fig_5_1)


corrected <- fig_5$fig_5.2 %>%
  rename(chi_corrected = VE) %>%
  mutate(chi_key = round(chi_corrected, 7)) %>%
  left_join(
    chi_lookup %>%
      mutate(chi_key = round(chi_corrected, 7)) %>%
      select(trial_length, chi_key, VE),
    by = c("trial_length", "chi_key")
  ) %>%
  select(-chi_key)

# ---- Reference population impacts ----
reference <- fig_4$data %>%
  transmute(
    VE = as.character(VE),
    trial_length = as.numeric(as.character(trial_length)),
    reference_impact = proportion_cases_averted
  )

# ---- Calculate errors ----
error_data_corrected <- corrected %>%
  transmute(
    VE = as.character(VE),
    trial_length = as.numeric(as.character(trial_length)),
    corrected_impact = proportion_cases_averted
  ) %>%
  left_join(
    reference,
    by = c("VE", "trial_length")
  ) %>%
  mutate(
    error = corrected_impact - reference_impact
  )

# Check all comparisons matched
stopifnot(!anyNA(error_data_corrected$reference_impact))

# ---- Summarise full range of errors ----
plot_data_corrected <- error_data_corrected %>%
  group_by(VE, trial_length) %>%
  summarise(
    median = median(error),
    lower = min(error),
    upper = max(error),
    .groups = "drop"
  ) %>%
  mutate(
    VE = factor(VE, levels = c("25%", "50%", "75%", "90%")),
    trial_length = factor(
      trial_length,
      levels = c(90, 120, 150, 180),
      labels = c("3 months", "4 months", "5 months", "6 months")
    )
  )

# ---- Same colours as Figure 5.1 ----
ve_colours <- c(
  "25%" = "#F6A6B2",
  "50%" = "#9B8FE7",
  "75%" = "#7ED8C6",
  "90%" = "#D01856"
)

# ---- Figure 5.2 ----
fig_5_2 <- ggplot(
  plot_data_corrected,
  aes(y = VE, colour = VE)
) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    colour = "grey40"
  ) +
  geom_segment(
    aes(x = lower, xend = upper, yend = VE),
    linewidth = 2
  ) +
  geom_point(
    aes(x = median),
    size = 3
  ) +
  facet_wrap(~ trial_length, ncol = 2) +
  scale_colour_manual(values = ve_colours) +
  scale_x_continuous(
    labels = scales::label_percent(accuracy = 1)
  ) +
  labs(
    x = "Error in predicted population impact (percentage points)",
    y = "RCT-measured VE"
  ) +
  theme_clean() +
  theme(
    legend.position = "none",
    panel.grid.major.y = element_blank(),
    strip.background = element_blank()
  )

print(fig_5_2)


comparison <- fig_5$fig_5.1 %>%
  transmute(
    VE = paste0(VE * 100, "%"),
    trial_length,
    naive_impact = proportion_cases_averted
  ) %>%
  left_join(
    corrected %>%
      transmute(
        VE,
        trial_length,
        corrected_impact = proportion_cases_averted
      ),
    by = c("VE", "trial_length")
  ) %>%
  mutate(
    difference_pp = 100 * (corrected_impact - naive_impact),
    relative_change = 100 * (corrected_impact / naive_impact - 1)
  )

comparison

fig_5_comparison <- ggplot(
  comparison,
  aes(
    x = trial_length,
    y = difference_pp,
    colour = VE,
    group = VE
  )
) +
  geom_line(linewidth = 1) +
  geom_point(size = 3) +
  scale_colour_manual(
    values = c(
      "25%" = "#F6A6B2",
      "50%" = "#9B8FE7",
      "75%" = "#7ED8C6",
      "90%" = "#D01856"
    ),
    name = "RCT-measured VE"
  ) +
  scale_x_continuous(
    breaks = c(90, 120, 150, 180)
  ) +
  scale_y_continuous(
    labels = scales::label_number(
      accuracy = 0.1,
      suffix = " pp"
    )
  ) +
  labs(
    x = "Trial length (days)",
    y = "Increase in predicted population impact\nfollowing incidence correction"
  ) +
  theme_clean() +
  theme(
    legend.position = "bottom",
    legend.title = element_text(face = "bold")
  )

print(fig_5_comparison)

fig_5_comparison_r <- ggplot(
  comparison,
  aes(
    x = trial_length,
    y = relative_change,
    colour = VE,
    group = VE
  )
) +
  geom_line(linewidth = 1) +
  geom_point(size = 3) +
  scale_colour_manual(
    values = c(
      "25%" = "#F6A6B2",
      "50%" = "#9B8FE7",
      "75%" = "#7ED8C6",
      "90%" = "#D01856"
    ),
    name = "RCT-measured VE"
  ) +
  scale_x_continuous(
    breaks = c(90, 120, 150, 180)
  ) +
  scale_y_continuous(
    labels = scales::label_percent(scale = 1)
  )+
  labs(
    x = "Trial length (days)",
    y = "Difference in predicted proportion of\nmedically-attended RSV cases averted (pp)"
  ) +
  theme_clean() +
  theme(
    legend.position = "bottom",
    legend.title = element_text(face = "bold")
  )

print(fig_5_comparison_r)


# ---- Arrange all trial durations on one y-axis ----

plot_data_corrected <- plot_data_corrected %>%
  mutate(
    VE = factor(VE, levels = c("25%", "50%", "75%", "90%")),
    trial_length = factor(
      as.character(trial_length),
      levels = c("3 months", "4 months", "5 months", "6 months")
    ),
    y_pos = 20 - 5 * (as.integer(trial_length) - 1) - as.integer(VE)
  )

# ---- Figure 5.2 ----

fig_5_2 <- ggplot(
  plot_data_corrected,
  aes(colour = VE)
) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    colour = "grey40"
  ) +
  geom_hline(
    yintercept = c(5, 10, 15),
    colour = "grey85"
  ) +
  geom_segment(
    aes(x = lower, xend = upper, y = y_pos, yend = y_pos),
    linewidth = 2
  ) +
  geom_point(
    aes(x = median, y = y_pos),
    size = 3
  ) +
  scale_colour_manual(values = ve_colours) +
  scale_y_continuous(
    breaks = sort(plot_data_corrected$y_pos),
    labels = rep(c("90%", "75%", "50%", "25%"), 4),
    limits = c(0, 20)
  ) +
  scale_x_continuous(
    labels = function(x) scales::number(x * 100, accuracy = 1)
  ) +
  annotate(
    "text",
    x = -Inf,
    y = c(17.5, 12.5, 7.5, 2.5),
    label = c("3-month\ntrial", "4-month\ntrial",
              "5-month\ntrial", "6-month\ntrial"),
    hjust = 1.1,
    fontface = "bold",
    size = 3.5
  ) +
  coord_cartesian(clip = "off") +
  labs(
    x = "Error in predicted population impact (percentage points)",
    y = NULL
  ) +
  theme_clean() +
  theme(
    legend.position = "none",
    panel.grid.major.y = element_blank(),
    plot.margin = margin(10, 10, 10, 90)
  )

print(fig_5_2)


plot_data_corrected <- plot_data_corrected %>%
  mutate(
    VE = factor(VE, levels = c("25%", "50%", "75%", "90%")),
    trial_days = case_when(
      as.character(trial_length) %in% c("90", "3 months") ~ 90L,
      as.character(trial_length) %in% c("120", "4 months") ~ 120L,
      as.character(trial_length) %in% c("150", "5 months") ~ 150L,
      as.character(trial_length) %in% c("180", "6 months") ~ 180L
    ),
    trial_days = factor(trial_days, levels = c(90, 120, 150, 180))
  )

fig_5_2 <- ggplot(
  plot_data_corrected,
  aes(x = trial_days, colour = VE)
) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    colour = "grey40"
  ) +
  geom_pointrange(
    aes(
      y = median * 100,
      ymin = lower * 100,
      ymax = upper * 100
    ),
    position = position_dodge(width = 0.65),
    linewidth = 1.1,
    fatten = 2.5
  ) +
  scale_colour_manual(values = ve_colours) +
  labs(
    x = "RCT duration (days)",
    y = "Error in predicted population impact (percentage points)",
    colour = "RCT-measured VE"
  ) +
  theme_clean() +
  theme(
    legend.position = "bottom",
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank()
  )

print(fig_5_2)


# ---- Prepare trial duration groups ----
plot_data_corrected <- plot_data_corrected %>%
  mutate(
    VE = factor(VE, levels = c("25%", "50%", "75%", "90%")),
    trial_group = factor(
      as.character(trial_days),
      levels = c("180", "150", "120", "90"),
      labels = c("6 months", "5 months", "4 months", "3 months")
    )
  )

# ---- Figure 5.2 ----
dodge <- position_dodge(width = 0.65)

fig_5_2 <- ggplot(
  plot_data_corrected,
  aes(x = trial_group, colour = VE, group = VE)
) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    colour = "grey40"
  ) +
  geom_linerange(
    aes(ymin = lower * 100, ymax = upper * 100),
    position = dodge,
    linewidth = 2
  ) +
  geom_point(
    aes(y = median * 100),
    position = dodge,
    size = 4
  ) +
  coord_flip() +
  scale_colour_manual(values = ve_colours) +
  scale_y_continuous(
    breaks = seq(-60, 0, 10)
  ) +
  labs(
    x = "RCT duration",
    y = "Error in predicted population impact (percentage points)",
    colour = "RCT-measured VE"
  ) +
  theme_clean() +
  theme(
    legend.position = "bottom",
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank()
  )

print(fig_5_2)
