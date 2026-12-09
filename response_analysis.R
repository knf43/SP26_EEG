# training eeg around the button press

# libraries
library(tidyverse)
library(fs)
library(afex)
library(emmeans)

# configuration
RESPONSE_DIR <- "~/Kaylee_SP26/response_locked"
REGION       <- "centrofrontal"

# data
dat <- read_csv(path(RESPONSE_DIR, "sp26_response_trials.csv"),
                show_col_types = FALSE) |>
  filter(region == REGION) |>
  mutate(window = paste(window_start, "to", window_end),
         window = fct_reorder(window, window_start))

waves <- read_csv(path(RESPONSE_DIR, "sp26_response_waveforms.csv"),
                  show_col_types = FALSE) |>
  filter(region == REGION)

trials <- dat |>
  distinct(participant, group, trial, verb_stress, press_ms)

# models
means <- dat |>
  group_by(participant, group, window, verb_stress) |>
  summarise(amplitude = mean(amplitude), trials = n(), .groups = "drop")

fits <- means |>
  group_by(window) |>
  group_map(\(data, key) {
    fit <- suppressMessages(
      aov_ez(id = "participant", dv = "amplitude", data = data,
             between = "group", within = "verb_stress",
             anova_table = list(es = "pes"))
    )
    list(window = as.character(key$window), fit = fit)
  })

anova_results <- map_dfr(fits, \(x) {
  as.data.frame(x$fit$anova_table) |>
    rownames_to_column("effect") |>
    transmute(window = x$window, effect,
              df1 = `num Df`, df2 = `den Df`,
              F = round(F, 2), p = round(`Pr(>F)`, 4), pes = round(pes, 3))
})

followup <- map_dfr(fits, \(x) {
  emmeans(x$fit, ~ verb_stress | group, model = "multivariate") |>
    pairs() |>
    summary(by = NULL, adjust = "fdr") |>
    as_tibble() |>
    transmute(window = x$window, group, contrast,
              estimate = round(estimate, 2), se = round(SE, 2),
              t = round(t.ratio, 2), p = round(p.value, 4))
})

descriptives <- means |>
  group_by(window, group, verb_stress) |>
  summarise(mean = round(mean(amplitude), 2), sd = round(sd(amplitude), 2),
            participants = n(), .groups = "drop")

press_times <- trials |>
  group_by(participant, group, verb_stress) |>
  summarise(trials = n(), press_ms = mean(press_ms), .groups = "drop") |>
  group_by(group, verb_stress) |>
  summarise(trials = sum(trials), press_ms = round(mean(press_ms)),
            .groups = "drop")

# results
print(press_times)
print(descriptives, n = Inf)
print(anova_results, row.names = FALSE)
print(followup, n = Inf)

# save
write_csv(anova_results, path(RESPONSE_DIR, "response_anova.csv"))
write_csv(followup,      path(RESPONSE_DIR, "response_followup.csv"))
write_csv(descriptives,  path(RESPONSE_DIR, "response_means.csv"))
write_csv(press_times,   path(RESPONSE_DIR, "response_press_times.csv"))

# plots
grand <- waves |>
  group_by(group, verb_stress, time_ms) |>
  summarise(amplitude = mean(amplitude), .groups = "drop")

response_plot <- ggplot(grand, aes(time_ms, amplitude, color = verb_stress)) +
  annotate("rect", xmin = -200, xmax = 0, ymin = -Inf, ymax = Inf,
           fill = "grey90") +
  geom_hline(yintercept = 0, color = "grey50") +
  geom_vline(xintercept = 0, color = "grey50") +
  geom_line(linewidth = 0.8) +
  facet_wrap(vars(group)) +
  scale_y_reverse() +
  scale_color_manual(values = c(oxytone = "#CC7722", paroxytone = "#2166AC")) +
  labs(x = "Time from the button press (ms)", y = "Potential (µV)",
       color = "Verb stem") +
  theme_minimal(base_size = 13)

print(response_plot)
