# erp amplitudes split by condition

# libraries
library(tidyverse)
library(fs)

# configuration
OUTPUT_DIR <- "~/Desktop/SP26_data/erp_output"
ANOVA_DIR  <- path(OUTPUT_DIR, "anova")
EVENTS     <- c("verb_F0", "suffix")

dir_create(ANOVA_DIR)

# each mismatch type against the sentence with every cue matched
COMPARISONS <- tribble(
  ~verb_stress, ~mismatch, ~matched_condition, ~mismatch_condition,
  "paroxytone", "noun",    "a",                "d",
  "paroxytone", "suffix",  "a",                "c",
  "oxytone",    "noun",    "f",                "b",
  "oxytone",    "suffix",  "f",                "e"
)

# data
source("erp_script.R")

prepost <- erp$erp |>
  filter(erp_phase == "experimental", event %in% EVENTS) |>
  mutate(phase = factor(phase, levels = c("exp_pre", "exp_post"),
                        labels = c("pre", "post")))

# participant means for each of the six conditions
participant_means <- prepost |>
  group_by(component, event, participant, group, phase, cond, verb_stress,
           noun_match, verb_match) |>
  summarise(amplitude = mean(amplitude), trials = n(), .groups = "drop")

condition_means <- participant_means |>
  group_by(component, event, group, phase, cond, verb_stress, noun_match,
           verb_match) |>
  summarise(mean = mean(amplitude), sd = sd(amplitude), participants = n(),
            .groups = "drop")

# paired comparisons within each group at pre and at post
compare_conditions <- function(means, matched_condition, mismatch_condition) {
  wide <- means |>
    filter(cond %in% c(matched_condition, mismatch_condition)) |>
    select(participant, cond, amplitude) |>
    pivot_wider(names_from = cond, values_from = amplitude) |>
    drop_na()
  test <- t.test(wide[[mismatch_condition]], wide[[matched_condition]],
                 paired = TRUE)
  tibble(matched = mean(wide[[matched_condition]]),
         mismatched = mean(wide[[mismatch_condition]]),
         estimate = unname(test$estimate),
         lower = test$conf.int[1], upper = test$conf.int[2],
         t = unname(test$statistic), df = unname(test$parameter),
         p = test$p.value, participants = nrow(wide))
}

condition_tests <- participant_means |>
  group_by(component, event, group, phase) |>
  group_modify(\(means, keys) {
    pmap_dfr(COMPARISONS, \(verb_stress, mismatch, matched_condition,
                            mismatch_condition) {
      compare_conditions(means, matched_condition, mismatch_condition) |>
        mutate(verb_stress = verb_stress, mismatch = mismatch,
               matched_condition = matched_condition,
               mismatch_condition = mismatch_condition, .before = 1)
    })
  }) |>
  group_by(component) |>
  mutate(p_fdr = p.adjust(p, method = "fdr")) |>
  ungroup()

# results
cat("\ncomparisons at p < .05 before correction\n")
condition_tests |>
  filter(p < .05) |>
  select(component, group, phase, verb_stress, mismatch, estimate, t, df, p,
         p_fdr) |>
  mutate(across(c(estimate, t), \(x) round(x, 2)),
         across(c(p, p_fdr), \(x) round(x, 4))) |>
  print(n = Inf)

# save
write_csv(condition_means, path(ANOVA_DIR, "condition_split_means.csv"))
write_csv(condition_tests, path(ANOVA_DIR, "condition_split_tests.csv"))
