# native speakers at the pre test

# libraries
library(tidyverse)
library(fs)
library(afex)
library(lme4)
library(lmerTest)

# configuration
NATIVES_DIR    <- "~/Desktop/SP26_data/erp_output/natives_pre"
TRIALS_FILE   <- "~/Desktop/SP26_data/behavioral_output/initial/behavioral_trials.csv"
WAVEFORM_FILE <- "~/Kaylee_SP26/sp26_waveforms_channels_event.csv"
FIGURE_DIR    <- "figures"
GROUP         <- "L1"
PERMUTATIONS  <- 10000
SEED          <- 26
RT_MINIMUM    <- 200
RT_MAXIMUM    <- 5000
COLORS        <- c("#2166ac", "#b2182b", "#4d9221")

dir_create(NATIVES_DIR)
dir_create(FIGURE_DIR)
theme_set(theme_minimal(base_size = 11))

VERB_CONDITIONS <- c("a", "c", "e", "f")
NOUN_CONDITIONS <- c("a", "b", "d", "f")
ALL_CONDITIONS  <- c("a", "b", "c", "d", "e", "f")

# component, the variable that is compared, its two levels, the second variable
COMPARISONS <- tribble(
  ~component,             ~variable,     ~first,     ~second,      ~other,        ~conditions,
  "LAN_verb",             "verb_match",  "Mismatch", "Match",      "verb_stress", VERB_CONDITIONS,
  "N400_verb",            "verb_match",  "Mismatch", "Match",      "verb_stress", VERB_CONDITIONS,
  "P600_verb",            "verb_match",  "Mismatch", "Match",      "verb_stress", VERB_CONDITIONS,
  "P600_verb_late",       "verb_match",  "Mismatch", "Match",      "verb_stress", VERB_CONDITIONS,
  "P600_verb_600to800",   "verb_match",  "Mismatch", "Match",      "verb_stress", VERB_CONDITIONS,
  "PrAN_verb",            "verb_stress", "oxytone",  "paroxytone", "noun_match",  NOUN_CONDITIONS,
  "PrAN_verb_left",       "verb_stress", "oxytone",  "paroxytone", "noun_match",  NOUN_CONDITIONS,
  "PrAN_verb_early",      "verb_stress", "oxytone",  "paroxytone", "noun_match",  NOUN_CONDITIONS,
  "PrAN_verb_early_left", "verb_stress", "oxytone",  "paroxytone", "noun_match",  NOUN_CONDITIONS,
  "PrAN_noun",            "splice",      "c",        "a",          NA,            ALL_CONDITIONS,
  "PrAN_noun_early",      "splice",      "c",        "a",          NA,            ALL_CONDITIONS,
  "PrAN_noun_early_left", "splice",      "c",        "a",          NA,            ALL_CONDITIONS,
  "LAN_noun",             "noun_match",  "Mismatch", "Match",      "verb_stress", NOUN_CONDITIONS,
  "N400_noun",            "noun_match",  "Mismatch", "Match",      "verb_stress", NOUN_CONDITIONS,
  "P600_noun",            "noun_match",  "Mismatch", "Match",      "verb_stress", NOUN_CONDITIONS,
  "P600_noun_late",       "noun_match",  "Mismatch", "Match",      "verb_stress", NOUN_CONDITIONS,
  "P600_noun_600to800",   "noun_match",  "Mismatch", "Match",      "verb_stress", NOUN_CONDITIONS
)

# noun cue and verb stress with all six conditions
SIX_COMPONENTS <- c("PrAN_verb", "PrAN_verb_left")

# each mismatch type against the sentence with every cue matched
SPLIT <- tribble(
  ~verb_stress, ~mismatch, ~matched_condition, ~mismatch_condition,
  "paroxytone", "noun",    "a",                "d",
  "paroxytone", "suffix",  "a",                "c",
  "oxytone",    "noun",    "f",                "b",
  "oxytone",    "suffix",  "f",                "e"
)

# waveform figures: file, event, electrodes, conditions (1 to 6 are a to f), window
FIGURES <- list(
  list(file = "chapter3_suffix_mismatch.png", event = "suffix", electrodes = c("F3", "Pz"),
       conditions = list("Matched suffix" = c(1, 6), "Mismatched suffix" = c(3, 5)),
       windows = list(F3 = c(225, 300), Pz = c(500, 700))),
  list(file = "chapter3_verb_stress.png", event = "verb_F0", electrodes = c("F3", "FC5"),
       conditions = list("Paroxytone stem" = c(1, 4), "Oxytone stem" = c(2, 6)),
       windows = list(F3 = c(136, 280), FC5 = c(136, 280))),
  list(file = "chapter3_noun_cue.png", event = "noun_F0", electrodes = "F3",
       conditions = list("Paroxytone noun cue" = c(1, 2, 3), "Oxytone noun cue" = c(4, 5, 6)),
       windows = list(F3 = c(136, 280))),
  list(file = "chapter3_noun_mismatch.png", event = "verb_F0", electrodes = c("F7", "Pz"),
       conditions = list("Matched noun cue" = c(1, 6), "Mismatched noun cue" = c(2, 4)),
       windows = list(F7 = c(225, 300), Pz = c(500, 700))),
  list(file = "chapter3_split_paroxytone.png", event = "suffix", electrodes = c("F3", "Pz"),
       conditions = list("Every cue matched (1)" = 1, "Suffix mismatch (3)" = 3,
                         "Noun mismatch (4)" = 4),
       windows = list(F3 = c(225, 300), Pz = c(500, 700))),
  list(file = "chapter3_split_oxytone.png", event = "suffix", electrodes = c("F3", "Pz"),
       conditions = list("Every cue matched (6)" = 6, "Suffix mismatch (5)" = 5,
                         "Noun mismatch (2)" = 2),
       windows = list(F3 = c(225, 300), Pz = c(500, 700)))
)

# helper functions
deviation <- function(x, levels) if_else(x == levels[2], 0.5, -0.5)

# sign-flipping permutation test of a difference score against zero
permutation_p <- function(scores) {
  observed <- abs(mean(scores))
  flipped  <- replicate(PERMUTATIONS, abs(mean(scores * sample(c(-1, 1), length(scores),
                                                                replace = TRUE))))
  (sum(flipped >= observed) + 1) / (PERMUTATIONS + 1)
}

paired_test <- function(first, second) {
  test <- t.test(first, second, paired = TRUE)
  tibble(first_mean = mean(first), second_mean = mean(second),
         estimate = unname(test$estimate),
         lower = test$conf.int[1], upper = test$conf.int[2],
         t = unname(test$statistic), df = unname(test$parameter), p = test$p.value,
         p_permutation = permutation_p(first - second),
         d = mean(first - second) / sd(first - second),
         participants = length(first))
}

anova_rows <- function(means, within, label) {
  fit <- suppressMessages(
    aov_ez(id = "participant", dv = "amplitude", data = means, within = within,
           anova_table = list(es = "pes")))
  as.data.frame(fit$anova_table) |>
    rownames_to_column("effect") |>
    transmute(model = label, effect, df1 = `num Df`, df2 = `den Df`, F,
              p = `Pr(>F)`, pes)
}

# data
source("erp_script.R")

natives <- erp$erp |>
  filter(erp_phase == "experimental", phase == "exp_pre", group == GROUP)

set.seed(SEED)

# the two conditions of each component
component_means <- pmap(COMPARISONS, \(component, variable, first, second, other,
                                       conditions) {
  within <- c(variable, if (!is.na(other)) other)
  natives |>
    filter(.data$component == .env$component, cond %in% conditions) |>
    group_by(participant, across(all_of(within))) |>
    summarise(amplitude = mean(amplitude), trials = n(), .groups = "drop")
}) |>
  set_names(COMPARISONS$component)

tests <- pmap_dfr(COMPARISONS, \(component, variable, first, second, other, conditions) {
  wide <- component_means[[component]] |>
    group_by(participant, level = .data[[variable]]) |>
    summarise(amplitude = mean(amplitude), .groups = "drop") |>
    pivot_wider(names_from = level, values_from = amplitude)
  paired_test(wide[[first]], wide[[second]]) |>
    mutate(component = component, variable = variable, first = first, second = second,
           .before = 1)
})

# overall amplitude in the pran windows against zero, the baseline
overall_amplitude <- map_dfr(str_subset(COMPARISONS$component, "^PrAN"), \(name) {
  amplitude <- component_means[[name]] |>
    group_by(participant) |>
    summarise(amplitude = mean(amplitude)) |>
    pull(amplitude)
  test <- t.test(amplitude)
  tibble(component = name, mean = mean(amplitude), sd = sd(amplitude),
         lower = test$conf.int[1], upper = test$conf.int[2],
         t = unname(test$statistic), df = unname(test$parameter), p = test$p.value,
         p_permutation = permutation_p(amplitude),
         d = mean(amplitude) / sd(amplitude), participants = length(amplitude))
})

anova <- pmap_dfr(COMPARISONS, \(component, variable, first, second, other, conditions) {
  if (is.na(other)) return(NULL)
  anova_rows(component_means[[component]], c(variable, other), component)
})

six_anova <- map_dfr(SIX_COMPONENTS, \(name) {
  means <- natives |>
    filter(component == name) |>
    group_by(participant, splice, verb_stress) |>
    summarise(amplitude = mean(amplitude), .groups = "drop")
  anova_rows(means, c("splice", "verb_stress"), paste0(name, "_six"))
})

# every condition of every component
condition_means <- natives |>
  group_by(component, event, participant, cond, verb_stress, noun_match, verb_match,
           splice) |>
  summarise(amplitude = mean(amplitude), .groups = "drop")

condition_table <- condition_means |>
  group_by(component, event, cond, verb_stress, noun_match, verb_match, splice) |>
  summarise(mean = mean(amplitude), sd = sd(amplitude), participants = n(),
            .groups = "drop")

# each mismatch type against the sentence with every cue matched
split_tests <- condition_means |>
  filter(event %in% c("verb_F0", "suffix")) |>
  group_by(component, event) |>
  group_modify(\(means, keys) {
    pmap_dfr(SPLIT, \(verb_stress, mismatch, matched_condition, mismatch_condition) {
      wide <- means |>
        filter(cond %in% c(matched_condition, mismatch_condition)) |>
        select(participant, cond, amplitude) |>
        pivot_wider(names_from = cond, values_from = amplitude) |>
        drop_na()
      paired_test(wide[[mismatch_condition]], wide[[matched_condition]]) |>
        mutate(verb_stress = verb_stress, mismatch = mismatch, .before = 1)
    })
  }) |>
  ungroup()

# tense judgments
legend <- erp$cond_legend_prepost |> select(cond, verb_match, noun_match)

judgments <- read_csv(TRIALS_FILE, show_col_types = FALSE) |>
  filter(group == GROUP, phase == "pre") |>
  mutate(cond = str_extract(sound, "(?<=_\\d{2})[a-f]"),
         item = str_extract(sound, "(?<=_)\\d{2}"),
         rt   = if_else(rt >= RT_MINIMUM & rt <= RT_MAXIMUM, rt, NA_real_)) |>
  left_join(legend, by = "cond")

CUES <- list(verb = list(conditions = VERB_CONDITIONS, match = "verb_match"),
             noun = list(conditions = NOUN_CONDITIONS, match = "noun_match"))

cue_data <- map(CUES, \(cue) {
  judgments |>
    filter(cond %in% cue$conditions) |>
    mutate(match_name = .data[[cue$match]],
           match    = deviation(match_name, c("Match", "Mismatch")),
           accuracy = deviation(if_else(correct == 1, "correct", "incorrect"),
                                c("correct", "incorrect")))
})

judgment_means <- imap_dfr(cue_data, \(data, name) {
  data |>
    group_by(participant, match_name) |>
    summarise(accuracy = mean(correct) * 100, rt = mean(rt, na.rm = TRUE),
              .groups = "drop") |>
    group_by(match = match_name) |>
    summarise(accuracy_mean = mean(accuracy), accuracy_sd = sd(accuracy),
              rt_mean = mean(rt), rt_sd = sd(rt), participants = n(),
              .groups = "drop") |>
    mutate(cue = name, .before = 1)
})

rt_models <- map(cue_data, \(data) {
  lmer(log10(rt) ~ match * accuracy + (1 | participant) + (1 | item),
       data = filter(data, !is.na(rt)), control = lmerControl(optimizer = "bobyqa"))
})

accuracy_models <- map(cue_data, \(data) {
  glmer(correct ~ match + (1 | participant) + (1 | item), data = data,
        family = binomial, control = glmerControl(optimizer = "bobyqa"))
})

model_effects <- function(fit, label) {
  rows <- as.data.frame(coef(summary(fit)))
  tibble(model = label, term = rownames(rows), estimate = rows$Estimate,
         se = rows$`Std. Error`, statistic = rows[[ncol(rows) - 1]],
         p = rows[[ncol(rows)]], singular = isSingular(fit))
}

judgment_effects <- bind_rows(
  imap_dfr(rt_models, \(model, name) model_effects(model, paste0("rt_", name))),
  imap_dfr(accuracy_models, \(model, name) model_effects(model, paste0("accuracy_", name))))

# figures
waveforms <- read_csv(WAVEFORM_FILE, show_col_types = FALSE,
                      col_types = cols(participant = col_character())) |>
  filter(group == GROUP, session == "exp_pre")

waveform_figure <- function(figure) {
  lines <- imap_dfr(figure$conditions, \(codes, label) {
    waveforms |>
      filter(event == figure$event, channel %in% figure$electrodes, cond %in% codes) |>
      group_by(participant, channel, time_ms) |>
      summarise(amplitude = mean(amplitude), .groups = "drop") |>
      group_by(channel, time_ms) |>
      summarise(amplitude = mean(amplitude), .groups = "drop") |>
      mutate(condition = label)
  }) |>
    mutate(condition = factor(condition, levels = names(figure$conditions)),
           channel = factor(channel, levels = figure$electrodes))

  shaded <- imap_dfr(figure$windows, \(window, electrode) {
    tibble(channel = factor(electrode, levels = figure$electrodes),
           start = window[1], end = window[2])
  })

  ggplot(lines, aes(time_ms, amplitude, color = condition)) +
    geom_rect(data = shaded, aes(xmin = start, xmax = end, ymin = -Inf, ymax = Inf),
              inherit.aes = FALSE, fill = "grey85") +
    geom_hline(yintercept = 0, linewidth = 0.3) +
    geom_vline(xintercept = 0, linewidth = 0.3) +
    geom_line(linewidth = 0.7) +
    facet_wrap(~ channel, nrow = 1) +
    scale_y_reverse() +
    scale_color_manual(values = COLORS[seq_along(figure$conditions)]) +
    coord_cartesian(xlim = c(-200, 800)) +
    labs(x = "Time (ms)", y = "Amplitude (µV)", color = NULL) +
    theme(legend.position = "bottom", panel.grid.minor = element_blank())
}

for (figure in FIGURES) {
  plot <- waveform_figure(figure)
  print(plot)
  ggsave(path(FIGURE_DIR, figure$file), plot, bg = "white", dpi = 200,
         width = 3.6 * length(figure$electrodes) + 0.4, height = 3.6)
}

# results
cat("\npaired comparisons, native speakers at pre\n")
tests |>
  mutate(across(where(is.numeric), \(x) round(x, 3))) |>
  print(n = Inf, width = Inf)

cat("\neach mismatch type against the sentence with every cue matched, p < .05\n")
split_tests |>
  filter(p < .05) |>
  mutate(across(where(is.numeric), \(x) round(x, 3))) |>
  print(n = Inf, width = Inf)

cat("\ntense judgments\n")
print(judgment_effects, row.names = FALSE)

# save
write_csv(tests,           path(NATIVES_DIR, "natives_pre_tests.csv"))
write_csv(overall_amplitude, path(NATIVES_DIR, "natives_pre_overall_amplitude.csv"))
write_csv(anova,           path(NATIVES_DIR, "natives_pre_anova.csv"))
write_csv(six_anova,       path(NATIVES_DIR, "natives_pre_six_anova.csv"))
write_csv(condition_table, path(NATIVES_DIR, "natives_pre_condition_means.csv"))
write_csv(split_tests,     path(NATIVES_DIR, "natives_pre_split_tests.csv"))
write_csv(judgment_means,  path(NATIVES_DIR, "natives_pre_judgment_means.csv"))
write_csv(judgment_effects, path(NATIVES_DIR, "natives_pre_judgment_effects.csv"))
