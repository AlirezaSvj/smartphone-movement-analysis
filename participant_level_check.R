# =============================================================================
# Participant-level check for the within-person LOSO Random Forest
# Reproduces the classifier from withinSubject_analyses_empirical_v3_1.R
# (section 6B) exactly, then tests accuracy at the participant level
# (n = 36) instead of treating the 464 trials as independent.
# Runs in a few minutes. Needs: final_extracted_data.csv in the working dir.
# =============================================================================

library(dplyr)
library(randomForest)

main_vars <- c("motion_freq_Hz", "motion_rms", "motion_ptp",
               "tilt_freq_Hz",   "tilt_rms_rad", "tilt_ptp_rad")

df <- read.csv("final_extracted_data.csv")
df <- df[!is.na(df$status) & df$status == "ok", ]
df$participant_id <- factor(df$file)
df$environment    <- factor(df$environment)

within_df <- df %>%
  select(participant_id, environment, all_of(main_vars)) %>%
  filter(complete.cases(.)) %>%
  group_by(participant_id) %>%
  mutate(across(all_of(main_vars), ~ . - mean(.))) %>%
  ungroup()

# --- Same LOSO RF as the main script (same seed, same settings) -------------
set.seed(42)
res <- do.call(rbind, lapply(levels(within_df$participant_id), function(p) {
  tr <- within_df$participant_id != p
  te <- within_df$participant_id == p
  train <- within_df[tr, main_vars]; train$outcome <- within_df$environment[tr]
  test  <- within_df[te, main_vars]
  rf <- randomForest(outcome ~ ., data = train, ntree = 500,
                     mtry = max(1, floor(sqrt(length(main_vars)))))
  data.frame(participant = p,
             observed  = as.character(within_df$environment[te]),
             predicted = as.character(predict(rf, newdata = test)))
}))
res$correct <- res$observed == res$predicted

cat("\n=== 1. Reproduction check (should be 55.8%) ===\n")
cat("Pooled trial-level accuracy:", round(100 * mean(res$correct), 1), "%\n")

# --- Participant-level accuracy ----------------------------------------------
pp <- res %>% group_by(participant) %>%
  summarise(n_trials = n(), accuracy = mean(correct), .groups = "drop")

cat("\n=== 2. Participant-level accuracy (n =", nrow(pp), "participants) ===\n")
cat("Mean:", round(mean(pp$accuracy), 3),
    "| Median:", round(median(pp$accuracy), 3),
    "| SD:", round(sd(pp$accuracy), 3), "\n")
cat("Participants above 50%:", sum(pp$accuracy > .5),
    "| at 50%:", sum(pp$accuracy == .5),
    "| below 50%:", sum(pp$accuracy < .5), "\n\n")

tt <- t.test(pp$accuracy, mu = .5, alternative = "greater")
cat("One-sample t-test vs .50 (one-sided): t(", tt$parameter, ") = ",
    round(tt$statistic, 2), ", p = ", signif(tt$p.value, 3), "\n", sep = "")
wt <- suppressWarnings(wilcox.test(pp$accuracy, mu = .5, alternative = "greater", exact = FALSE))
cat("Wilcoxon signed-rank vs .50 (one-sided): V = ", wt$statistic,
    ", p = ", signif(wt$p.value, 3), "\n", sep = "")

# --- Cluster bootstrap CI for pooled accuracy (resampling participants) ------
set.seed(42)
ids <- unique(res$participant)
boot <- replicate(2000, {
  s <- sample(ids, replace = TRUE)
  mean(unlist(lapply(s, function(i) res$correct[res$participant == i])))
})
ci <- quantile(boot, c(.025, .975))
cat("\n=== 3. Participant-clustered bootstrap 95% CI for pooled accuracy ===\n")
cat("[", round(100 * ci[1], 1), "%, ", round(100 * ci[2], 1), "%]\n", sep = "")
cat("(compare: unclustered binomial CI in the paper = [51.2%, 60.4%])\n")
