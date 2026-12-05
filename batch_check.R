# Batch (sampling rate) confound check for the frequency BLMMs. Runs in seconds.
library(lme4)

d <- read.csv("final_extracted_data.csv")
d <- d[!is.na(d$status) & d$status == "ok", ]
d$batch <- factor(d$Fs_Hz)
d$group <- factor(d$group)

cat("Participants per number of batches (should all be 1):\n")
print(table(rowSums(table(d$file, d$batch) > 0)))

for (v in c("motion_freq_Hz", "tilt_freq_Hz")) {
  d$y <- as.numeric(scale(d[[v]]))
  cat("\n==", v, "== without batch\n")
  print(summary(lmer(y ~ group + (1 | file), d))$coefficients)
  cat("\n==", v, "== with batch\n")
  print(summary(lmer(y ~ group + batch + (1 | file), d))$coefficients)
}

cat("\nMeans by group x batch:\n")
print(aggregate(cbind(motion_freq_Hz, tilt_freq_Hz) ~ group + batch, d, mean))
