# Changelog

## v1.0.0 (first release, accompanying the manuscript submission)

- MATLAB motion-capture pipeline added (`MATLAB/`).
- R analysis scripts updated to v3.1:
  - **Fixed Wilks' λ** in the LDA (section 9A of both `withinSubject` scripts). v3.0 used `MASS::lda()$svd^2` directly as eigenvalues. Those values are ratios of between- to within-group mean squares, so they were inflated by (n − g)/(g − 1) = 34 and λ collapsed toward 0 (0.076 empirical, 0.075 synthetic). They are now rescaled, and λ is checked against `summary(manova(...), test = "Wilks")`. Corrected: empirical λ = 0.736, χ²(3) = 9.94, p = .019; synthetic λ = 0.734, χ²(4) = 9.91, p = .042.
  - Corrected comments: trial-level data are in raw units (not z-scored); the empirical PCA uses 3 components.
  - Added `batch_check.R` (acquisition-batch robustness check for the frequency models).
- v3.0 versions of the two `withinSubject` scripts moved to `archive/`.
- README rewritten.
- LDA figure labels corrected: the red line is the midpoint between group centroids (not the prior-weighted decision boundary), and the confidence plot is labelled as in-sample.
- Added `participant_level_check.R`: participant-level test and participant-clustered bootstrap CI for the within-person classifier.
