# Regenerate R-native pedagogical datasets from canonDiscrim simulation helpers.
# This script is not run automatically during package installation.

library(canonDiscrim)

out <- system.file("extdata", package="canonDiscrim")
if (!nzchar(out)) out <- file.path("inst","extdata")

write.csv(simulate_cda("balanced", n_per_group=20, groups=4, p=5, separation=1.25, seed=510001),
          file.path(out,"cda_balanced_R.csv"), row.names=FALSE)
write.csv(simulate_cda("heterocov", n_per_group=20, groups=4, p=5, separation=1.25, seed=510002),
          file.path(out,"cda_heterocov_R.csv"), row.names=FALSE)
write.csv(simulate_cda("outliers", n_per_group=20, groups=4, p=5, separation=1.25, seed=510003),
          file.path(out,"cda_outliers_R.csv"), row.names=FALSE)
write.csv(simulate_cda("highdim", n_per_group=12, groups=3, p=45, seed=510004),
          file.path(out,"cda_highdim_R.csv"), row.names=FALSE)
