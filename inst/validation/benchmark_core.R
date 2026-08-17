# Reproducible development benchmark. No claims should be made from this file until run.
library(canonDiscrim)
scenarios <- expand.grid(
  n_per_group = c(20L, 50L, 100L),
  groups = c(3L, 6L),
  p = c(5L, 15L, 40L),
  stringsAsFactors = FALSE
)
scenarios <- scenarios[scenarios$p < scenarios$n_per_group * scenarios$groups - scenarios$groups, ]
res <- vector("list", nrow(scenarios))
for (i in seq_len(nrow(scenarios))) {
  z <- scenarios[i, ]
  dat <- simulate_cda("balanced", n_per_group = z$n_per_group,
                      groups = z$groups, p = z$p, seed = 900000L + i)
  tm <- system.time(fit <- cda(group ~ ., data = dat, method = "classical"))
  res[[i]] <- data.frame(z, elapsed_seconds = unname(tm[["elapsed"]]),
                         dimensions = ncol(fit$canonical$coefficients))
}
out <- do.call(rbind, res)
utils::write.csv(out, "canonDiscrim_core_benchmark.csv", row.names = FALSE)
print(out)
