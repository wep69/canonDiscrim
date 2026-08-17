# Frozen development simulation battery for canonDiscrim.
# Run from an installed/development package after reviewing the scenario manifest.
library(canonDiscrim)
manifest <- read.csv(system.file("metadata","simulation_scenarios.csv",package="canonDiscrim"))
if (!nrow(manifest)) manifest <- read.csv(file.path("inst","metadata","simulation_scenarios.csv"))

use_parallel <- identical(Sys.getenv("CANONDISCRIM_PARALLEL", "0"), "1")
if (use_parallel && requireNamespace("future", quietly = TRUE)) {
  future::plan(future::multisession)
}
results <- vector("list", nrow(manifest))
for (i in seq_len(nrow(manifest))) {
  s <- manifest[i,]
  dat <- simulate_cda(s$scenario, n_per_group=s$n_per_group, groups=s$groups,
                      p=s$p, separation=s$separation, seed=s$seed)
  fit <- try(cda(group~.,data=dat,method="auto"),silent=TRUE)
  if (inherits(fit,"try-error")) {
    results[[i]] <- data.frame(scenario_id=s$scenario_id,status="fit_failed",method=NA,
                               max_condition=NA,first_root=NA,subspace_angle_median=NA)
    next
  }
  st <- if (fit$data_info$geometry_type=="canonical" && ncol(fit$canonical$coefficients)>0)
    try(cda_stability(fit,R=199,seed=s$seed+10000,parallel=use_parallel),silent=TRUE) else NULL
  medang <- if (inherits(st,"cda_stability")) max(cda_subspace_stability(st)$median,na.rm=TRUE) else NA_real_
  results[[i]] <- data.frame(scenario_id=s$scenario_id,status="ok",method=fit$data_info$method_used,
                             max_condition=fit$diagnostics$condition_E,
                             first_root=fit$canonical$dimensions$eigenvalue[1],
                             subspace_angle_median=medang)
}
out <- do.call(rbind,results)
write.csv(out,"canonDiscrim_simulation_battery_results.csv",row.names=FALSE)
print(out)
