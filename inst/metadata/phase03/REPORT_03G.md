# 03G | Integrated attribution checkpoint 0.3.0

`cda_importance()` combines coefficients, structural correlations, squared associations, normalized squares, potency, parallel DRC, provisional total-normalized magnitude, weighted parallel DRC, both Singh variants, pairwise Mahalanobis (optional) and four deletion criteria. Output contains explicit metric, estimand, unit, scope, dimension, fit ID, pair ID and rank, plus reserved NA bootstrap fields. A pair dictionary identifies group pairs. `cda_importance_compare()` returns a wide estimate or rank table and its column dictionary; it does not average ranks or convert incompatible units into percentages. The core JSON transport schema describes a subset of the R table; no JSON serialization API or runtime schema certification is claimed. Two operational extensions are added to the original 25-method design registry. CAT integration, predictive importance, Shapley, dominance, commonality, and subspace participation remain deferred. Bootstrap and publication graphics are phases 05 and 06, not implemented here.

## Historical Total DRC research gate

The original full equation in Thomas and Zumbo (1996), https://doi.org/10.3102/10769986021002110, could not be accessed in this phase. Reviewed the secondary treatments Warne (2014), https://robertbubb.weebly.com/uploads/1/2/2/7/12278489/warne_2014.pdf (text, screenshot unavailable) and Sajobi & Lix, https://jmasm.com/index.php/jmasm/article/download/929/929/2683 (Eq. 6, page screenshot inspected). The latter prints a variance in its numerator; this is not the dimensionless standard deviation convention used by the existing candidate. The candidate is unchanged and never labeled historical Total DRC. Phase 03D remains partial. Version 0.3.0 is an internal development checkpoint, not a certified release or a complete scientific gate pass. Historical DRC, R validation, full differential benchmarks remain open.

## Examples

```r
f <- cda(y=iris[,1:4], group=iris$Species)
a <- cda_importance(f, methods=c("structure","drc","singh","loss"))
write.csv(a, "point_importance.csv", row.names=FALSE)
w <- cda_importance_compare(a,"rank")
write.csv(w$table,"ranks.csv",row.names=FALSE)
write.csv(w$columns,"rank_dictionary.csv",row.names=FALSE)
```

Five new public functions, three contrastive examples each. Eight new test_that cases, not run here. 178 static checks, 76 contract/fixture checks, 5 validator tests and 27 independent numerical checks passed. Source snapshot produced with tar, not R CMD build. No R executable installed. Existing risks retained, additional risks documented. This phase does not certify the optional biotools parity test, R examples or package loading.
