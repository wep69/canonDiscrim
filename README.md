# canonDiscrim

**Canonical discriminant analysis as an interpretable workflow** — post-MANOVA
canonical geometry, centroid confidence regions, variable attribution with
bootstrap uncertainty, diagnostics, HE plots, predictive validation and
agricultural experimental designs, in one R package with explicit estimands.

`canonDiscrim` keeps three questions apart that are often conflated:

1. **Geometry** — where are the groups in canonical space, and which variables
   define each axis?
2. **Attribution** — how much does each variable contribute, under a named
   estimand (DRC, deletion loss, Shapley, …), and how stable is that ranking
   under resampling?
3. **Prediction** — how well are new observations classified out of sample?

Every table names its estimand, metric and scope; descriptive separation is
never silently presented as predictive performance or as a significance test.

> **Status.** Version 0.9.0 is a *validation candidate*: it is not on CRAN and
> is not a certified release. Scientific gates still open (visual inspection,
> live comparison with `car`/`emmeans`, confirmatory power, bootstrap
> coverage, Shiny audit, authorship/editorial review) are tracked in the
> package metadata. Requires **R >= 4.2.0**; the only hard dependency beyond
> base R is `ggplot2`. Optional backends (regularized/sparse/mixture
> classifiers, interactive graphics, Shiny app, vignettes) are `Suggests`.

## Installation

Install from GitHub with **remotes** (minimal: hard dependencies only):

```r
install.packages("remotes")
remotes::install_github("wep69/canonDiscrim")
```

or with **pak**:

```r
install.packages("pak")
pak::pak("wep69/canonDiscrim")
```

### Full variant: optional backends and vignettes (`dependencies = TRUE`)

The minimal install runs the core workflow and all five examples below. The
`dependencies = TRUE` variant additionally installs the `Suggests` packages —
alternative classifier backends (`klaR`, `sda`, `sparseLDA`, `sparsediscrim`,
`mclust`), `candisc`/`heplots` reference routes, Box's M / MVN diagnostics
(`biotools`, `MVN`), interactive graphics (`plotly`, `tourr`), the Shiny
workbench and the vignette toolchain (`knitr`, `rmarkdown`; building vignettes
also needs [Pandoc](https://pandoc.org/installing.html)):

```r
# remotes, with Suggests and the 22 vignettes built at install time
remotes::install_github(
  "wep69/canonDiscrim",
  dependencies = TRUE,    # Depends + Imports + Suggests
  build_vignettes = TRUE,
  upgrade = "never"       # keep the rest of your library untouched
)

# pak equivalent for the dependency set
pak::pak("wep69/canonDiscrim", dependencies = TRUE)
```

Then:

```r
library(canonDiscrim)
packageVersion("canonDiscrim")
vignette("v01-getting-started", package = "canonDiscrim")  # full variant only
```

## Quick start

```r
library(canonDiscrim)
fit <- cda(Species ~ Sepal.Length + Sepal.Width + Petal.Length + Petal.Width,
           data = iris)
cda_dimensions(fit)          # eigenvalues, canonical r, % discrimination
cda_centroids(fit)           # group centroids in canonical space
cda_confidence_groups(fit)   # overlap letters from 95% confidence circles
plot(fit, type = "scores", confidence = "chi-square")
```

The chi-square circles are *conditional* regions: they treat the estimated
canonical axes as fixed and do not include axis-estimation uncertainty. Shared
overlap letters mean the circles directly overlap; they are deliberately kept
separate from the formal `cda_pairwise_centroid_tests()`.

## What is inside (104 exported functions)

- **Core geometry** — `cda()`, `cda_term()`, dimensions/eigen/spectral
  extractors, scores, centroids, Mahalanobis distances, SSCP matrices,
  step-by-step `explain_cda()`.
- **Inference** — MANOVA summaries, Bartlett/permutation root tests, univariate
  follow-ups, pairwise centroid tests, confidence circles/groups and bootstrap
  centroid regions.
- **Attribution** — coefficients and structure in explicit scales, potency,
  parallel/total DRC, Singh contributions, deletion loss, exact/Monte Carlo
  Shapley, dominance, commonality, suppression and agreement diagnostics.
- **Bootstrap and stability** — reusable stratified/cluster bootstrap plans,
  axis alignment, bootstrap attribution intervals, rank stability, stable
  selection and subspace stability.
- **Diagnostics and alternatives** — sample/matrix diagnostics, Mahalanobis
  flagging, optional Box's M/MVN, ridge/shrinkage/resistant/sparse geometry and
  low-rank high-dimensional directions.
- **Classification and validation** — LDA/QDA plus regularized, sparse,
  high-dimensional and mixture adapters, repeated stratified validation,
  nested validation, native predictive classifiers and a capability registry
  (`cda_capabilities()`) that states which routes need which backend.
- **Graphics** — canonical maps, triplots, HE geometry (native, 2D/3D),
  importance and bootstrap forest plots, rank-stability and matrix plots,
  interactive maps and tours, publication export.
- **Agricultural designs** — CRD/RCBD treatment hypotheses, adjusted means,
  contrasts and trends, split-plot and split-split-plot strata, repeated
  profiles, GLS, separable random-intercept mixed models, nonseparable
  covariance components, design-preserving bootstrap.
- **Reporting and interoperability** — bundled simulated example data,
  simulation scenarios, audit trails, HTML report bundles, SAS PROC CANDISC
  comparison and a Shiny workbench.

## Examples

Five self-contained examples follow. Each runs as-is after the minimal install,
prints interpretive tables, writes its figure (600 dpi PNG) to `figs/` under the
working directory and ends with an `EXAMPLE_OK` marker. Expand a code block to
copy the full script.


### 1. Iris: canonical map, structure and centroid tests

<details>
<summary>Full self-contained script: <code>example-01-iris-canonical-map.R</code></summary>

```r
# Example 1 — Iris: canonical map, dimensions, structure and centroid tests
# Self-contained: base R `iris` only. Requires canonDiscrim (>= 0.9.0) + ggplot2.
# Run from any folder; the figure is written to figs/ under the working directory.

library(canonDiscrim)
library(ggplot2)

fit <- cda(Species ~ Sepal.Length + Sepal.Width + Petal.Length + Petal.Width,
           data = iris)

## 1. How much discrimination does each axis carry? ---------------------------
dims <- cda_dimensions(fit)
tab_dims <- data.frame(
  Axis = dims$name,
  Eigenvalue = round(dims$eigenvalue, 3),
  Canonical_r = round(dims$canonical_correlation, 3),
  Discrimination_pct = round(100 * dims$proportion, 1),
  Cumulative_pct = round(100 * dims$cumulative, 1)
)
cat("Table 1. Canonical dimensions (iris, n = 150, 3 species, p = 4)\n")
print(tab_dims, row.names = FALSE)

## 2. Is there anything to discriminate, and are both roots needed? ----------
cat("\nOmnibus MANOVA (Pillai):\n")
print(cda_manova(fit, test = "Pillai"))
roots <- cda_test_dimensions(fit, method = "bartlett")
cat("\nSequential Bartlett tests of the canonical roots:\n")
print(data.frame(Root = roots$root,
                 Wilks_lambda = round(roots$wilks_lambda, 4),
                 Chi_square = round(roots$statistic, 1),
                 df = roots$df,
                 p_value = signif(roots$p_value, 3)),
      row.names = FALSE)

## 3. Which variables define each axis? ---------------------------------------
# Structure correlations (total) are read like loadings; pooled standardized
# coefficients show the conditional contribution given the other variables.
# They answer different questions and must not be averaged or interchanged.
structure <- cda_structure(fit, type = "total")
coef_std <- subset(cda_coefficients(fit), type == "pooled_observed")
tab_vars <- data.frame(
  Variable = rownames(structure),
  Structure_Can1 = round(structure[, "Can1"], 2),
  Structure_Can2 = round(structure[, "Can2"], 2),
  Std_coef_Can1 = round(coef_std$estimate[coef_std$dimension == 1], 2),
  Std_coef_Can2 = round(coef_std$estimate[coef_std$dimension == 2], 2)
)
cat("\nTable 2. Structure correlations (total) and pooled standardized coefficients\n")
print(tab_vars, row.names = FALSE)

## 4. Where are the species, and how far apart are the centroids? -------------
centroids <- cda_centroids(fit)
groups <- cda_confidence_groups(fit)$membership
tab_cent <- merge(centroids, groups, by = "group")
cat("\nTable 3. Canonical centroids, 95% circle radius and overlap letters\n")
print(data.frame(Species = tab_cent$group,
                 Can1 = round(tab_cent$Can1, 2),
                 Can2 = round(tab_cent$Can2, 2),
                 Radius_95 = round(tab_cent$radius, 3),
                 Overlap_letter = tab_cent$overlap_letters),
      row.names = FALSE)
cat("\nMahalanobis distances between centroids:\n")
print(round(cda_distances(fit), 2))

pairwise <- cda_pairwise_centroid_tests(fit, p_adjust = "holm")
cat("\nPairwise centroid tests (pooled covariance, Holm-adjusted):\n")
print(data.frame(Contrast = paste(pairwise$group1, "vs", pairwise$group2),
                 Mahalanobis2 = round(pairwise$mahalanobis2, 1),
                 F = round(pairwise$F, 1),
                 df = paste0(pairwise$df1, ", ", pairwise$df2),
                 p_Holm = signif(pairwise$p_adjusted, 3)),
      row.names = FALSE)

## 5. Figure: scores, centroids and conditional confidence circles ------------
# Built from the package extractors so labels stay legible; plot(fit) /
# autoplot(fit, confidence = "chi-square") draws the same geometry.
scores <- cda_scores(fit)
circles <- cda_confidence_circles(fit, level = 0.95, method = "chi-square")
label_df <- merge(circles$centers, groups[, c("group", "overlap_letters")], by = "group")
label_df$label <- paste0(label_df$group, " [", label_df$overlap_letters, "]")
dir.create("figs", showWarnings = FALSE)
p <- ggplot(scores, aes(x = Can1, y = Can2, colour = .group, shape = .group)) +
  geom_point(size = 2, alpha = 0.75) +
  geom_path(data = circles$path, aes(x = x, y = y, colour = group),
            linewidth = 1, inherit.aes = FALSE, show.legend = FALSE) +
  geom_point(data = label_df, aes(x = Can1, y = Can2),
             shape = 4, size = 4, stroke = 1.2, colour = "black",
             inherit.aes = FALSE) +
  geom_label(data = label_df, aes(x = Can1, y = Can2 + radius + 0.42,
                                  label = label),
             size = 4, fontface = "bold", fill = "white", alpha = 0.85,
             inherit.aes = FALSE) +
  scale_colour_manual(values = c(setosa = "#0072B2", versicolor = "#E69F00",
                                 virginica = "#009E73")) +
  coord_equal() +
  labs(title = "Iris species in canonical discriminant space",
       subtitle = "Points: flowers; crosses: centroids; circles: 95% conditional confidence regions",
       x = sprintf("Can1 (%.1f%% of discrimination)", tab_dims$Discrimination_pct[1]),
       y = sprintf("Can2 (%.1f%% of discrimination)", tab_dims$Discrimination_pct[2]),
       colour = "Species", shape = "Species",
       caption = paste(strwrap(paste(
         "Circles condition on the estimated canonical axes and do not include",
         "axis-estimation uncertainty. Bracketed letters describe direct circle",
         "overlap (shared letter = overlapping circles), not a pairwise",
         "significance test; see the Holm-adjusted tests above."), width = 105),
         collapse = "\n")) +
  theme_bw(base_size = 12) +
  theme(plot.caption = element_text(hjust = 0, size = 9),
        legend.position = "bottom")
ggsave("figs/example-01-iris-canonical-map.png", p,
       width = 7.2, height = 5.6, dpi = 600, bg = "white")

cat(sprintf(
  "\nReading: Can1 (%.1f%%) separates setosa (centroid %.2f) from versicolor (%.2f) and virginica (%.2f);\n",
  tab_dims$Discrimination_pct[1], centroids$Can1[1], centroids$Can1[2], centroids$Can1[3]))
cat("petal length and width dominate its structure correlations. Can2 adds a small\n")
cat("but statistically supported contrast in which sepal width loads most strongly.\n")
cat("No confidence circles overlap (letters A/B/C) and every Holm-adjusted pairwise\n")
cat("centroid test is far below 0.001 — the visual and formal readings agree here.\n")
cat("EXAMPLE_OK example-01-iris-canonical-map\n")
```
</details>

Key results (real output of the script above):

| Axis | Eigenvalue | Canonical r | Discrimination |
|---|---:|---:|---:|
| Can1 | 32.192 | 0.985 | 99.1% |
| Can2 | 0.285 | 0.471 | 0.9% |

Petal length (structure r = 0.98) and petal width (0.97) define Can1; sepal
width loads most on Can2 (0.76). Both Bartlett root tests are decisive
(Can2: chi-square = 36.5, df = 3, p = 5.8e-08), no confidence circles overlap
(letters A/B/C) and every Holm-adjusted pairwise centroid test is below
1e-30. **Reading:** one dominant petal-size gradient plus a small, supported
sepal-width contrast. **Limitation:** circles condition on the estimated axes;
overlap letters are descriptive, not a pairwise test.

![Canonical discriminant map of 150 iris flowers. Setosa forms an isolated cluster at Can1 centroid -7.61 with overlap letter A; versicolor (1.83, letter B) and virginica (5.78, letter C) are closer but their 95% conditional confidence circles do not overlap. Can1 carries 99.1% of the discrimination and Can2 0.9%.](figs/example-01-iris-canonical-map.png)

### 2. Agronomic treatments: a bundled simulated trial

<details>
<summary>Full self-contained script: <code>example-02-agro-treatments.R</code></summary>

```r
# Example 2 — Agronomic treatments: a bundled simulated trial
# Self-contained: data ship with the package via cda_example_data("agro").
# IMPORTANT: these are frozen simulated, standardized values (see
# inst/extdata/README.md in the source). Trait names suggest units, but the
# numbers are NOT field measurements in cm, g or SPAD units; read every mean
# below in standardized units and do not report them as agronomic effects.

library(canonDiscrim)
library(ggplot2)

agro <- cda_example_data("agro")          # 6 treatments x 18 replicates, p = 5
agro$treatment <- factor(agro$treatment)
print(table(agro$treatment))

fit <- cda(treatment ~ ., data = agro)

## 1. Treatment means (standardized units) ------------------------------------
traits <- setdiff(names(agro), "treatment")
means <- aggregate(agro[traits], by = list(Treatment = agro$treatment), mean)
cat("\nTable 1. Treatment means in standardized units (simulated data)\n")
print(cbind(Treatment = means$Treatment, round(means[traits], 2)),
      row.names = FALSE)

## 2. Canonical dimensions and which roots are supported ----------------------
dims <- cda_dimensions(fit)
cat("\nTable 2. Canonical dimensions (5 possible roots: min(p, g - 1) = 5)\n")
print(data.frame(Axis = dims$name,
                 Eigenvalue = round(dims$eigenvalue, 3),
                 Canonical_r = round(dims$canonical_correlation, 3),
                 Discrimination_pct = round(100 * dims$proportion, 1),
                 Cumulative_pct = round(100 * dims$cumulative, 1)),
      row.names = FALSE)
roots <- cda_test_dimensions(fit, method = "bartlett")
cat("\nSequential Bartlett tests:\n")
print(data.frame(Root = roots$root, Wilks_lambda = round(roots$wilks_lambda, 3),
                 Chi_square = round(roots$statistic, 1), df = roots$df,
                 p_value = signif(roots$p_value, 3)),
      row.names = FALSE)

## 3. Trait structure on the first two axes -----------------------------------
st <- cda_structure_table(fit, metric = "total")
st12 <- st[st$method_id == "structure_total" & st$dimension %in% 1:2, ]
tab_st <- data.frame(
  Trait = traits,
  Structure_Can1 = round(st12$estimate[st12$dimension == 1], 2),
  Structure_Can2 = round(st12$estimate[st12$dimension == 2], 2)
)
cat("\nTable 3. Total structure correlations on Can1 and Can2\n")
print(tab_st, row.names = FALSE)

cat("\nUnivariate follow-ups (Holm-adjusted):\n")
uni <- cda_univariate(fit, p_adjust = "holm")
print(data.frame(Trait = uni$variable, F = round(uni$F, 2),
                 df = paste0(uni$df_group, ", ", uni$df_error),
                 p_Holm = signif(uni$p_adjusted, 3)),
      row.names = FALSE)

## 4. Centroids, overlap letters and formal pairwise tests --------------------
centroids <- cda_centroids(fit)
groups <- cda_confidence_groups(fit)$membership
tab_cent <- merge(centroids[, c("group", "Can1", "Can2")], groups, by = "group")
cat("\nTable 4. Centroids on Can1-Can2, 95% circle radius and overlap letters\n")
print(data.frame(Treatment = tab_cent$group, Can1 = round(tab_cent$Can1, 2),
                 Can2 = round(tab_cent$Can2, 2),
                 Radius_95 = round(tab_cent$radius, 3),
                 Overlap_letter = tab_cent$overlap_letters),
      row.names = FALSE)

pairwise <- cda_pairwise_centroid_tests(fit, p_adjust = "holm")
cat("\nPairwise centroid tests in the full 5-trait space (Holm-adjusted):\n")
print(data.frame(Contrast = paste(pairwise$group1, "vs", pairwise$group2),
                 Mahalanobis2 = round(pairwise$mahalanobis2, 2),
                 p_Holm = signif(pairwise$p_adjusted, 3)),
      row.names = FALSE)

## 5. Figure -------------------------------------------------------------------
scores <- cda_scores(fit)
circles <- cda_confidence_circles(fit, level = 0.95, method = "chi-square")
label_df <- merge(circles$centers, groups[, c("group", "overlap_letters")], by = "group")
label_df$label <- paste0(label_df$group, " [", label_df$overlap_letters, "]")
label_df$x_lab <- label_df$Can1 + c(-0.15, -0.35, 0.35, 0, 0.25, 0)
label_df$y_lab <- label_df$Can2 + label_df$radius + 0.30
dir.create("figs", showWarnings = FALSE)
p <- ggplot(scores, aes(x = Can1, y = Can2, colour = .group, shape = .group)) +
  geom_point(size = 2.2, alpha = 0.8) +
  geom_path(data = circles$path, aes(x = x, y = y, colour = group),
            linewidth = 1, inherit.aes = FALSE, show.legend = FALSE) +
  geom_point(data = label_df, aes(x = Can1, y = Can2),
             shape = 4, size = 4, stroke = 1.2, colour = "black",
             inherit.aes = FALSE) +
  geom_label(data = label_df, aes(x = x_lab, y = y_lab, label = label),
             size = 3.8, fontface = "bold", fill = "white", alpha = 0.85,
             inherit.aes = FALSE) +
  coord_equal() +
  labs(title = "Simulated agronomic treatments in canonical space",
       subtitle = "Points: replicates; crosses: centroids; circles: 95% conditional confidence regions",
       x = sprintf("Can1 (%.1f%% of discrimination)", 100 * dims$proportion[1]),
       y = sprintf("Can2 (%.1f%% of discrimination)", 100 * dims$proportion[2]),
       colour = "Treatment", shape = "Treatment",
       caption = paste(strwrap(paste(
         "Simulated standardized data bundled with canonDiscrim - not field",
         "measurements. Can2 carries only a small share of the discrimination,",
         "so vertical separation must not be over-read. Shared bracketed letters",
         "mean directly overlapping circles (descriptive), not a pairwise",
         "significance test."), width = 105), collapse = "\n")) +
  theme_bw(base_size = 12) +
  theme(plot.caption = element_text(hjust = 0, size = 9),
        legend.position = "bottom")
ggsave("figs/example-02-agro-treatments.png", p,
       width = 7.2, height = 5.8, dpi = 600, bg = "white")

cat(sprintf("\nReading: a single gradient dominates — Can1 carries %.1f%% of the discrimination\n",
            100 * dims$proportion[1]))
cat("and orders the centroids T1 < T2 < T3 < T4 < T5 < T6, while the Bartlett tests\n")
cat("support only the first root. Height, leaf area, chlorophyll and biomass all load\n")
cat("positively and similarly on Can1; yield loads weakly there and dominates Can2,\n")
cat("matching its non-significant univariate follow-up. Neighbouring treatments\n")
cat("(T1-T2, T2-T3, T4-T5) are not separated by the Holm-adjusted pairwise tests,\n")
cat("even though the extremes differ clearly — report the gradient, not six distinct\n")
cat("treatment profiles.\n")
cat("EXAMPLE_OK example-02-agro-treatments\n")
```
</details>

Key results: Can1 carries **95.4%** of the discrimination (eigenvalue 2.287,
canonical r = 0.834) and is the only root supported by the sequential Bartlett
tests (Can2 p = 0.82). Plant height, leaf area, chlorophyll and biomass load
similarly on Can1 (structure r = 0.81–0.84); yield loads weakly there (0.15),
dominates the unsupported Can2 (0.81) and is the only non-significant
univariate follow-up (Holm p = 0.36). Neighbouring treatments are not separated
by Holm-adjusted pairwise centroid tests (T1–T2 p = 0.86, T2–T3 p = 0.86,
T4–T5 p = 0.86), while extremes differ clearly (T1–T6 p = 1.1e-09).

**Reading:** report one treatment gradient, not six distinct profiles.
**Limitation:** the bundled `agro` data are frozen *simulated, standardized*
values — trait names suggest units, but the numbers are not field measurements
in cm, g or SPAD units and must not be reported as agronomic effects.

![Canonical map of six simulated agronomic treatments with 18 replicates each. Centroids order T1 to T6 along Can1, which carries 95.4% of the discrimination; Can2 carries 2.3%. Confidence circles overlap for T1-T2 (letters A and AB), T2-T3 (AB and B) and T4-T5 (both C), while T6 (letter D) is isolated at the high end.](figs/example-02-agro-treatments.png)

### 3. Variable importance with bootstrap uncertainty

<details>
<summary>Full self-contained script: <code>example-03-importance-bootstrap.R</code></summary>

```r
# Example 3 — Variable importance with bootstrap uncertainty (iris)
# Self-contained: base R `iris`, fixed seed. Runtime is dominated by the
# stratified bootstrap refits (R = 499); expect roughly half a minute.
# Three estimands are kept apart on purpose: parallel DRC is a signed,
# axis-specific descriptive fraction; Pillai loss is a fixed-geometry deletion
# criterion; Shapley attribution splits the Pillai criterion over coalitions.
# They estimate different quantities — compare ranks, never average estimates.

library(canonDiscrim)
library(ggplot2)

fit <- cda(Species ~ Sepal.Length + Sepal.Width + Petal.Length + Petal.Width,
           data = iris)

## 1. Point attribution ---------------------------------------------------------
imp <- cda_importance(fit, methods = c("drc", "loss", "shapley"))
# The full table also carries duplicate metric variants; select one row per
# estimand/variable/axis for reporting and keep the dictionary explicit.
sel <- (imp$method_id == "parallel_drc" & imp$metric_id == "fitted_within") |
       (imp$method_id == "pillai_loss") |
       (imp$method_id == "shapley")
point <- imp[sel, ]
cat("Table 1. Point attribution (one row per estimand; ranks within estimand)\n")
print(data.frame(Estimand = ifelse(point$method_id == "parallel_drc",
                                   paste0("parallel DRC, Can", point$dimension),
                                   point$method_id),
                 Variable = point$variable,
                 Estimate = round(point$estimate, 3),
                 Rank = point$rank),
      row.names = FALSE)

## 2. Stratified bootstrap: same estimands recomputed per refit ----------------
boot <- cda_bootstrap(fit, R = 499, seed = 2026, scheme = "stratified")
cat(sprintf("\nBootstrap: %d requested, %d successful, %d failures\n",
            boot$requested_R, boot$successful_R, boot$failures_R))
boot_imp <- cda_bootstrap_importance(boot, methods = c("drc", "loss", "shapley"))
intervals <- cda_bootstrap_intervals(boot_imp, level = 0.95,
                                     method = "percentile")
sel_i <- (intervals$method_id == "parallel_drc" &
          intervals$metric_id == "fitted_within") |
         (intervals$method_id == "pillai_loss") |
         (intervals$method_id == "shapley")
tab_i <- intervals[sel_i, ]
cat("\nTable 2. Point estimates with 95% percentile bootstrap intervals\n")
print(data.frame(Estimand = ifelse(tab_i$method_id == "parallel_drc",
                                   paste0("parallel DRC, Can", tab_i$dimension),
                                   tab_i$method_id),
                 Variable = tab_i$variable,
                 Estimate = round(tab_i$estimate, 3),
                 Lower_95 = round(tab_i$lower, 3),
                 Upper_95 = round(tab_i$upper, 3),
                 Bootstrap_SE = round(tab_i$bootstrap_se, 3),
                 R_valid = tab_i$R_valid),
      row.names = FALSE)

## 3. How stable are the ranks? --------------------------------------------------
# Column dictionary: 1-2 = parallel DRC Can1/Can2, 11 = Pillai loss,
# 14 = Shapley (see cda_graphics_catalog(imp)).
ranks <- cda_rank_stability(boot_imp, top_k = 2)
keep_cols <- c(1L, 2L, 11L, 14L)
tab_r <- ranks$table[ranks$table$column_id %in% keep_cols, ]
labels <- c("1" = "parallel DRC, Can1", "2" = "parallel DRC, Can2",
            "11" = "pillai_loss", "14" = "shapley")
cat("\nTable 3. Rank stability: probability of a top-2 rank over bootstrap refits\n")
print(data.frame(Estimand = unname(labels[as.character(tab_r$column_id)]),
                 Variable = tab_r$variable,
                 Reference_rank = tab_r$reference_rank,
                 Prob_top2 = round(tab_r$prob_top_k, 3),
                 Mean_rank = round(tab_r$mean_rank, 2)),
      row.names = FALSE)

## 4. Figure: forest plot for the same four estimand columns -------------------
dir.create("figs", showWarnings = FALSE)
p <- cda_plot_bootstrap_importance(boot_imp, type = "forest",
                                   columns = keep_cols, level = 0.95) +
  labs(title = "Bootstrap variable attribution in iris (R = 499, stratified)",
       caption = paste(strwrap(paste(
         "Points: point estimates; bars: 95% percentile intervals over refits.",
         "Panels are different estimands on different scales - compare ranks and",
         "interval overlap within a panel, not estimate sizes across panels.",
         "Intervals are pointwise and conditional on accepted axis matching."),
         width = 105), collapse = "\n")) +
  theme_bw(base_size = 12) +
  theme(plot.caption = element_text(hjust = 0, size = 9),
        legend.position = "none")
ggsave("figs/example-03-importance-bootstrap.png", p,
       width = 7.4, height = 5.6, dpi = 600, bg = "white")

cat("\nReading: petal length leads Can1 by parallel DRC and is top-2 in essentially\n")
cat("every refit; petal width is second. On Can2 the order flips (sepal width,\n")
cat("then petal width) with wider intervals, as expected for the minor axis.\n")
cat("The two global criteria disagree, informatively: Shapley attribution puts\n")
cat("the petal traits first (about 0.38 each, top-2 in every refit), whereas\n")
cat("Pillai deletion loss ranks sepal width first - it asks what is lost when a\n")
cat("variable is removed given the others, so a correlated petal pair can look\n")
cat("individually dispensable while a unique sepal signal cannot. Its intervals\n")
cat("are wide and overlapping, so even that ranking is a tendency (top-2\n")
cat("probability 0.80), not a verdict. Bootstrap intervals describe sampling\n")
cat("variability of these descriptive estimands; they are not causal effects and\n")
cat("carry no family-wise or FDR guarantee across variables or estimands.\n")
cat("EXAMPLE_OK example-03-importance-bootstrap\n")
```
</details>

Key results (R = 499 stratified refits, 0 failures; 95% percentile intervals):

| Estimand | Leader | Estimate [95% interval] | Prob. top-2 |
|---|---|---:|---:|
| Parallel DRC, Can1 | Petal.Length | 0.669 [0.519, 0.835] | 1.000 |
| Parallel DRC, Can2 | Sepal.Width | 0.635 [0.277, 0.927] | 0.980 |
| Pillai deletion loss | Sepal.Width | 0.080 [0.023, 0.162] | 0.802 |
| Shapley (Pillai) | Petal.Width | 0.378 [0.341, 0.431] | 1.000 |

**Reading:** the estimands disagree informatively. Shapley splits the Pillai
criterion over coalitions and credits the petal pair; deletion loss asks what
is lost when one variable is removed *given the others*, so a correlated petal
trait looks individually dispensable while the unique sepal-width signal does
not — and its wide, overlapping intervals make even that a tendency, not a
verdict. **Limitations:** intervals are pointwise, conditional on accepted axis
matching, with no family-wise/FDR guarantee; attribution is descriptive, not
causal. Runtime is about half a minute.

![Four-panel forest plot of bootstrap variable attribution for iris with 499 stratified refits. Parallel DRC on Can1 ranks petal length first (0.67) and petal width second (0.36); on Can2 sepal width leads (0.64) with wide intervals. Pillai deletion loss ranks sepal width first (0.08) with strongly overlapping intervals, while Shapley attribution puts petal width and petal length first at about 0.38 each with narrow intervals.](figs/example-03-importance-bootstrap.png)

### 4. Diagnostics and HE geometry

<details>
<summary>Full self-contained script: <code>example-04-diagnostics-he.R</code></summary>

```r
# Example 4 — Diagnostics and HE geometry: when should you trust the map?
# Self-contained: iris plus three bundled simulated scenarios (balanced,
# heterocovariance, injected outliers). Box's M and MVN diagnostics need the
# optional Suggests packages biotools / MVN; without them cda_diagnose()
# returns NULL for those components instead of failing — this example reports
# that explicitly rather than pretending the tests were run.

library(canonDiscrim)
library(ggplot2)

fits <- list(
  iris      = cda(Species ~ Sepal.Length + Sepal.Width + Petal.Length +
                    Petal.Width, data = iris),
  balanced  = cda(treatment ~ ., data = cda_example_data("balanced")),
  heterocov = cda(treatment ~ ., data = cda_example_data("heterocov")),
  outliers  = cda(treatment ~ ., data = cda_example_data("outliers"))
)

## 1. One diagnostic line per dataset -------------------------------------------
diag_rows <- lapply(names(fits), function(nm) {
  d <- cda_diagnose(fits[[nm]], box_m = TRUE, mvn = FALSE)
  md <- d$mahalanobis
  data.frame(Dataset = nm,
             n = nrow(md), p = d$matrix$p,
             min_n_over_p = min(d$sample$n_over_p),
             rank_E = d$matrix$rank_E,
             condition_E = round(d$matrix$condition_E, 1),
             flagged = sum(md$flagged),
             max_MD2 = round(max(md$md2), 1),
             cutoff_97.5 = round(unique(md$cutoff), 1),
             Box_M = if (is.null(d$box_m)) "not run (biotools absent)" else "run")
})
cat("Table 1. Diagnostics by dataset (Mahalanobis flag: chi-square 97.5% cutoff)\n")
print(do.call(rbind, diag_rows), row.names = FALSE)

## 2. Which rows are flagged, and does flagging mean deletion? ------------------
d_out <- cda_diagnose(fits$outliers, box_m = FALSE)
cat("\nFlagged rows in the injected-outlier scenario:\n")
print(d_out$mahalanobis[d_out$mahalanobis$flagged, ], row.names = FALSE)
cat("Flagged rows are inspection candidates, not automatic deletions: with a\n")
cat("97.5% cutoff about 2.5% of clean rows are expected beyond it, and the\n")
cat("distances themselves use the pooled covariance the outliers distort.\n")

## 3. Matrix-level check on iris --------------------------------------------------
mx <- cda_matrix_diagnostics(fits$iris)
cat("\nTable 2. SSCP matrix diagnostics (iris)\n")
print(data.frame(Matrix = mx$matrices$matrix, Order = mx$matrices$order,
                 Rank = mx$matrices$rank,
                 Positive_definite = mx$matrices$positive_definite,
                 Condition = ifelse(is.finite(mx$matrices$condition_number),
                                    round(mx$matrices$condition_number, 1), Inf)),
      row.names = FALSE)
cat(sprintf("H + E = T closure error: %.2e (ok: %s); hypothesis rank bound: %d\n",
            mx$closure_error, mx$closure_ok, mx$hypothesis_rank_bound))

## 4. Figures: HE geometry (iris) and Mahalanobis distances (all datasets) -------
dir.create("figs", showWarnings = FALSE)
p_he <- cda_plot_he(cda_he_geometry(fits$iris, dims = c(1, 2))) +
  labs(title = "Hypothesis (H) and error (E) geometry for iris",
       caption = paste(strwrap(paste(
         "Descriptive projection of H/dfE and E/dfE onto Can1-Can2, centred at",
         "zero. A long, thin H ellipse against a near-circular E ellipse is the",
         "geometric signature of one dominant discriminating direction. This is",
         "not a significance, confidence or prediction boundary."), width = 105),
         collapse = "\n")) +
  theme_bw(base_size = 12) +
  theme(plot.caption = element_text(hjust = 0, size = 9),
        legend.position = "bottom")
ggsave("figs/example-04a-he-geometry.png", p_he,
       width = 7.2, height = 4.9, dpi = 600, bg = "white")

md_all <- do.call(rbind, lapply(names(fits), function(nm) {
  md <- cda_diagnose(fits[[nm]], box_m = FALSE)$mahalanobis
  data.frame(Dataset = nm, Row = md$row, MD2 = md$md2,
             Cutoff = md$cutoff, Flagged = md$flagged)
}))
md_all$Dataset <- factor(md_all$Dataset,
                         levels = c("iris", "balanced", "heterocov", "outliers"))
p_md <- ggplot(md_all, aes(x = Row, y = MD2, colour = Flagged)) +
  geom_hline(aes(yintercept = Cutoff), linetype = "dashed", colour = "grey40") +
  geom_point(size = 1.6, alpha = 0.85) +
  facet_wrap(~ Dataset, scales = "free_x", ncol = 2) +
  scale_colour_manual(values = c("FALSE" = "#0072B2", "TRUE" = "#D55E00"),
                      labels = c("within cutoff", "flagged")) +
  labs(title = "Within-group Mahalanobis distances by dataset",
       x = "Row within dataset", y = expression(Mahalanobis~distance^2),
       colour = NULL,
       caption = paste(strwrap(paste(
         "Dashed line: chi-square 97.5% cutoff at p degrees of freedom. The",
         "injected-outlier scenario flags exactly its planted rows;",
         "heterocovariance flags concentrate in the dispersed group (T4),",
         "warning that a pooled-covariance map may misrepresent that group."),
         width = 105), collapse = "\n")) +
  theme_bw(base_size = 12) +
  theme(plot.caption = element_text(hjust = 0, size = 9),
        legend.position = "bottom")
ggsave("figs/example-04b-mahalanobis-diagnostics.png", p_md,
       width = 7.2, height = 5.6, dpi = 600, bg = "white")

cat("\nReading: E is full rank and well conditioned in every dataset, so the\n")
cat("classical geometry is numerically sound; the threats are statistical, not\n")
cat("algebraic. Iris flags 7 of 150 flowers (mostly virginica) — inspect, do not\n")
cat("delete by rule. Heterocovariance flags cluster in one treatment, which is\n")
cat("exactly where equal-covariance circles and LDA boundaries can mislead;\n")
cat("consider QDA/RDA or a bootstrap-radius sensitivity analysis there.\n")
cat("EXAMPLE_OK example-04-diagnostics-he\n")
```
</details>

Key results:

| Dataset | n | p | Condition of E | Flagged rows (97.5% cutoff) |
|---|---:|---:|---:|---:|
| iris | 150 | 4 | 19.8 | 7 / 150 |
| balanced (simulated) | 80 | 5 | 6.8 | 0 / 80 |
| heterocov (simulated) | 80 | 5 | 4.5 | 4 / 80, all in T4 |
| outliers (simulated) | 80 | 5 | 8.0 | 4 / 80, exactly the planted rows |

**Reading:** E is full rank and well conditioned everywhere, so the classical
geometry is numerically sound; the threats are statistical. Flagged rows are
inspection candidates, not automatic deletions (≈2.5% of clean rows exceed a
97.5% cutoff by construction), and heterocovariance flags clustering in one
treatment warn that equal-covariance circles/LDA boundaries may misrepresent
that group. **Limitation:** Box's M and MVN diagnostics need the optional
`biotools`/`MVN` packages; without them `cda_diagnose()` returns `NULL` for
those components instead of failing — the script reports that explicitly.

![Hypothesis-error geometry for iris in canonical space. The red hypothesis ellipse is long and thin along Can1, extending to about plus and minus 5.7, and narrow on Can2 at about plus and minus 0.5. The dashed blue error ellipse is near-circular with radius about 1. This contrast is the geometric signature of one dominant discriminating direction.](figs/example-04a-he-geometry.png)

![Within-group squared Mahalanobis distances for iris and three simulated scenarios, with the chi-square 97.5 percent cutoff dashed. Iris flags 7 of 150 flowers, mostly virginica; the balanced scenario flags none; heterocovariance flags four rows concentrated in treatment T4; the outlier scenario flags exactly its four planted rows.](figs/example-04b-mahalanobis-diagnostics.png)

### 5. Classification and honest validation

<details>
<summary>Full self-contained script: <code>example-05-classification-validation.R</code></summary>

```r
# Example 5 — Classification and honest validation (iris)
# Self-contained: base R `iris`, fixed seed. Canonical geometry describes
# separation; classification predicts labels. Apparent (training) accuracy is
# reported only to expose its optimism — the repeated stratified CV numbers
# are the performance claim. LDA/QDA run on the minimal install; RDA,
# shrinkage, sparse, high-dimensional and mixture classifiers need optional
# Suggests packages (klaR, sda, sparseLDA, sparsediscrim, mclust), i.e. the
# dependencies = TRUE installation variant.

library(canonDiscrim)
library(ggplot2)

fit <- cda(Species ~ Sepal.Length + Sepal.Width + Petal.Length + Petal.Width,
           data = iris)

## 1. Apparent fit vs out-of-sample validation ----------------------------------
rows <- list()
for (method in c("lda", "qda")) {
  clf <- cda_classify(fit, method = method)
  apparent <- mean(predict(clf, newdata = iris) == iris$Species)
  val <- cda_validate(fit, method = method, v = 5, repeats = 4, seed = 2026)
  s <- val$summary
  rows[[method]] <- data.frame(
    Method = toupper(method),
    Apparent_accuracy = round(apparent, 3),
    CV_accuracy = round(s$mean[s$metric == "accuracy"], 3),
    CV_accuracy_SD = round(s$sd[s$metric == "accuracy"], 3),
    CV_balanced_accuracy = round(s$mean[s$metric == "balanced_accuracy"], 3),
    CV_macro_F1 = round(s$mean[s$metric == "macro_f1"], 3),
    CV_log_loss = round(s$mean[s$metric == "log_loss"], 3),
    CV_Brier = round(s$mean[s$metric == "brier"], 3),
    Failed_folds = val$n_failed_folds
  )
}
cat("Table 1. Apparent vs repeated stratified 5-fold CV (4 repeats = 20 folds)\n")
print(do.call(rbind, rows), row.names = FALSE)
cat("SD is across the 20 correlated folds/repeats: a stability descriptor,\n")
cat("not a standard error for a population accuracy.\n")

## 2. Where do the CV errors occur? ----------------------------------------------
val_lda <- cda_validate(fit, method = "lda", v = 5, repeats = 4, seed = 2026)
pred <- val_lda$predictions
cat("\nTable 2. Pooled out-of-fold confusion counts, LDA (each flower predicted\n")
cat("once per repeat, so counts total 4 x 150 = 600)\n")
print(table(Truth = pred$truth, Predicted = pred$estimate))
per_class <- tapply(pred$truth == pred$estimate, pred$truth, mean)
cat("\nPer-class out-of-fold accuracy (LDA):\n")
print(round(per_class, 3))

## 3. Posterior uncertainty for the flowers LDA gets wrong in-sample -------------
clf_lda <- cda_classify(fit, method = "lda")
post <- predict(clf_lda, newdata = iris, type = "posterior")
pred_class <- predict(clf_lda, newdata = iris)
wrong <- which(pred_class != iris$Species)
cat("\nTable 3. In-sample LDA errors with posterior probabilities\n")
print(data.frame(Row = wrong, Truth = iris$Species[wrong],
                 Predicted = pred_class[wrong],
                 round(post[wrong, , drop = FALSE], 3)),
      row.names = FALSE)

## 4. Figure: canonical scores with classification errors highlighted ------------
scores <- cda_scores(fit)
plot_df <- data.frame(Can1 = scores$Can1, Can2 = scores$Can2,
                      Species = iris$Species,
                      LDA_error = seq_len(nrow(iris)) %in% wrong)
centroids <- cda_centroids(fit)
dims <- cda_dimensions(fit)
dir.create("figs", showWarnings = FALSE)
p <- ggplot(plot_df, aes(x = Can1, y = Can2, colour = Species)) +
  geom_point(size = 2, alpha = 0.8) +
  geom_point(data = subset(plot_df, LDA_error), shape = 21, size = 5,
             stroke = 1.1, colour = "black", fill = NA) +
  geom_point(data = centroids, aes(x = Can1, y = Can2, colour = group),
             shape = 4, size = 4, stroke = 1.2, inherit.aes = FALSE,
             show.legend = FALSE) +
  scale_colour_manual(values = c(setosa = "#0072B2", versicolor = "#E69F00",
                                 virginica = "#009E73")) +
  labs(title = "Iris canonical scores and in-sample LDA errors",
       x = sprintf("Can1 (%.1f%% of discrimination)", 100 * dims$proportion[1]),
       y = sprintf("Can2 (%.1f%% of discrimination)", 100 * dims$proportion[2]),
       caption = paste(strwrap(paste(
         "Crosses: species centroids. Black rings: the only in-sample LDA",
         "errors, all in the versicolor-virginica overlap. The map is",
         "descriptive geometry; the CV table, not this picture, is the",
         "predictive evidence."), width = 105), collapse = "\n")) +
  theme_bw(base_size = 12) +
  theme(plot.caption = element_text(hjust = 0, size = 9),
        legend.position = "bottom")
ggsave("figs/example-05-classification-validation.png", p,
       width = 7.2, height = 5.4, dpi = 600, bg = "white")

cat("\nReading: LDA and QDA are nearly indistinguishable out-of-fold on iris;\n")
cat("with balanced classes, accuracy and balanced accuracy coincide. Every error\n")
cat("sits on the versicolor-virginica boundary and carries a split posterior, so\n")
cat("reporting the posterior (or an abstention rule) is more honest than a hard\n")
cat("label there. Do not select a classifier by apparent accuracy, and do not\n")
cat("read canonical separation as predictive performance on new populations.\n")
cat("EXAMPLE_OK example-05-classification-validation\n")
```
</details>

Key results (repeated stratified 5-fold CV, 4 repeats = 20 folds, seed 2026):

| Method | Apparent accuracy | CV accuracy (mean ± SD across folds) | CV log loss | CV Brier |
|---|---:|---:|---:|---:|
| LDA | 0.980 | 0.980 ± 0.020 | 0.054 | 0.035 |
| QDA | 0.980 | 0.973 ± 0.023 | 0.056 | 0.036 |

Out-of-fold LDA errors occur only between versicolor (per-class accuracy 0.96)
and virginica (0.98); setosa is perfect, and every in-sample error carries a
split posterior (winning probability 0.73–0.86).

**Reading:** LDA and QDA are nearly indistinguishable out-of-fold here; report
posteriors (or an abstention rule) on the boundary instead of hard labels.
**Limitations:** fold SD describes stability across correlated folds, not a
standard error for population accuracy; apparent accuracy is shown only to
expose optimism. RDA/shrinkage/sparse/high-dimensional/mixture classifiers
need the `dependencies = TRUE` variant.

![Iris canonical scores coloured by species with species centroids marked as crosses. Setosa is fully separated on the left. Three black rings mark the only in-sample LDA errors, all in the versicolor-virginica overlap region on the right; no setosa flower is misclassified.](figs/example-05-classification-validation.png)

## Interpretation guardrails

- **Circles and letters.** Confidence circles condition on the estimated axes.
  Shared letters mean direct circle overlap (maximal cliques), deliberately
  separate from pairwise centroid tests. Use bootstrap-radius circles or
  centroid regions for axis-uncertainty sensitivity.
- **Estimands.** Structure correlations, standardized coefficients, DRC,
  deletion loss and Shapley values answer different questions on different
  scales. Compare ranks within an estimand; never average estimates across
  estimands.
- **Bootstrap.** Intervals are pointwise and conditional on usable, accepted
  refits; rank probabilities describe the resampling distribution, not a
  population rank, and there is no automatic FDR/family-wise guarantee.
- **Prediction.** Canonical separation is descriptive geometry. Predictive
  claims come from out-of-sample validation with all fitting inside the folds.
- **Bundled data.** `cda_example_data()` datasets are frozen simulated teaching
  data with standardized values, including the agronomic example.
- **Scope.** Complex-design routes assume complete, balanced structures as
  documented per function; the nonseparable covariance geometry is descriptive,
  not a Wald/MANOVA decomposition. Check `cda_capabilities()` and each help
  page before interpreting a route as inferential.

## Documentation

Twenty-two vignettes (`v01`–`v22`, built with the full installation variant)
run from foundations through attribution/bootstrap to complex agricultural
designs. Function help pages state scope, estimand and prerequisites; several
routes are explicitly labelled descriptive or sensitivity analyses.

## License

MIT + file LICENSE.


## Infographics and cheatsheet

Twenty dense infographic panels (Scheme C · Campo & Matriz) covering all
104 exported functions are in
[`inst/infographics/image-en/`](inst/infographics/image-en/), with a
single-PDF atlas
([`canonDiscrim-0.9.0-infographics-atlas.pdf`](inst/infographics/image-en/canonDiscrim-0.9.0-infographics-atlas.pdf)).
The formatted cheatsheet of all 104 exported functions, in the same
theme, is in [`inst/cheatsheet/`](inst/cheatsheet/) as PDF and HTML.
