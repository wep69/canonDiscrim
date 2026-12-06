# canonDiscrim 0.7.0.9001 | 07D.5, 07E, 08A

## Status and evidence

Development checkpoint only; R/Rscript unavailable. Independent Python execution does not test R functions. 07D.5 is a calibration pilot, not a certification. 07E integrates the implemented routes. 08A adds an exact low-rank ridge implementation and optional supervised screening; sparse joint optimization and predictive validation remain open.

## 07D.5: ADEMP simulation

Reference: Morris, T. P., White, I. R., & Crowther, M. J. (2019). Using simulation studies to evaluate statistical methods. Statistics in Medicine. https://doi.org/10.1002/sim.8086. Seed 705081 (NumPy PCG64). All raw observations of the simulation summaries and code are supplied. Gaussian generating mechanisms only. No post-hoc exclusions of successful fits.

- Split plot: 16 scenarios (6/12 blocks, variance ratio 0/2, response correlation 0.2/0.9, A effect 0/0.7), 300 experiments per scenario. Two responses, 2 x 2 treatment structure. Compare correct whole-plot denominator to a naive fixed block factorial with a single error. Under the null, correct rejection 4.0–7.67%; with dependence ratio 2, naive rejection 23.33–30.67%. Alternative rejection 14.33–100% for correct tests; naive power is not a valid advantage when size is inflated. Monte Carlo SE per scenario in CSV.
- Repeated profiles: 16/32 independent units, three occasions, one response per occasion, non-spherical Gaussian covariance, interaction effect 0/0.5, 400 experiments per scenario. Correct null rejection 4.75–5%; alternative 53.75–92%. This is a special-case independent reference, not validation of the entire multivariate repeated interface.
- Parallel DRC: rank-one whole-plot effect with two responses, known covariance and mean difference. 100 experiments each with 8/20 blocks; 199 block resamples per experiment. Pointwise percentile coverage 87%/89% (MCSE 3.36/3.13 percentage points), below 95% nominal. Mean top-variable identification 86%/99%; coverage and rank stability are different. Three singular resamples among 39,800 attempts, retained as failures in coverage_raw.csv. These are conditional intervals with no tail-count suppression in the independent reference. The pilot does not validate the R alignment or CI filtering; coverage requires follow-up. No claim that BCa or a larger inner B alone fixes the problem.
- Nonseparable covariance: 8/16 clusters, three occasions, two responses; 20 independent simulations each. Residual and intercept matrices are nonproportional. Bounded single-start REML independent implementation, 40/40 optimizer successes, 14 fitted random component minimum eigenvalues below 1e-6 (8 and 6). Plug-in Wald null rejection 10% in each group, oracle 5% and 10%; N=20 is too small for calibration. Report Frobenius error and run time; no parametric bootstrap p-value size evaluation in this pilot. The prior 07D.2-4 multistart R implementation is not executed.

### Remaining calibration gates

Run R reference comparisons, nested null parametric bootstrap (at least 1,000 outer experiments with MCSE ~0.007 near 0.05; B >= 999), mixed and temporal irregular scenarios, component boundary diagnostics, non-Gaussian errors, small sample, missingness, wider rank and coverage settings. Evaluate percentile/basic/normal and candidate intervals separately; only certify after a prespecified tolerance and adequate MC precision. Compare equivalent models with car, emmeans, nlme and appropriate multivariate mixed software, not inequivalent nonseparable models. Use independent seeds, record failed refits, never label descriptive pseudo H/E as a Wald decomposition.

## 07E: agricultural integration

`cda_agri_summary()` dispatches to existing fixed-design, stratum and covariance routes. Returns effect ledger, long method/geometry-tagged contribution table, adjusted means for fixed designs, individual fits and tests. No testing by default. Classical testing is blocked for estimated covariance fits, and parametric testing is routed only to covariance/separable mixed fits. Holm is optional and only supplied when all requested p-values are finite. The covariance route preserves p completion bounds. Per-effect fit and attribution failures are recorded. No consensus ranking across effects. Means and plots in complex designs still need specialized adjusted-mean support.

Example (synthetic split plot):

```r
set.seed(71)
d <- expand.grid(A=letters[1:3],B=1:2,block=1:8)
d$unit <- interaction(d$block,d$A,drop=TRUE)
d$yield <- as.integer(factor(d$A))+rnorm(nrow(d))
d$biomass <- d$B+rnorm(nrow(d))
s <- cda_agri_splitplot(d,c("yield","biomass"),"A","B","unit","block")
r <- cda_agri_summary(s,methods=c("drc","loss"),inference="classical",adjust="holm")
r$effects
r$importance
cda_plot_he(cda_he_geometry(cda_agri_stratum_cda(s,"A"),dims=c(1,2),space="response"))
```

## 08A: low-rank ridge

`cda_highdim()` works on training-centered responses, optionally standardized by total sample SD (default). The pooled residual matrix W has thin SVD, and the between-group factor B is the transposed weighted group-mean matrix divided by sqrt(residual df). With S=(1-lambda) W'W/df + lambda*trace(W'W)/(df*p)*I, apply S inverse on B through the thin SVD and its orthogonal complement. Eigen-decompose B' S^{-1} B; lift positive eigenvectors back to normalized canonical directions. This is exact ridge for the chosen scaling, not an approximation. `cda_highdim_scores()` projects named new observations with training centers and original-unit weights. No p-by-p covariance allocated by the new algorithm; a thin basis uses O(p min(n,p)) storage, not total measured memory. Numerical residuals checked; constants excluded with names recorded. Optional top-k screening uses marginal H/T scatter ratios; not joint sparse optimization and can miss suppressors. No legacy cda_fit class, classical inference or automatic attribution; no CV claims. Training-only scaling and screening are required in 08B.

12 numerical scenarios (n,p)=(60,4),(30,80),(36,600),(30,2000), lambda=.05,.4,1. Six dense generalized-eigen comparisons, 24 residual/normalization checks. At p=2000,n=30, dense covariance alone is 32,000,000 bytes vs 480,000 bytes for thin right basis alone. Timing is machine-specific and does not establish full R performance. No external sparse backend execution.
