# canonDiscrim Package Plan

## Mission

`canonDiscrim` provides an auditable R workflow from MANOVA and canonical discriminant decomposition through diagnostics, uncertainty/stability, complementary predictive discrimination, and scientific visualization. It is designed for teaching and professional multivariate analysis. It intentionally does not become a generic machine-learning package.

## Public workflow

```text
data/specification
  -> cda() / cda_term()
  -> cda_manova()
  -> canonical dimensions/coefficients/structures
  -> cda_diagnose()
  -> cda_test_dimensions() / cda_stability()
  -> chi-square/bootstrap confidence circles and treatment grouping
  -> optional cda_classify() / cda_validate()
  -> static, interactive, tour, report, audit
```

## Release strategy

Development version: 0.1.0.9000. Core first, optional backends in Suggests, no compiled code until profiling justifies it. Runtime CRAN status is not claimed until local release gates pass.
