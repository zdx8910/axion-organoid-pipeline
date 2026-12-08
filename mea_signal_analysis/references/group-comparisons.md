# Group Comparisons, Trajectory Tests, And Classification

This note documents the Stage 5 comparison workflows used by [`scripts/compare_groups_statistics.py`](../scripts/compare_groups_statistics.py), [`scripts/build_group_feature_matrix.py`](../scripts/build_group_feature_matrix.py), and [`scripts/classify_groups_features.py`](../scripts/classify_groups_features.py).

## Group Mapping

- Definition: a simple lookup table with columns `well` and `group`.
- Source: user-provided experimental design metadata.
- Units/range: categorical.
- Gotcha: all comparison and classification workflows merge on `well`, so well labels must be consistent across inputs.

## Per-DIV Group Tests

- Definition: one statistical test is run for each `(metric, DIV[, method])` cell.
- Implementation: Mann-Whitney U for two groups; Kruskal-Wallis for more than two groups.
- Units/range: non-parametric test statistics and p-values.
- Gotcha: these tests are rank-based and robust to non-normal metric distributions, which is usually a better fit for MEA summaries than simple t-tests.

## Effect Sizes

- Definition: Cliff's delta for two-group comparisons and epsilon-squared for multi-group omnibus tests.
- Implementation: both are emitted with qualitative labels (`negligible`, `small`, `medium`, `large`).
- Units/range: unitless effect-size scales.
- Gotcha: effect sizes should be interpreted alongside the per-group medians, not in isolation.

## Dunn Post-Hoc Tests

- Definition: pairwise rank-based follow-up tests after a significant multi-group Kruskal-Wallis result.
- Implementation: Dunn z-scores computed from pooled ranks without extra dependencies; Benjamini-Hochberg is applied across pairwise rows for the same metric/DIV cell.
- Units/range: z-scores and p-values.
- Gotcha: the omnibus p-value and the post-hoc p-values answer different questions and should not be conflated.

## Trajectory Summary

- Definition: per-group means and 95% confidence intervals at each DIV, plus an AUC-based between-group trajectory comparison.
- Implementation: per-well DIV-AUC values are compared with Mann-Whitney or Kruskal-Wallis depending on the number of groups.
- Units/range: metric-specific means/CIs and AUC test statistics.
- Gotcha: this is a simple repeated-measures approximation rather than a full mixed-effects model.

## Feature Matrix Construction

- Definition: one row per `(well, div)` with wide columns from well summaries, optional burst summaries, optional graph metrics, and optional node-metric top-N summaries.
- Implementation: [`scripts/build_group_feature_matrix.py`](../scripts/build_group_feature_matrix.py).
- Units/range: mixed numeric feature space.
- Gotcha: graph and node metrics are method-prefixed in the output so different connectivity methods do not collide.

## Classification Pipeline

- Definition: median imputation, z-scoring, logistic regression with L1 regularization, random forest, stratified cross-validation, and bootstrap confidence intervals.
- Implementation: [`scripts/classify_groups_features.py`](../scripts/classify_groups_features.py).
- Units/range: ROC-AUC, balanced accuracy, feature-importance scores.
- Gotcha: pooled-DIV classification treats each `(well, div)` row as a sample unless the user restricts to a single DIV.

## Feature Importance

- Definition: non-zero L1 coefficients and random-forest permutation importance.
- Implementation: coefficient magnitude/sign for logistic regression, `50` permutation repeats for random forest.
- Units/range: model-specific relative importance scales.
- Gotcha: correlated features can split importance across columns, so top features are best treated as a ranked shortlist rather than a causal interpretation.

## References

- Mann HB, Whitney DR. 1947. On a test of whether one of two random variables is stochastically larger than the other.
- Kruskal WH, Wallis WA. 1952. Use of ranks in one-criterion variance analysis.
- Dunn OJ. 1964. Multiple comparisons using rank sums.
- Benjamini Y, Hochberg Y. 1995. Controlling the false discovery rate.

## Canonical commands

### Group statistics (per-DIV non-parametric + AUC-style trajectory)

```bash
python scripts/build_group_feature_matrix.py `
  --well-summary "path\\to\\maturation_well_summary.csv" `
  --burst-summary "path\\to\\maturation_burst_summary.csv" `
  --graph-metrics "path\\to\\maturation_graph_metrics_longitudinal.csv" `
  --groups-csv "path\\to\\groups.csv" `
  --output-csv "path\\to\\maturation_features.csv"

python scripts/compare_groups_statistics.py `
  --metrics-csv "path\\to\\maturation_features.csv" `
  --groups-csv "path\\to\\groups.csv" `
  --output-dir "path\\to\\group_stats" `
  --prefix "maturation"
```

Outputs:

- `<prefix>_group_pairwise_stats.csv`
- `<prefix>_group_trajectory_summary.csv`
- `<prefix>_group_stats_metadata.json`

### Classification & feature selection

Predictive feature screen rather than descriptive plots or per-metric tests.

```bash
python scripts/classify_groups_features.py `
  --features-csv "path\\to\\maturation_features.csv" `
  --groups-csv "path\\to\\groups.csv" `
  --output-dir "path\\to\\classification_out" `
  --prefix "maturation" `
  --pool-divs `
  --rng-seed 42 `
  --n-bootstrap 1000
```

Outputs:

- `<prefix>_classification_scores.csv`
- `<prefix>_feature_importance.csv`
- `<prefix>_pca_scatter.png`
- `<prefix>_top_features_bar.png`
- `<prefix>_classification_metadata.json`
