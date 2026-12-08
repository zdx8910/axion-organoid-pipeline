# Motif and Community Analysis

`compute_motif_metrics.py` adds subnetwork-level summaries beyond global means. It computes undirected triangle counts, open triad/wedge counts, transitivity, top-strength hub-hub connectivity, and community metrics from thresholded graphs.

Canonical command:

```bash
python scripts/compute_motif_metrics.py --input-csv outputs/advanced/DIV21_connectivity_spatial_edges.csv --output-dir outputs/advanced --prefix DIV21 --methods sttc --density 0.15 --n-nulls 100 --random-seed 42
python scripts/plot_motif_metrics.py --motif-csv outputs/advanced/DIV21_motif_metrics.csv --output-dir figures/advanced --prefix DIV21
```

Outputs:

- `<prefix>_motif_metrics.csv`
- `<prefix>_community_metrics.csv`
- `<prefix>_motif_metadata.json`

Null comparisons use degree-preserving rewiring where possible, with fixed-density fallback. Feed-forward motifs are intentionally not implemented because the current primary connectivity tables are undirected. Directed transfer entropy should be added later only as an optional experimental module: it is computationally heavier, directed, sample-size-sensitive, and requires careful history/binning choices that can dominate biological interpretation.
