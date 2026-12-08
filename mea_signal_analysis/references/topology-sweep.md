# Topology Regime Sweep

`sweep_topology_regime.py` evaluates graph metrics across a fixed-density or threshold-quantile sweep. Fixed density is the recommended primary mode because it reduces threshold bias between conditions with different edge-weight distributions.

Canonical command:

```bash
python scripts/sweep_topology_regime.py --input-csv outputs/DIV21_connectivity.csv --output-dir outputs/advanced --prefix DIV21 --methods sttc --density-grid 0.05,0.075,0.10,0.125,0.15,0.20,0.25,0.30 --random-seed 42 --n-nulls 100
python scripts/plot_topology_sweep.py --sweep-csv outputs/advanced/DIV21_topology_sweep.csv --output-dir figures/advanced --prefix DIV21
```

Metrics include weighted clustering, characteristic path length with `D = 1 / W`, global efficiency, modularity, density, largest component fraction, small-world sigma, small-world omega, random-null means, random-null standard deviations, z-scores, null counts, and null failure reasons.

Each thresholded sweep graph is also saved as compressed adjacency output under `<prefix>_adjacency_npz/`, with node labels and sweep metadata embedded in the `.npz`.

The operational "optimal small-world regime" flag requires sigma > 1, omega near zero, clustering above random nulls, path length close to random nulls, and no dominant disconnection. Treat it as a screening label, not a biological endpoint.

Nulls:

- Degree-preserving randomization is attempted first.
- Fixed-density random graphs are used as a fallback.
- Lattice-like Watts-Strogatz graphs support omega estimates and optional p-reference curves.

Pitfalls: sparse graphs can make path length and omega unstable; compare conclusions across a density range rather than a single threshold.
