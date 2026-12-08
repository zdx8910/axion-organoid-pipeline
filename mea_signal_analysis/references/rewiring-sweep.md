# Rewiring Sweep

`sweep_rewiring_probability.py` builds a Watts-Strogatz reference curve for the small-world transition. It is useful for explaining why modest rewiring can rapidly shorten path length while preserving much of the lattice clustering.

Canonical command:

```bash
python scripts/sweep_rewiring_probability.py --input-csv outputs/DIV21_connectivity.csv --output-dir outputs/stage7 --prefix DIV21 --methods sttc --n-graphs 100 --random-seed 42
python scripts/plot_rewiring_sweep.py --sweep-csv outputs/stage7/DIV21_rewiring_sweep.csv --output-dir figures/stage7 --prefix DIV21
```

Definitions: for each well, node count and edge density are inferred from retained STTC edges. The matched Watts-Strogatz mean degree is `k ~= density * (N - 1)`, rounded to an even integer. The script sweeps `p` over `logspace(-4, 0, 25)`, reports mean clustering `C(p)`, characteristic path length `L(p)`, normalized values `C_norm = C(p) / C(0)` and `L_norm = L(p) / L(0)`, and `sigma_ref = C_norm / L_norm`.

Outputs:

- `<prefix>_rewiring_sweep.csv`: `recording_id`, `div`, `well`, `method`, `n_nodes`, `edge_density`, `mean_degree_k`, `p`, `C`, `L`, `C_norm`, `L_norm`, `sigma_ref`, `n_graphs`, `seed`.
- `<prefix>_rewiring_sweep_metadata.json`: input path, parameters, version, and reference-model note.
- `<prefix>_rewiring_sweep.png`: log-x normalized clustering and path-length curves with a shaded small-world reference band.

Sensitivity caveats: this is a reference model, not a fitted generative model of the data. Sparse or very small wells can make `k` coarse, and disconnected WS draws use the largest component for path length. Report `N`, inferred density, `k`, and `n_graphs` with any interpretation.

Primary references: Watts and Strogatz (1998); Achard and Bullmore (2007); Bassett and Sporns (2017).
