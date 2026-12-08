# Robustness

`simulate_network_robustness.py` evaluates how thresholded STTC graphs degrade under random or targeted node removal.

Canonical command:

```bash
python scripts/simulate_network_robustness.py --input-csv outputs/DIV21_connectivity.csv --output-dir outputs/stage7 --prefix DIV21 --methods sttc --top-percentile 95 --strategy random,degree,betweenness --step 0.05 --random-seed 42
python scripts/plot_robustness.py --robustness-csv outputs/stage7/DIV21_robustness.csv --output-dir figures/stage7 --prefix DIV21
```

Definitions: graphs are optionally thresholded by absolute weight or top percentile. Node-removal fractions run from 0 to `--max-fraction` in `--step` increments. Random removal uses the seeded RNG; targeted removal orders nodes by weighted degree or betweenness. The script tracks largest connected component fraction, weighted global efficiency, and weighted mean clustering.

Outputs:

- `<prefix>_robustness.csv`: `recording_id`, `div`, `well`, `method`, `strategy`, `fraction_removed`, `lcc_size`, `lcc_fraction`, `global_efficiency`, `mean_clustering`, `initial_density`, `initial_lcc_size`, `initial_connected`, `seed`.
- `<prefix>_robustness_metadata.json`: threshold settings, strategies, seed, version, and caution note.
- `<prefix>_robustness.png`: removal curves for LCC fraction, global efficiency, and clustering.

Sensitivity caveats: robustness curves are easiest to interpret when the starting graph is connected. Always report initial density and initial LCC size. Targeted strategies recompute no centralities after removal; they test attack order from the original graph.

Primary references: Achard and Bullmore (2007); Bassett and Sporns (2017); Watts and Strogatz (1998).
