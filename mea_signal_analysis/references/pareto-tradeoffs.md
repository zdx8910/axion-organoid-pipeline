# Pareto Trade-Offs

`compute_pareto_tradeoffs.py` turns well, recording, condition, or window metrics into a multi-objective trade-off table. The default x-axis is global efficiency as a synchronizability proxy; the default y-axis is effective rank as a dimensionality/controllability proxy when present.

Canonical command:

```bash
python scripts/compute_pareto_tradeoffs.py --metrics-csv outputs/advanced/DIV21_topology_sweep.csv --output-dir outputs/advanced --prefix DIV21 --group-cols condition,div --sync-proxy global_efficiency --control-proxy effective_rank --bootstrap-iters 1000 --random-seed 42
python scripts/plot_pareto_fronts.py --pareto-metrics-csv outputs/advanced/DIV21_pareto_metrics.csv --output-dir figures/advanced --prefix DIV21 --hue pareto_group
```

Outputs:

- `<prefix>_pareto_metrics.csv`
- `<prefix>_pareto_front.csv`
- `<prefix>_pareto_summary_by_group.csv`
- `<prefix>_pareto_metadata.json`

The controllability fields are graph-theoretic proxies for functional MEA networks. They are not direct causal controllability estimates. Use them to compare trade-off structure across groups, DIVs, or states, and report bootstrap summaries alongside the scatter/front plot.
