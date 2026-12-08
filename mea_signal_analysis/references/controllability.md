# Controllability

`compute_controllability.py` estimates graph-theoretic controllability proxies from weighted STTC adjacency matrices. It is intended to support structure/control discussion without implying direct causal stimulation control.

Canonical command:

```bash
python scripts/compute_controllability.py --input-csv outputs/DIV21_connectivity.csv --output-dir outputs/stage7 --prefix DIV21 --methods sttc --top-k 5 --random-seed 42
python scripts/plot_controllability.py --nodes-csv outputs/stage7/DIV21_controllability_nodes.csv --output-dir figures/stage7 --prefix DIV21
```

Definitions: for each recording/well/method, the symmetric weighted adjacency `A` is normalized as `A_norm = A / (1 + sigma_max(A))` to enforce Schur stability. Average controllability is reported per node as `diag(Wc)`, where `Wc` solves the discrete-time Lyapunov equation `Wc = A_norm Wc A_norm^T + I`. Modal controllability is `sum_j (1 - lambda_j^2) v_ij^2` from the eigendecomposition of `A_norm`. Node roles are within-well average-controllability terciles: `boundary`, `relay`, and `hub`.

Outputs:

- `<prefix>_controllability_nodes.csv`: `recording_id`, `div`, `well`, `method`, `node`, `avg_ctrl`, `modal_ctrl`, `role`.
- `<prefix>_controllability_summary.csv`: per-well means, `trace_Wc`, largest singular value, edge count, and top-k node IDs.
- `<prefix>_controllability_metadata.json`: parameters, seed, normalization note, and version.
- `<prefix>_controllability.png`: average-vs-modal node scatter colored by role.

Sensitivity caveats: controllability is Gramian-based on a normalized functional STTC matrix. It is a graph-theoretic proxy, not a causal model of organoid stimulation. Results depend on thresholding, edge weights, disconnected nodes, and whether `kept == True` filtering is applied.

Primary references: Gu et al. (2015); Bassett and Sporns (2017); Achard and Bullmore (2007).
