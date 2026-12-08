# Cartography, Hub Score, And Small-World Metrics

## 1. Cartography Roles R1-R7

- Definition: node-cartography roles are assigned from participation coefficient `P` and within-module degree z-score `Z` using the Guimera and Amaral 2005 thresholds already embedded in the skill.
- Thresholds: non-hubs have `Z < 2.5` and are split into R1/R2/R3/R4 by `P <= 0.05`, `<= 0.62`, `<= 0.80`, or above `0.80`; hubs have `Z >= 2.5` and are split into R5/R6/R7 by `P <= 0.30`, `<= 0.75`, or above `0.75`.
- Palette: R1 `#8c8c8c`, R2 `#b58900`, R3 `#268bd2`, R4 `#6c71c4`, R5 `#859900`, R6 `#dc322f`, R7 `#d33682`, with `unassigned` shown as `#c7c7c7`.
- Why it matters: the role labels summarize whether a node is locally specialized, connector-like, or hub-like in a way that can be compared across DIVs and wells.

## 2. Hub Score

- Definition: `hub_score` counts how many of four within-graph percentile-rank features place a node in the top 10%: `strength`, `betweenness`, `local_efficiency`, and `participation_coef_norm`.
- Rule: a node is marked `hub_flag = True` when `hub_score >= 3`, matching the Schroeter et al. / MEA-NAP convention for robust multi-feature hub calling.
- Interpretation: this is stricter than any single centrality threshold, so it tends to highlight electrodes that are consistently prominent rather than only extreme on one metric.

## 3. Small-World Sigma

- Definition: `small_world_sigma = (C / C_rand) / (L / L_rand)`, where `C` and `L` are observed mean clustering and characteristic path length, and `C_rand` / `L_rand` are averages across random null graphs from `bct.randmio_und`.
- Defaults: the skill uses `K = 10` null networks and `niter = 10` rewiring iterations per graph by default.
- Meaning: values above `1` are the classic small-world direction because clustering stays high relative to random while path length remains comparatively short.

## 4. Small-World Omega

- Definition: `small_world_omega = (L_rand / L) - (C / C_latt)`, where `C_latt` is the mean clustering of lattice-like nulls from `bct.latmio_und`.
- Range: typically interpreted on about `-1 .. +1`, with values near `0` closest to small-world organization, negative values more lattice-like, and positive values more random-like.
- Gotcha: when rewired nulls fail or the graph is too small/disconnected, the skill writes `NaN` and adds `small_world_failed` to `qc_reason`.

## 5. Role Proportions

- Long form: one row per `(recording_id, div, well, method, role)` with `count`, `proportion`, `count_active`, `frac_unassigned`, and `qc_reason`.
- Wide form: one row per `(recording_id, div, well, method)` with `prop_R1_...` through `prop_R7_...`, plus `frac_unassigned` and `count_active`.
- Why `unassigned` is separate: it is a transparency/QC bucket rather than a formal Guimera-Amaral role, so it is excluded from the main role-proportion totals but retained as `frac_unassigned`.

## 6. Spatial Vs Circular Plots

- Spatial plots: use plate-layout electrode coordinates, so they are best when you care about where role-colored nodes sit inside the well and how edges span the physical array.
- Circular plots: reorder nodes by role and within-module z-score, so they are best for visually comparing modular organization and connector structure across DIV small multiples.

## References

- Guimera R, Amaral LAN. 2005. Functional cartography of complex metabolic networks. *Nature*.
- Humphries MD, Gurney K. 2008. Network ‘small-world-ness’: a quantitative method for determining canonical network equivalence. *PLoS One*.
- Schroeter MS, Charlesworth P, Kitzbichler MG, Paulsen O, Bullmore ET. 2015. Emergence of rich-club topology and coordinated dynamics in development of hippocampal functional networks in vitro. *J Neurosci*.
- Telesford QK, Joyce KE, Hayasaka S, Burdette JH, Laurienti PJ. 2011. The ubiquity of small-world networks. *Brain Connectivity*.

## Canonical commands

MEA-NAP Figure 4–style node-cartography outputs: role proportions, role-trajectory panel, spatial role-colored networks, and per-well circular small multiples across DIVs.

```bash
python scripts/build_cartography_role_proportions.py `
  --node-metrics "path\\to\\maturation_node_metrics_longitudinal.csv" `
  --output-dir "path\\to\\network_metrics_longitudinal" `
  --prefix "maturation"

python scripts/plot_cartography_role_trajectory.py `
  --proportions-csv "path\\to\\network_metrics_longitudinal\\maturation_cartography_role_proportions_long.csv" `
  --output-dir "path\\to\\plots\\cartography" `
  --prefix "maturation"

python scripts/plot_cartography_spatial_network.py `
  --connectivity-csv "path\\to\\connectivity\\maturation_connectivity_all.csv" `
  --node-metrics "path\\to\\network_metrics_longitudinal\\maturation_node_metrics_longitudinal.csv" `
  --output-dir "path\\to\\plots\\cartography\\spatial" `
  --prefix "maturation"

python scripts/plot_cartography_circular.py `
  --connectivity-csv "path\\to\\connectivity\\maturation_connectivity_all.csv" `
  --node-metrics "path\\to\\network_metrics_longitudinal\\maturation_node_metrics_longitudinal.csv" `
  --output-dir "path\\to\\plots\\cartography\\circular" `
  --prefix "maturation"
```

## Primary outputs

- `<prefix>_cartography_role_proportions_long.csv`
- `<prefix>_cartography_role_proportions_wide.csv`
- `<prefix>_<method>_cartography_role_trajectory.png`
- `<prefix>_<method>_cartography_role_trajectory.svg`
- `<prefix>_<method>_cartography_role_trajectory_stats.csv`
- `<prefix>_<recording>_<well>_<method>_cartography_spatial.png`
- `<prefix>_<well>_<method>_cartography_circular.png`
