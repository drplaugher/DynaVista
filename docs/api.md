# API reference

Every entry below is rendered directly from the docstring of the corresponding
function or class in the `dynavista` source, using the
[mkdocstrings](https://mkdocstrings.github.io/) plugin. Because the page is
generated from the code itself, it always matches the installed version.

To browse it locally:

```bash
pip install -e ".[docs]"   # installs mkdocs, mkdocs-material, mkdocstrings
mkdocs serve               # then open http://127.0.0.1:8000
```

All names below are importable directly from the top-level package, e.g.
`from dynavista import simulate`.

---

## Build

::: dynavista.sdds_build

## State update

::: dynavista.sdds_next_state
::: dynavista.bn_next_state

## Single trajectory

::: dynavista.sdds_run
::: dynavista.sdds_run_noise

## Ensemble simulation

::: dynavista.simulate
::: dynavista.sdds_sim
::: dynavista.sdds_sim_noise

## Mutations and controls

Simulated "controls" here means node-fixing perturbations — knockouts and
overexpression — not control *theory*. See the note in
[Tutorials](tutorials.md#a-note-on-controls).

::: dynavista.fix_node
::: dynavista.fix_nodes
::: dynavista.delete_node
::: dynavista.delete_edge
::: dynavista.apply_mutations

## Attractor search

::: dynavista.attr_search
::: dynavista.load_attractors_csv
::: dynavista.summarize_attractors
::: dynavista.bn_asparse
::: dynavista.bn_attractor
::: dynavista.get_attractor_states

## Markov chain analysis

::: dynavista.multistate_A
::: dynavista.google_matrix
::: dynavista.stationary_distribution
::: dynavista.stationary_distribution_sampled
::: dynavista.basin_sizes

## Mutation sweeps

::: dynavista.sweep_single_nodes
::: dynavista.sweep_pairwise
::: dynavista.sweep_combinations
::: dynavista.compute_delta
::: dynavista.plot_sweep_heatmap
::: dynavista.plot_sweep_ranked

## Network format parsers

::: dynavista.parse_network
::: dynavista.parse_boolnet
::: dynavista.parse_booleannet
::: dynavista.parse_rules_txt
::: dynavista.parse_adjacency_csv
::: dynavista.parse_truth_table_csv

## Plotting

::: dynavista.PlotConfig
::: dynavista.plot_simulation
::: dynavista.plot_endpoint_bar
::: dynavista.plot_attractor_basins
::: dynavista.plot_stationary_distribution
::: dynavista.set_publication_style

## Benchmarking

::: dynavista.benchmark_network
::: dynavista.compare_to_matlab
::: dynavista.scaling_vs_nodes
::: dynavista.throughput_vs_nins

## Configuration pipeline

::: dynavista.run_from_config
::: dynavista.load_config

## Utilities

::: dynavista.dec2multistate
::: dynavista.multistate2dec
