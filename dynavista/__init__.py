"""
dynavista - Stochastic Discrete Dynamical Systems Simulator
=========================================================

A Python implementation of the SDDS (Stochastic Descrete Dynamical Systems)
framework for Boolean and multi-state network simulation, control, and analysis.

Based on the MATLAB SMATA pipeline (Daniel Plaugher, 2022) and the BNPBN
toolbox (Shmulevich, Aguilar, Murrugarra).

Quick Start
-----------
>>> from dynavista import sdds_build, simulate, plot_simulation
>>> import numpy as np
>>>
>>> node_names = ["A", "B", "C"]
>>> rules = ["C", "A", "A OR B"]
>>>
>>> varF, nv, F = sdds_build(rules, node_names, p=2)
>>> c = 0.9 * np.ones((2, len(node_names)))
>>> Y, My = simulate(F, varF, nv, p=2, c=c, nsteps=20, nins=1000)
>>> plot_simulation(Y, node_names)
"""

# -- Core build ----------------------------------------------------------------
from .sdds_build import sdds_build

# -- State update --------------------------------------------------------------
from .sdds_next_state import sdds_next_state, bn_next_state

# -- Single trajectory ---------------------------------------------------------
from .sdds_run import sdds_run, sdds_run_noise

# -- Ensemble simulation -------------------------------------------------------
from .sdds_sim import sdds_sim, sdds_sim_noise, simulate

# -- Mutations and controls ----------------------------------------------------
from .truth_table_mutations import (
    SDDS,                          # model object: bundles F, nv, varF, p, node_names
    fix_node, fix_edge,            # primary API: node / edge control (by number or name)
    fix_nodes,                     # legacy: direct F column overwrite (several nodes)
    delete_node, delete_edge,      # structural: truth table rewiring
    apply_mutations,               # batch mixed mutations
)

# -- Attractor search ----------------------------------------------------------
from .attr_search import attr_search, load_attractors_csv, summarize_attractors

# -- Markov chain analysis -----------------------------------------------------
from .markov import (
    bn_asparse, bn_attractor,
    multistate_A, google_matrix, stationary_distribution,
    stationary_distribution_sampled,
    get_attractor_states, basin_sizes,
)

# -- Mutation sweeps -----------------------------------------------------------
from .sweep import (
    sweep_single_nodes,
    sweep_combinations,
    sweep_pairwise,
    compute_delta,
    plot_sweep_heatmap,
    plot_sweep_ranked,
)

# -- Network format parsers ----------------------------------------------------
from .parsers import (
    parse_boolnet,
    parse_booleannet,
    parse_rules_txt,
    parse_adjacency_csv,
    parse_truth_table_csv,
    parse_network,
)

# -- Plotting ------------------------------------------------------------------
from .plotting import (
    PlotConfig,
    plot_simulation,
    plot_endpoint_bar,
    plot_attractor_basins,
    plot_stationary_distribution,
    set_publication_style,
)

# -- Benchmarks ----------------------------------------------------------------
from .benchmarks import (
    benchmark_network,
    compare_to_matlab,
    scaling_vs_nodes,
    throughput_vs_nins,
    MATLAB_REFERENCE,
)

# -- Utilities -----------------------------------------------------------------
from .utils import dec2multistate, multistate2dec

# -- Config pipeline -----------------------------------------------------------
from .config import run_from_config, load_config

try:
    from importlib.metadata import version as _version
    __version__ = _version("dynavista")
except Exception:
    __version__ = "0.7.0"  # fallback if not installed via pip
__author__ = "Daniel Plaugher"

__all__ = [
    # Build
    "sdds_build",
    # Step / run
    "sdds_next_state", "bn_next_state",
    "sdds_run", "sdds_run_noise",
    # Simulate
    "sdds_sim", "sdds_sim_noise", "simulate",
    # Mutations
    "SDDS", "fix_node", "fix_edge", "fix_nodes",
    "delete_node", "delete_edge", "apply_mutations",
    # Attractor search
    "attr_search", "load_attractors_csv", "summarize_attractors",
    # Markov
    "bn_asparse", "bn_attractor", "multistate_A",
    "google_matrix", "stationary_distribution", "stationary_distribution_sampled",
    "get_attractor_states", "basin_sizes",
    # Sweeps
    "sweep_single_nodes", "sweep_combinations", "sweep_pairwise",
    "compute_delta", "plot_sweep_heatmap", "plot_sweep_ranked",
    # Parsers
    "parse_boolnet", "parse_booleannet", "parse_rules_txt",
    "parse_adjacency_csv", "parse_truth_table_csv", "parse_network",
    # Plotting
    "PlotConfig",
    "plot_simulation", "plot_endpoint_bar",
    "plot_attractor_basins", "plot_stationary_distribution",
    "set_publication_style",
    # Benchmarks
    "benchmark_network", "compare_to_matlab",
    "scaling_vs_nodes", "throughput_vs_nins",
    "MATLAB_REFERENCE",
    # Utils
    "dec2multistate", "multistate2dec",
    # Config
    "run_from_config", "load_config",
]
