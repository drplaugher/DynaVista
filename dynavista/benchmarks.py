"""
benchmarks.py - Performance benchmarking for dynavista SDDS operations.

Provides three analysis types:

    benchmark_network    - Time all four SDDS operations for one network.
    compare_to_matlab    - Compare dynavista timings against MATLAB reference CSV.
    scaling_vs_nodes     - Measure wall-clock vs. network size (Python-only).
    throughput_vs_nins   - Measure trajectories/second vs. ensemble size.

Plotting helpers:
    plot_wall_clock      - Grouped bar chart: dynavista vs. MATLAB per operation.
    plot_scaling         - Log-log scaling curve with empirical slope annotation.
    plot_throughput      - Two-panel runtime + throughput vs. nins.

MATLAB_REFERENCE contains known anchor timings from the SMATA MATLAB pipeline.
"""

from __future__ import annotations

import time

import numpy as np
import pandas as pd
from typing import TYPE_CHECKING

from .sdds_build import sdds_build
from .sdds_sim import sdds_sim, sdds_sim_noise
from .markov import stationary_distribution_sampled, bn_asparse, bn_attractor

if TYPE_CHECKING:
    from matplotlib.figure import Figure
    from .plotting import PlotConfig


# ---------------------------------------------------------------------------
# Known MATLAB anchor timings - populated from dynavista_matlab_benchmarks.csv
# condition="standard": nins=3000, nsteps=20, noise=0.01 (sim/sim_noise)
#                       nins=0, nsteps=0  (build/markov)
# ---------------------------------------------------------------------------

MATLAB_REFERENCE: dict = {
    "KLK": {
        "build": {
            "nins": 0, "nsteps": 0, "noise": 0.0,
            "n_nodes": 38, "mean_s": 0.488268, "std_s": 0.015270,
            "source": "Plaugher, MATLAB SMATA pipeline, 2024",
        },
        "sim": {
            "nins": 3000, "nsteps": 20, "noise": 0.0,
            "n_nodes": 38, "mean_s": 2.001447, "std_s": 0.027917,
            "source": "Plaugher, MATLAB SMATA pipeline, 2024",
        },
        "sim_noise": {
            "nins": 3000, "nsteps": 20, "noise": 0.01,
            "n_nodes": 38, "mean_s": 2.218497, "std_s": 0.138650,
            "source": "Plaugher, MATLAB SMATA pipeline, 2024",
        },
        # markov absent from MATLAB benchmarks for KLK (n>20) - NaN
    },
    "TLGL6": {
        "build": {
            "nins": 0, "nsteps": 0, "noise": 0.0,
            "n_nodes": 6, "mean_s": 0.182837, "std_s": 0.014880,
            "source": "Plaugher, MATLAB SMATA pipeline, 2024",
        },
        "sim": {
            "nins": 3000, "nsteps": 20, "noise": 0.0,
            "n_nodes": 6, "mean_s": 0.528700, "std_s": 0.072889,
            "source": "Plaugher, MATLAB SMATA pipeline, 2024",
        },
        "sim_noise": {
            "nins": 3000, "nsteps": 20, "noise": 0.01,
            "n_nodes": 6, "mean_s": 0.548980, "std_s": 0.096701,
            "source": "Plaugher, MATLAB SMATA pipeline, 2024",
        },
        "markov": {
            "nins": 0, "nsteps": 0, "noise": 0.0,
            "n_nodes": 6, "mean_s": 0.002928, "std_s": 0.000877,
            "source": "Plaugher, MATLAB SMATA pipeline, 2024",
        },
    },
    "PCC_large": {
        "build": {
            "nins": 0, "nsteps": 0, "noise": 0.0,
            "n_nodes": 69, "mean_s": 1.096153, "std_s": 0.073393,
            "source": "Plaugher, MATLAB SMATA pipeline, 2024",
        },
        "sim": {
            "nins": 3000, "nsteps": 20, "noise": 0.0,
            "n_nodes": 69, "mean_s": 3.519439, "std_s": 0.064923,
            "source": "Plaugher, MATLAB SMATA pipeline, 2024",
        },
        "sim_noise": {
            "nins": 3000, "nsteps": 20, "noise": 0.01,
            "n_nodes": 69, "mean_s": 3.508094, "std_s": 0.051823,
            "source": "Plaugher, MATLAB SMATA pipeline, 2024",
        },
        # markov absent from MATLAB benchmarks for PCC_large (n>20) - NaN
    },
    "PCC_small": {
        "build": {
            "nins": 0, "nsteps": 0, "noise": 0.0,
            "n_nodes": 22, "mean_s": 0.732922, "std_s": 0.006072,
            "source": "Plaugher, MATLAB SMATA pipeline, 2024",
        },
        "sim": {
            "nins": 3000, "nsteps": 20, "noise": 0.0,
            "n_nodes": 22, "mean_s": 1.324916, "std_s": 0.005879,
            "source": "Plaugher, MATLAB SMATA pipeline, 2024",
        },
        "sim_noise": {
            "nins": 3000, "nsteps": 20, "noise": 0.01,
            "n_nodes": 22, "mean_s": 1.495067, "std_s": 0.193589,
            "source": "Plaugher, MATLAB SMATA pipeline, 2024",
        },
        # markov absent from MATLAB benchmarks for PCC_small (n>20) - NaN
    },
    "TLGL_large": {
        "build": {
            "nins": 0, "nsteps": 0, "noise": 0.0,
            "n_nodes": 60, "mean_s": 1.767645, "std_s": 0.075123,
            "source": "Plaugher, MATLAB SMATA pipeline, 2024",
        },
        "sim": {
            "nins": 3000, "nsteps": 20, "noise": 0.0,
            "n_nodes": 60, "mean_s": 3.519269, "std_s": 0.020212,
            "source": "Plaugher, MATLAB SMATA pipeline, 2024",
        },
        "sim_noise": {
            "nins": 3000, "nsteps": 20, "noise": 0.01,
            "n_nodes": 60, "mean_s": 3.524439, "std_s": 0.022574,
            "source": "Plaugher, MATLAB SMATA pipeline, 2024",
        },
        # markov absent from MATLAB benchmarks for TLGL_large (n>20) - NaN
    },
}


# ---------------------------------------------------------------------------
# Private timing helper
# ---------------------------------------------------------------------------

def _time_fn(fn, n_repeats: int, *args, warmup: bool = True, **kwargs) -> dict:
    """
    Time fn(*args, **kwargs) over n_repeats runs, with an optional warmup.

    A single warmup call (discarded) is run first so that one-time setup costs
    - lookup-table construction, first-touch allocation, first-call overhead -
    do not pollute the measured times. This is what keeps sub-100 ms operations
    (e.g. build) from being dominated by first-call noise, which otherwise makes
    speedups and error bars swing wildly between runs.

    Returns
    -------
    dict with keys: median_s, mean_s, std_s, min_s, max_s, times.
    ``median_s`` is the reported headline metric (robust to outliers); the
    others are kept for detail and diagnostics.
    """
    if warmup:
        fn(*args, **kwargs)  # discarded - absorbs one-time setup costs

    times = []
    for _ in range(n_repeats):
        t0 = time.perf_counter()
        fn(*args, **kwargs)
        times.append(time.perf_counter() - t0)

    return {
        "median_s": float(np.median(times)),
        "mean_s":   float(np.mean(times)),
        "std_s":    float(np.std(times)),
        "min_s":    float(np.min(times)),
        "max_s":    float(np.max(times)),
        "times":    times,
    }

# ---------------------------------------------------------------------------
# A - benchmark_network
# ---------------------------------------------------------------------------

def benchmark_network(
    rules: list[str],
    node_names: list[str],
    nins: int,
    nsteps: int,
    noise: float,
    n_repeats: int = 5,
    seed: int = 0,
    n_jobs: int = 1,
) -> dict:
    """
    Time all four SDDS operations for one network.

    Operations timed (matching sdds_benchmark.m exactly):
        "build"      - sdds_build() alone
        "sim"        - sdds_sim() with noise=0
        "sim_noise"  - sdds_sim_noise() with g=noise
        "markov"     - exact attractor enumeration (bn_asparse + bn_attractor)
                       when feasible (p^n <= 2^20, matching MATLAB); otherwise
                       falls back to stationary_distribution_sampled(). This
                       key exists only for like-for-like MATLAB timing, not as
                       a package feature.

    Parameters
    ----------
    rules : list of str
        Network update rules (any dynavista-accepted syntax).
    node_names : list of str
        Ordered node names.
    nins : int
        Ensemble size (number of trajectories).
    nsteps : int
        Steps per trajectory.
    noise : float
        Global noise probability for sim_noise and markov.
    n_repeats : int
        Number of timing repetitions per operation (default 5).
    seed : int
        Random seed (default 0).
    n_jobs : int
        Parallel workers for sim/sim_noise (default 1).

    Returns
    -------
    dict with keys:
        "build", "sim", "sim_noise", "markov" - each a timing dict
            (mean_s, std_s, min_s, max_s, times)
        "n_nodes", "nins", "nsteps", "noise"  - run parameters
    """
    n = len(rules)
    c = 0.9 * np.ones((2, n))

    # --- build ---
    np.random.seed(seed)
    build_timing = _time_fn(sdds_build, n_repeats, rules, node_names)

    # Re-build once outside timing loop for downstream operations
    varF, nv, F = sdds_build(rules, node_names)

    # --- sim (noise=0) ---
    np.random.seed(seed)
    sim_timing = _time_fn(
        sdds_sim, n_repeats,
        F, varF, nv, 2, c, n, nsteps, nins,
        n_jobs=n_jobs,
    )

    # --- sim_noise ---
    np.random.seed(seed)
    sim_noise_timing = _time_fn(
        sdds_sim_noise, n_repeats,
        noise, F, varF, nv, 2, c, n, nsteps, nins,
        n_jobs=n_jobs,
    )

    # --- markov (apples-to-apples with MATLAB) ---
    # sdds_benchmark.m times the TLGL6 "markov" op as bnAsparse + bnAttractor
    # (exact deterministic attractor enumeration over all p^n states), and
    # reports NaN for every network with n > 20. To compare like-for-like, we
    # time dynavista's equivalent exact path (bn_asparse + bn_attractor) whenever
    # it is feasible (p^n <= 2^20, the same guard MATLAB used). For larger
    # networks there is no MATLAB counterpart, so we fall back to dynavista's
    # sampled estimator purely so the key stays populated - compare_to_matlab
    # will see MATLAB NaN there and skip the (non-)comparison.
    exact_feasible = (2 ** n) <= (2 ** 20)  # p=2 networks; matches MATLAB's n<=20 guard

    def _exact_attractor_enumeration():
        _, Avec = bn_asparse(F, varF, nv, 2)
        bn_attractor(Avec)

    np.random.seed(seed)
    if exact_feasible:
        markov_timing = _time_fn(_exact_attractor_enumeration, n_repeats)
        markov_timing["method"] = "exact_attractor_enumeration"
        markov_timing["matlab_comparable"] = True
    else:
        markov_timing = _time_fn(
            stationary_distribution_sampled, n_repeats,
            F, varF, nv, 2, node_names=node_names, nsteps=100, n_samples=nins,
        )
        markov_timing["method"] = "sampled_stationary"
        markov_timing["matlab_comparable"] = False  # MATLAB is NaN for n>20

    # --- markov_sampled (dynavista-only capability; no MATLAB equivalent) ---
    # The scalable sampled stationary/attractor estimator. MATLAB cannot run
    # this regime (the exact p^n matrix exceeds memory), so it is reported on
    # its own and never compared head-to-head against a MATLAB timing.
    np.random.seed(seed)
    markov_sampled_timing = _time_fn(
        stationary_distribution_sampled, n_repeats,
        F, varF, nv, 2, node_names=node_names, nsteps=100, n_samples=nins,
    )
    markov_sampled_timing["method"] = "sampled_stationary"
    markov_sampled_timing["matlab_comparable"] = False

    return {
        "build":     build_timing,
        "sim":       sim_timing,
        "sim_noise": sim_noise_timing,
        "markov":    markov_timing,
        "markov_sampled": markov_sampled_timing,
        "n_nodes":   n,
        "nins":      nins,
        "nsteps":    nsteps,
        "noise":     noise,
    }


# ---------------------------------------------------------------------------
# B - compare_to_matlab
# ---------------------------------------------------------------------------

def compare_to_matlab(
    networks: list[dict],
    matlab_csv: str,
) -> pd.DataFrame:
    """
    Benchmark dynavista against MATLAB timings from a reference CSV.

    Parameters
    ----------
    networks : list of dict
        Each dict must have keys:
            name, rules, node_names, nins, nsteps, noise
    matlab_csv : str or Path
        Path to CSV produced by sdds_benchmark.m.
        Required columns: network_name, condition, operation, mean_s, std_s.

    Returns
    -------
    pd.DataFrame with columns:
        network, operation, method,
        dynavista_median_s, dynavista_mean_s, dynavista_std_s,
        matlab_mean_s, matlab_std_s,
        speedup, like_for_like.
    The dynavista headline is ``dynavista_median_s`` (median of repeats, robust to
    first-call noise); ``dynavista_mean_s`` / ``dynavista_std_s`` are kept for detail.
    speedup = matlab_mean_s / dynavista_median_s.
    Networks/operations absent from matlab_csv get matlab_mean_s=NaN, speedup=NaN.
    """
    matlab_df = pd.read_csv(matlab_csv)
    # Filter to standard condition only (matching nins=3000, nsteps=20)
    matlab_df = matlab_df[matlab_df["condition"] == "standard"].copy()

    # Build lookup: (network_name, operation) - row
    matlab_index: dict[tuple[str, str], dict] = {}
    for _, row in matlab_df.iterrows():
        key = (str(row["network_name"]), str(row["operation"]))
        matlab_index[key] = row.to_dict()

    records = []
    for net in networks:
        name = net["name"]
        result = benchmark_network(
            rules=net["rules"],
            node_names=net["node_names"],
            nins=net["nins"],
            nsteps=net["nsteps"],
            noise=net["noise"],
        )
        for op in ("build", "sim", "sim_noise", "markov"):
            dynavista_row = result[op]
            dynavista_median = dynavista_row.get("median_s", dynavista_row["mean_s"])
            mat = matlab_index.get((name, op), {})
            matlab_mean = float(mat["mean_s"]) if "mean_s" in mat else float("nan")
            matlab_std  = float(mat["std_s"])  if "std_s"  in mat else float("nan")
            # NaN mean_s in CSV (e.g. markov for large networks) - treat as absent
            if np.isnan(matlab_mean):
                matlab_mean = float("nan")
                matlab_std  = float("nan")
            speedup = (matlab_mean / dynavista_median) if not np.isnan(matlab_mean) else float("nan")
            # A comparison is like-for-like unless the dynavista op explicitly
            # flags itself as not MATLAB-comparable (e.g. sampled markov, which
            # has no exact MATLAB counterpart for n > 20).
            like_for_like = bool(dynavista_row.get("matlab_comparable", True)) and not np.isnan(matlab_mean)
            records.append({
                "network":         name,
                "operation":       op,
                "method":          dynavista_row.get("method", op),
                "dynavista_median_s": dynavista_median,
                "dynavista_mean_s":   dynavista_row["mean_s"],
                "dynavista_std_s":    dynavista_row["std_s"],
                "dynavista_times_s":  list(dynavista_row.get("times", [])),
                "matlab_mean_s":   matlab_mean,
                "matlab_std_s":    matlab_std,
                "speedup":         speedup,
                "like_for_like":   like_for_like,
            })

    return pd.DataFrame(records)

# ---------------------------------------------------------------------------
# C - plot_wall_clock
# ---------------------------------------------------------------------------

def plot_wall_clock(
    df: pd.DataFrame,
    operations: list[str] = None,
    save_path: str = None,
    plot_cfg: "PlotConfig" = None,
) -> "Figure":
    """
    Grouped bar chart: dynavista vs. MATLAB wall-clock time per operation.

    Bars are colored by tool (dynavista vs. MATLAB) so the legend matches the bars
    exactly. Y-axis is log scale. Error bars (± std over repeats) are shown for
    both tools and clipped so the lower whisker never underflows on the log
    axis. Speedup is annotated above each like-for-like pair; a value below 1×
    (dynavista slower) is shown as "N× slower".

    One group per network; within each group, one dynavista/MATLAB pair per
    operation. Operations with no MATLAB counterpart (e.g. sampled markov on
    large networks) show the dynavista bar alone, with no speedup.

    Parameters
    ----------
    df : pd.DataFrame
        Output of compare_to_matlab() (must include dynavista_median_s).
    operations : list of str, optional
        Which operations to include (default: all four).
    save_path : str, optional
        File path to save figure (overridden by plot_cfg.save_path).
    plot_cfg : PlotConfig, optional
        Style configuration.

    Returns
    -------
    matplotlib.figure.Figure
    """
    import matplotlib.pyplot as plt
    import matplotlib.patches as mpatches

    if operations is None:
        operations = ["build", "sim", "sim_noise", "markov"]

    try:
        from .plotting import _resolve_cfg
        cfg = _resolve_cfg(plot_cfg, save_path=save_path)
    except ImportError:
        cfg = None

    # dynavista median is the headline; fall back to mean for old frames
    height_col = "dynavista_median_s" if "dynavista_median_s" in df.columns else "dynavista_mean_s"

    DYNAVISTA_COLOR = "#2C7FB8"   # blue
    MATLAB_COLOR = "#969696"   # grey

    networks = df["network"].unique().tolist()
    n_nets = len(networks)

    figsize = (cfg.figsize if cfg and cfg.figsize else (max(10, n_nets * 2.6), 6))
    fig, ax = plt.subplots(figsize=figsize)

    fs = cfg.fontsize if cfg and cfg.fontsize else 11
    bar_w      = 0.40
    pair_gap   = 0.30   # gap between successive op pairs within a group
    group_gap  = 1.10   # gap between network groups

    def _clip_err(height, std):
        """Asymmetric yerr so the lower whisker stays positive on a log axis."""
        if std is None or np.isnan(std):
            return None
        lower = min(std, height * 0.9)
        return np.array([[lower], [std]])

    x = 0.0
    op_tick_pos, op_tick_lab = [], []
    group_spans = []  # (network, x_start, x_end)

    for net in networks:
        net_df = df[df["network"] == net]
        g_start = x

        for op in operations:
            row = net_df[net_df["operation"] == op]
            if row.empty:
                continue
            row = row.iloc[0]

            d_h   = row[height_col]
            d_std = row.get("dynavista_std_s", np.nan)
            m_h   = row["matlab_mean_s"]
            m_std = row.get("matlab_std_s", np.nan)
            speedup = row["speedup"]
            like = bool(row.get("like_for_like", not np.isnan(m_h)))

            x_d = x
            ax.bar(x_d, d_h, width=bar_w, color=DYNAVISTA_COLOR,
                   yerr=_clip_err(d_h, d_std), capsize=3, ecolor="#333333")

            has_matlab = not np.isnan(m_h)
            if has_matlab:
                x_m = x + bar_w
                ax.bar(x_m, m_h, width=bar_w, color=MATLAB_COLOR,
                       yerr=_clip_err(m_h, m_std), capsize=3, ecolor="#333333")
                pair_center = (x_d + x_m) / 2
                # speedup annotation for like-for-like comparisons only
                if like and not np.isnan(speedup):
                    top = max(d_h, m_h) * 1.25
                    if speedup >= 1:
                        txt = f"{speedup:.1f}\u00d7"
                    else:
                        txt = f"{1.0 / speedup:.1f}\u00d7 slower"
                    ax.text(pair_center, top, txt, ha="center", va="bottom",
                            fontsize=fs - 2, fontweight="bold", color="#333333")
                x += 2 * bar_w + pair_gap
            else:
                pair_center = x_d + bar_w / 2
                x += bar_w + pair_gap

            op_tick_pos.append(pair_center)
            op_tick_lab.append(op)

        # trim the trailing pair_gap that was added after the last op
        x -= pair_gap
        group_spans.append((net, g_start, x))
        x += group_gap

    ax.set_yscale("log")
    ax.set_xticks(op_tick_pos)
    ax.set_xticklabels(op_tick_lab, rotation=40, ha="right", fontsize=fs - 2)
    ax.set_ylabel("Wall-clock time (s)  \u2014  log scale", fontsize=fs)
    ax.set_title(
        cfg.title if cfg and cfg.title else "dynavista vs. MATLAB: wall-clock comparison",
        fontsize=fs + 1,
    )
    ax.set_xlim(-0.6, x - group_gap + 0.6)

    # Second label tier: network names centered under each group
    for net, xs, xe in group_spans:
        ax.text((xs + xe) / 2, -0.14, net, transform=ax.get_xaxis_transform(),
                ha="center", va="top", fontsize=fs, fontweight="bold")

    # Legend matches the bars exactly (two solid colors)
    handles = [
        mpatches.Patch(color=DYNAVISTA_COLOR, label="dynavista (median)"),
        mpatches.Patch(color=MATLAB_COLOR, label="MATLAB"),
    ]
    ax.legend(handles=handles, loc="upper left", fontsize=fs - 1, framealpha=0.9)

    fig.subplots_adjust(bottom=0.22)
    _save_figure(fig, cfg, save_path)
    _show_figure(fig, cfg)
    return fig

# ---------------------------------------------------------------------------
# D - scaling_vs_nodes
# ---------------------------------------------------------------------------

def _make_random_network(n: int, seed: int = 0) -> tuple[list[str], list[str]]:
    """
    Generate a synthetic random Boolean network with n nodes.

    Each node i depends on min(3, n) randomly chosen other nodes
    with a random Boolean truth table.
    """
    rng = np.random.default_rng(seed)
    node_names = [f"N{i+1}" for i in range(n)]
    n_inputs = min(3, n)
    rules = []

    for i in range(n):
        # Choose n_inputs distinct inputs (may include self)
        candidates = [j for j in range(n) if j != i]
        if len(candidates) < n_inputs:
            candidates = list(range(n))
        chosen = rng.choice(candidates, size=n_inputs, replace=False)

        # Random truth table: 2^n_inputs outputs
        tt = rng.integers(0, 2, size=2 ** n_inputs)

        # Build rule as polynomial GF(2) expression
        # Represent using xi variable names (1-indexed)
        input_vars = [f"x{j+1}" for j in sorted(chosen)]
        terms = []
        for row_idx in range(2 ** n_inputs):
            if tt[row_idx] == 1:
                state = dec2multistate_local(row_idx, 2, n_inputs)
                # Minterm: product of xi or (xi+1) for each input
                factors = []
                for k, var in enumerate(input_vars):
                    if state[k] == 1:
                        factors.append(var)
                    else:
                        factors.append(f"({var}+1)")
                if factors:
                    terms.append("*".join(factors))
                else:
                    terms.append("1")
        rule = "+".join(terms) if terms else "0"
        rules.append(rule)

    return rules, node_names


def dec2multistate_local(decimal: int, p: int, n: int) -> list[int]:
    """Local dec2multistate to avoid circular import in synthetic network gen."""
    if n == 0:
        return []
    result = []
    val = decimal
    for _ in range(n):
        result.append(val % p)
        val //= p
    return result


def scaling_vs_nodes(
    n_list: list[int],
    nins: int,
    nsteps: int,
    noise: float,
    n_repeats: int = 3,
    operations: list[str] = None,
    seed: int = 0,
) -> pd.DataFrame:
    """
    Measure wall-clock time vs. network size using synthetic random networks.

    Each network has n nodes; each node depends on min(3, n) randomly
    chosen inputs with a random Boolean truth table.

    NOTE: Synthetic networks only - no MATLAB comparison is possible here.

    Parameters
    ----------
    n_list : list of int
        Network sizes to test.
    nins : int
        Ensemble size (trajectories per run).
    nsteps : int
        Steps per trajectory.
    noise : float
        Global noise probability (0 = no noise).
    n_repeats : int
        Timing repetitions per (network, operation) pair (default 3).
    operations : list of str, optional
        Which operations to time. Default: ["sim", "sim_noise"].
    seed : int
        Base random seed (default 0).

    Returns
    -------
    pd.DataFrame with columns: n_nodes, operation, mean_s, std_s
    """
    if operations is None:
        operations = ["sim", "sim_noise"]

    records = []
    for n in n_list:
        rules, node_names = _make_random_network(n, seed=seed + n)
        varF, nv, F = sdds_build(rules, node_names)
        c = 0.9 * np.ones((2, n))

        for op in operations:
            np.random.seed(seed)
            if op == "sim":
                timing = _time_fn(sdds_sim, n_repeats,
                                  F, varF, nv, 2, c, n, nsteps, nins)
            elif op == "sim_noise":
                timing = _time_fn(sdds_sim_noise, n_repeats,
                                  noise if noise > 0 else 0.01,
                                  F, varF, nv, 2, c, n, nsteps, nins)
            elif op == "build":
                timing = _time_fn(sdds_build, n_repeats, rules, node_names)
            elif op == "markov":
                timing = _time_fn(
                    stationary_distribution_sampled, n_repeats,
                    F, varF, nv, 2,
                    node_names=node_names,
                    nsteps=100,
                    n_samples=nins,
                )
            else:
                raise ValueError(f"Unknown operation: {op!r}")

            records.append({
                "n_nodes":   n,
                "operation": op,
                "median_s":  timing["median_s"],
                "mean_s":    timing["mean_s"],
                "std_s":     timing["std_s"],
                "times_s":   list(timing.get("times", [])),
            })

    return pd.DataFrame(records)


def plot_scaling(
    df: pd.DataFrame,
    real_networks: dict = None,
    save_path: str = None,
    plot_cfg: "PlotConfig" = None,
) -> "Figure":
    """
    Log-log plot of wall-clock time vs. network size.

    One line per operation, annotated with its empirical log-log slope. A grey
    reference line shows ideal linear (slope=1) scaling, anchored to the first
    data point. Vertical markers flag the real validated network sizes, labelled
    along the bottom so they never collide with the legend.

    Note: interpret the slope only when nins is large enough that compute
    dominates call overhead (nins >= ~3000); at small nins the curve is
    overhead-bound and looks artificially flat.

    Parameters
    ----------
    df : pd.DataFrame
        Output of scaling_vs_nodes() (uses median_s when present).
    real_networks : dict, optional
        Mapping of {network_name: n_nodes} for vertical reference lines.
    save_path : str, optional
        File path to save figure (overridden by plot_cfg.save_path).
    plot_cfg : PlotConfig, optional
        Style configuration.

    Returns
    -------
    matplotlib.figure.Figure
    """
    import matplotlib.pyplot as plt

    if real_networks is None:
        real_networks = {
            "TLGL6": 6, "PCC_small": 22, "KLK": 38,
            "TLGL_large": 60, "PCC_large": 69,
        }

    try:
        from .plotting import _resolve_cfg
        cfg = _resolve_cfg(plot_cfg, save_path=save_path)
    except ImportError:
        cfg = None

    time_col = "median_s" if "median_s" in df.columns else "mean_s"
    colors = ["#2C7FB8", "#E6550D", "#31A354", "#756BB1"]
    lw = cfg.linewidth if cfg and cfg.linewidth else 2.0
    fs = cfg.fontsize  if cfg and cfg.fontsize  else 11

    figsize = cfg.figsize if cfg and cfg.figsize else (7.5, 5.5)
    fig, ax = plt.subplots(figsize=figsize)

    all_n = df["n_nodes"].values.astype(float)
    n_min, n_max = all_n.min(), all_n.max()

    operations = df["operation"].unique().tolist()
    for i, op in enumerate(operations):
        sub = df[df["operation"] == op].sort_values("n_nodes")
        n_arr = sub["n_nodes"].values.astype(float)
        t_arr = sub[time_col].values
        slope, _ = np.polyfit(np.log(n_arr), np.log(t_arr), 1)
        c = colors[i % len(colors)]
        ax.plot(n_arr, t_arr, "o-", color=c, linewidth=lw,
                label=f"{op}  (slope \u2248 {slope:.2f})")
        ax.fill_between(
            n_arr,
            np.maximum(t_arr - sub["std_s"].values, 1e-9),
            t_arr + sub["std_s"].values,
            color=c, alpha=0.15,
        )

    # Reference: ideal linear scaling (slope=1), anchored to the first point
    sub0 = df[df["operation"] == operations[0]].sort_values("n_nodes")
    n0 = float(sub0["n_nodes"].values[0])
    t0 = float(sub0[time_col].values[0])
    ref_n = np.array([n_min, n_max])
    ref_t = t0 * (ref_n / n0)
    ax.plot(ref_n, ref_t, "--", color="grey", linewidth=1.0, zorder=0,
            label="linear (slope = 1)")

    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("Network size (nodes)", fontsize=fs)
    ax.set_ylabel("Wall-clock time (s)  \u2014  median", fontsize=fs)
    ax.set_title(
        cfg.title if cfg and cfg.title else "dynavista: scaling vs. network size",
        fontsize=fs + 1,
    )

    # Vertical markers labelled along the bottom (rotated), out of the legend's way
    y_lo = ax.get_ylim()[0]
    for net_name, n_nodes in real_networks.items():
        ax.axvline(n_nodes, color="lightgrey", linestyle=":", linewidth=1.0, zorder=0)
        ax.text(n_nodes, y_lo * 1.05, net_name, rotation=90,
                va="bottom", ha="center", fontsize=fs - 4, color="grey")

    ax.legend(fontsize=fs - 1, loc="lower right", framealpha=0.9)
    fig.tight_layout()
    _save_figure(fig, cfg, save_path)
    _show_figure(fig, cfg)
    return fig

# ---------------------------------------------------------------------------
# E - throughput_vs_nins
# ---------------------------------------------------------------------------

def throughput_vs_nins(
    rules: list[str],
    node_names: list[str],
    nins_list: list[int],
    nsteps: int,
    noise: float,
    n_repeats: int = 3,
    seed: int = 0,
) -> pd.DataFrame:
    """
    Measure simulation throughput vs. ensemble size.

    Times sim and sim_noise across a range of nins values and computes
    trajectories per second for each.

    Parameters
    ----------
    rules : list of str
        Network update rules.
    node_names : list of str
        Ordered node names.
    nins_list : list of int
        Ensemble sizes to sweep.
    nsteps : int
        Steps per trajectory.
    noise : float
        Global noise probability for sim_noise.
    n_repeats : int
        Timing repetitions per (nins, operation) pair (default 3).
    seed : int
        Random seed (default 0).

    Returns
    -------
    pd.DataFrame with columns:
        nins, operation, mean_s, std_s, trajectories_per_second
    """
    n = len(rules)
    c = 0.9 * np.ones((2, n))
    varF, nv, F = sdds_build(rules, node_names)

    records = []
    for nins in nins_list:
        for op in ("sim", "sim_noise"):
            np.random.seed(seed)
            if op == "sim":
                timing = _time_fn(sdds_sim, n_repeats,
                                  F, varF, nv, 2, c, n, nsteps, nins)
            else:
                timing = _time_fn(sdds_sim_noise, n_repeats,
                                  noise if noise > 0 else 0.01,
                                  F, varF, nv, 2, c, n, nsteps, nins)
            tps = nins / timing["median_s"]
            records.append({
                "nins":                   nins,
                "operation":              op,
                "median_s":               timing["median_s"],
                "mean_s":                 timing["mean_s"],
                "std_s":                  timing["std_s"],
                "times_s":                list(timing.get("times", [])),
                "trajectories_per_second": tps,
            })

    return pd.DataFrame(records)


def plot_throughput(
    df: pd.DataFrame,
    save_path: str = None,
    plot_cfg: "PlotConfig" = None,
) -> "Figure":
    """
    Two-panel figure: runtime (s) vs. nins (left) and trajectories/second vs.
    nins (right).

    Because sdds_sim runtime is linear in the ensemble size, throughput is
    expected to be ~constant; the right panel annotates the mean level and uses
    a padded y-range so ordinary timing jitter does not read as a dip.

    Parameters
    ----------
    df : pd.DataFrame
        Output of throughput_vs_nins() (uses median_s when present).
    save_path : str, optional
        File path to save figure (overridden by plot_cfg.save_path).
    plot_cfg : PlotConfig, optional
        Style configuration.

    Returns
    -------
    matplotlib.figure.Figure
    """
    import matplotlib.pyplot as plt

    try:
        from .plotting import _resolve_cfg
        cfg = _resolve_cfg(plot_cfg, save_path=save_path)
    except ImportError:
        cfg = None

    time_col = "median_s" if "median_s" in df.columns else "mean_s"
    colors = ["#2C7FB8", "#E6550D", "#31A354", "#756BB1"]
    lw = cfg.linewidth if cfg and cfg.linewidth else 2.0
    fs = cfg.fontsize  if cfg and cfg.fontsize  else 11

    figsize = cfg.figsize if cfg and cfg.figsize else (11, 4.5)
    fig, (ax_rt, ax_tp) = plt.subplots(1, 2, figsize=figsize)

    operations = df["operation"].unique().tolist()
    all_tps = []
    for i, op in enumerate(operations):
        sub = df[df["operation"] == op].sort_values("nins")
        nins_arr = sub["nins"].values
        t_arr    = sub[time_col].values
        tps_arr  = sub["trajectories_per_second"].values
        std_arr  = sub["std_s"].values
        all_tps.append(tps_arr)
        c = colors[i % len(colors)]
        ax_rt.plot(nins_arr, t_arr, "o-", color=c, linewidth=lw, label=op)
        ax_rt.fill_between(nins_arr, np.maximum(t_arr - std_arr, 0), t_arr + std_arr,
                           color=c, alpha=0.15)
        ax_tp.plot(nins_arr, tps_arr, "o-", color=c, linewidth=lw, label=op)

    # Throughput is ~constant (linear runtime): annotate the mean and pad the axis
    tps_all = np.concatenate(all_tps)
    mean_tps = float(np.mean(tps_all))
    lo, hi = float(tps_all.min()), float(tps_all.max())
    ax_tp.axhline(mean_tps, color="grey", linestyle="--", linewidth=1.0, zorder=0)
    ax_tp.text(0.98, 0.06,
               f"\u2248 constant ({mean_tps:,.0f} traj/s)\nlinear runtime scaling",
               transform=ax_tp.transAxes, ha="right", va="bottom",
               fontsize=fs - 2, color="grey")
    pad = max((hi - lo) * 2.0, mean_tps * 0.06)
    ax_tp.set_ylim(lo - pad, hi + pad)

    for ax, ylabel, title in [
        (ax_rt, "Wall-clock time (s)", "Runtime vs. ensemble size"),
        (ax_tp, "Trajectories / second", "Throughput vs. ensemble size"),
    ]:
        ax.set_xlabel("nins (ensemble size)", fontsize=fs)
        ax.set_ylabel(ylabel, fontsize=fs)
        ax.set_title(title, fontsize=fs)
        ax.legend(fontsize=fs - 1)

    main_title = cfg.title if cfg and cfg.title else "dynavista simulation throughput"
    fig.suptitle(main_title, fontsize=fs + 1, y=1.02)
    fig.tight_layout()
    _save_figure(fig, cfg, save_path)
    _show_figure(fig, cfg)
    return fig

# ---------------------------------------------------------------------------
# Shared figure helpers
# ---------------------------------------------------------------------------

def _save_figure(fig, cfg, fallback_save_path):
    """Save figure if a path is set, using PlotConfig format if available."""
    from pathlib import Path

    save_path = None
    fmt = "png"
    dpi = 300

    if cfg is not None:
        if cfg.save_path is not None:
            save_path = cfg.save_path
        fmt = getattr(cfg, "save_format", "png") or "png"
        dpi = getattr(cfg, "dpi", 300) or 300
    if save_path is None and fallback_save_path is not None:
        save_path = fallback_save_path

    if save_path is not None:
        out = Path(save_path).with_suffix("." + fmt)
        out.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(out, dpi=dpi, bbox_inches="tight")


def _show_figure(fig, cfg):
    """Call plt.show() only when cfg.show is True (default) and not in CI."""
    import matplotlib.pyplot as plt

    show = True
    if cfg is not None:
        show = getattr(cfg, "show", True)
    if show:
        plt.show()
