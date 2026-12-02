"""
sweep.py - Perturbation screens: compare phenotype outputs across mutation conditions.

WHAT THIS MODULE DOES
---------------------
A sweep runs SDDS *simulations* under fixed-node perturbations (knockouts,
overexpressions, or combinatorial mutations) and reads the time-averaged or
final-timepoint expression frequency of user-specified phenotype nodes.

It answers the question:
    "How does fixing node X at 0 or 1 change the frequency of phenotype Y
     at the end of the simulation?"

This is a *phenotype perturbation screen*, not an attractor analysis.
Results reflect stochastic SDDS dynamics including noise - they are
endpoint frequencies across an ensemble of random initializations,
not basin sizes or attractor probabilities.

For stationary distributions of large networks, see markov.py
(stationary_distribution_sampled). To *compute* attractors/fixed points
from a network's rules, use pystablemotifs (see the attr_search.py
section of the README).

WORKFLOW
--------
1. Define phenotype output nodes (e.g. Cell_Death, CC_Survival).
2. Run sweep_single_nodes() - screens every node at values [0, 1].
   Returns a DataFrame: one row per (node, value) condition + wildtype.
3. Call compute_delta() to get change from wildtype per phenotype.
4. Visualize with plot_sweep_heatmap() or plot_sweep_ranked().

ANALOGY TO ORIGINAL MATLAB CODE
--------------------------------
In DP_KLK.m, each mutant condition was a manually written block that
re-ran the simulation with f(i) = const before calling SDDS_sim.
sweep_single_nodes() automates all of those blocks in one call.

FUNCTIONS
---------
sweep_single_nodes   - all single-node knockouts and overexpressions
sweep_combinations   - user-defined multi-node mutation sets
sweep_pairwise       - all double-mutant combinations
compute_delta        - difference from wildtype per phenotype
plot_sweep_heatmap   - heatmap of delta values (publication-ready)
plot_sweep_ranked    - ranked bar chart for one phenotype
"""

from __future__ import annotations

import itertools
from typing import Optional, TYPE_CHECKING

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors

if TYPE_CHECKING:  # for annotations only; Path is imported locally at runtime
    from pathlib import Path

from .sdds_sim import simulate
from .truth_table_mutations import fix_node, fix_nodes
from .utils import unpack_model


# ---------------------------------------------------------------------------
# Single-node sweep
# ---------------------------------------------------------------------------

def sweep_single_nodes(
    F,
    varF: np.ndarray = None,
    nv: np.ndarray = None,
    p: int = None,
    c: np.ndarray = None,
    node_names: list[str] = None,
    phenotype_nodes: list[int] = None,
    phenotype_labels: Optional[list[str]] = None,
    nsteps: int = 20,
    nins: int = 1000,
    noise: float = 0.0,
    values: list[int] = None,
    nodes_to_sweep: Optional[list[int]] = None,
    n_jobs: int = 1,
    seed: Optional[int] = None,
    verbose: bool = True,
    save_csv: bool = False,
    csv_path: "str | Path | None" = None,
) -> pd.DataFrame:
    """
    Screen all single-node perturbations and compare to wildtype.

    For each node, simulates the network with that node fixed at each
    value in `values` (default [0, 1] for Boolean). Returns a DataFrame
    of phenotype endpoint reads for every condition.

    Parameters
    ----------
    F : np.ndarray
        Wildtype truth table from sdds_build.
    varF : np.ndarray
        Variable index matrix from sdds_build.
    nv : np.ndarray
        Number of inputs per node.
    p : int
        Number of discrete states.
    c : np.ndarray, shape (2, n)
        Propensity matrix.
    node_names : list of str
        Node names in order (node_names[0] = x1).
    phenotype_nodes : list of int
        1-indexed nodes to track as phenotype readouts.
    phenotype_labels : list of str, optional
        Display names for phenotype nodes. Defaults to node_names lookup.
    nsteps : int
        Steps per simulation.
    nins : int
        Initializations per condition.
    noise : float
        Global noise probability.
    values : list of int, optional
        Values to fix each node at. Default [0, 1] for Boolean.
    nodes_to_sweep : list of int, optional
        1-indexed subset of nodes to screen. Default = all nodes.
    n_jobs : int
        Parallel workers.
    seed : int or None
        Random seed.
    verbose : bool
        Print progress.

    Returns
    -------
    pd.DataFrame
        Columns: Node, NodeName, FixedValue, then one column per phenotype.
        Rows: wildtype first, then one row per (node, value) condition.
        Sorted by first phenotype column descending within each value group.

    Examples
    --------
    >>> results = sweep_single_nodes(
    ...     F, varF, nv, p=2, c=c,
    ...     node_names=NODE_NAMES,
    ...     phenotype_nodes=[35, 36, 37, 38],
    ...     nins=1000, nsteps=20,
    ... )
    >>> print(results.head(10))

    Accepts an ``SDDS`` model in place of ``F, varF, nv, p``
    (``sweep_single_nodes(model, phenotype_nodes=[...])``); ``c`` defaults to 0.9
    and the model's node names are used unless ``node_names`` is given.
    """
    _m = unpack_model(F)
    if _m is not None:
        if varF is not None or nv is not None:
            raise TypeError(
                "With an SDDS model, pass parameters by keyword, e.g. "
                "sweep_single_nodes(model, phenotype_nodes=[...]).")
        F, varF, nv, p, _nn = _m
        if c is None:
            c = 0.9 * np.ones((2, len(nv)))
        if node_names is None:
            node_names = _nn
    n = F.shape[1]
    if values is None:
        values = list(range(p))
    if nodes_to_sweep is None:
        nodes_to_sweep = list(range(1, n + 1))
    if phenotype_labels is None:
        phenotype_labels = [node_names[i - 1] for i in phenotype_nodes]

    total = 1 + len(nodes_to_sweep) * len(values)
    if verbose:
        print(f"[sweep] Single-node sweep: {len(nodes_to_sweep)} nodes x "
              f"{len(values)} values + wildtype = {total} conditions")

    rows = []

    # Wildtype
    if verbose:
        print("  [1/{total}] wildtype...")
    Y_wt, _ = simulate(F, varF, nv, p=p, c=c, nsteps=nsteps,
                       nins=nins, noise=noise, n_jobs=n_jobs, seed=seed)
    wt_row = {"Node": 0, "NodeName": "wildtype", "FixedValue": None}
    for ni, lbl in zip(phenotype_nodes, phenotype_labels):
        wt_row[lbl] = float(Y_wt[ni - 1, -1])
    rows.append(wt_row)

    cond_idx = 2
    for node in nodes_to_sweep:
        for val in values:
            label = f"x{node}={val} ({node_names[node-1]})"
            if verbose:
                print(f"  [{cond_idx}/{total}] {label}...")
            FF = fix_node(F, nv, p, node, val)
            Y, _ = simulate(FF, varF, nv, p=p, c=c, nsteps=nsteps,
                            nins=nins, noise=noise, n_jobs=n_jobs, seed=seed)
            row = {"Node": node, "NodeName": node_names[node - 1], "FixedValue": val}
            for ni, lbl in zip(phenotype_nodes, phenotype_labels):
                row[lbl] = float(Y[ni - 1, -1])
            rows.append(row)
            cond_idx += 1

    df = pd.DataFrame(rows)
    if save_csv:
        from pathlib import Path as _Path
        out = _Path(csv_path) if csv_path is not None else _Path.cwd() / "sweep_results.csv"
        df.to_csv(out, index=False)
        if verbose:
            print(f"[sweep] CSV saved - {out}")
    return df


def sweep_on_background(
    F: np.ndarray,
    varF: np.ndarray,
    nv: np.ndarray,
    p: int,
    c: np.ndarray,
    node_names: list[str],
    phenotype_nodes: list[int],
    phenotype_labels: Optional[list[str]] = None,
    background: Optional[dict] = None,
    nsteps: int = 20,
    nins: int = 500,
    noise: float = 0.0,
    values: list[int] = None,
    nodes_to_sweep: Optional[list[int]] = None,
    n_jobs: int = 1,
    seed: Optional[int] = None,
    verbose: bool = True,
) -> tuple[pd.DataFrame, pd.DataFrame, str]:
    """
    Single-node sweep on top of a fixed mutant background.

    Runs the standard single-node sweep, but first clamps every node in
    ``background`` to its fixed value and holds it there across all runs.
    Each remaining node is perturbed one at a time, and all deltas are
    measured against the unperturbed *background* baseline (mutation fixed,
    all other nodes free) — not against true wildtype. This isolates
    perturbation effects that are specific to the mutant context.

    ``background = {}`` or ``None`` reproduces the ordinary wildtype sweep.

    Parameters
    ----------
    F, varF, nv, p, c, node_names, phenotype_nodes, phenotype_labels :
        Same as ``sweep_single_nodes``. Pass the *wildtype* F; the background
        is applied here.
    background : dict, optional
        {node_id: value} (1-indexed), e.g. {12: 1} for KRAS-ON. Clamped nodes
        are automatically excluded from the swept set.

    Returns
    -------
    df_sweep : pd.DataFrame
        Raw endpoint frequencies. The baseline row's NodeName is the
        background label (e.g. "KRAS_ON_baseline") rather than "wildtype".
    df_delta : pd.DataFrame
        Deltas vs the background baseline.
    baseline_label : str
        Label of the baseline row (useful for downstream filtering/plots).
    """
    background = background or {}

    if background:
        # Build a readable label: {12:1} -> "KRAS_ON"
        parts = []
        for nid, val in background.items():
            nm = node_names[nid - 1] if node_names and 1 <= nid <= len(node_names) else f"x{nid}"
            parts.append(f"{nm}_{'ON' if val else 'OFF'}")
        bg_label = "_".join(parts)
        baseline_label = f"{bg_label}_baseline"
        F_bg = fix_nodes(F, nv, p, node_value_pairs=list(background.items()))

        bg_ids = set(background.keys())
        if nodes_to_sweep is None:
            nodes_to_sweep = [i for i in range(1, len(node_names) + 1) if i not in bg_ids]
        else:
            nodes_to_sweep = [i for i in nodes_to_sweep if i not in bg_ids]
    else:
        baseline_label = "wildtype"
        F_bg = F

    df_sweep = sweep_single_nodes(
        F_bg, varF, nv, p=p, c=c,
        node_names=node_names,
        phenotype_nodes=phenotype_nodes,
        phenotype_labels=phenotype_labels,
        nsteps=nsteps, nins=nins, noise=noise, values=values,
        nodes_to_sweep=nodes_to_sweep,
        n_jobs=n_jobs, seed=seed, verbose=verbose,
    )

    if baseline_label != "wildtype":
        df_sweep.loc[df_sweep["NodeName"] == "wildtype", "NodeName"] = baseline_label

    df_delta = compute_delta(df_sweep, phenotype_labels, wt_row_label=baseline_label)
    return df_sweep, df_delta, baseline_label


# ---------------------------------------------------------------------------
# Combinatorial sweep
# ---------------------------------------------------------------------------

def sweep_combinations(
    F: np.ndarray,
    varF: np.ndarray,
    nv: np.ndarray,
    p: int,
    c: np.ndarray,
    node_names: list[str],
    phenotype_nodes: list[int],
    mutation_sets: list[list[tuple[int, int]]],
    mutation_set_names: Optional[list[str]] = None,
    phenotype_labels: Optional[list[str]] = None,
    nsteps: int = 20,
    nins: int = 1000,
    noise: float = 0.0,
    n_jobs: int = 1,
    seed: Optional[int] = None,
    verbose: bool = True,
    save_csv: bool = False,
    csv_path: "str | Path | None" = None,
) -> pd.DataFrame:
    """
    Run a defined set of combinatorial mutation conditions.

    Useful for systematic pairwise or triple-mutant screens, or for
    comparing specific mutation profiles from a config file.

    Parameters
    ----------
    F, varF, nv, p, c : SDDS structures from sdds_build.
    node_names : list of str
    phenotype_nodes : list of int (1-indexed)
    mutation_sets : list of list of (node, value) tuples
        Each inner list is one condition.
        Example: [[(3,1),(2,0)], [(3,1),(1,0)]] = two conditions.
    mutation_set_names : list of str, optional
        Name for each condition. Auto-generated if None.
    phenotype_labels : list of str, optional
    nsteps, nins, noise, n_jobs, seed, verbose : as in sweep_single_nodes.

    Returns
    -------
    pd.DataFrame
        One row per condition (wildtype first), columns = phenotype endpoints.
    """
    if phenotype_labels is None:
        phenotype_labels = [node_names[i - 1] for i in phenotype_nodes]
    if mutation_set_names is None:
        mutation_set_names = [
            "_".join(f"x{node}={val}" for node, val in mut_set)
            for mut_set in mutation_sets
        ]

    total = 1 + len(mutation_sets)
    if verbose:
        print(f"[sweep] Combinatorial sweep: {len(mutation_sets)} conditions + wildtype")

    rows = []

    # Wildtype
    Y_wt, _ = simulate(F, varF, nv, p=p, c=c, nsteps=nsteps,
                       nins=nins, noise=noise, n_jobs=n_jobs, seed=seed)
    wt_row = {"Condition": "wildtype", "Mutations": "none"}
    for ni, lbl in zip(phenotype_nodes, phenotype_labels):
        wt_row[lbl] = float(Y_wt[ni - 1, -1])
    rows.append(wt_row)

    for i, (mut_set, name) in enumerate(zip(mutation_sets, mutation_set_names)):
        if verbose:
            print(f"  [{i+2}/{total}] {name}...")
        FF = fix_nodes(F, nv, p, node_value_pairs=mut_set)
        Y, _ = simulate(FF, varF, nv, p=p, c=c, nsteps=nsteps,
                        nins=nins, noise=noise, n_jobs=n_jobs, seed=seed)
        mut_str = ", ".join(f"{node_names[node-1]}={val}" for node, val in mut_set)
        row = {"Condition": name, "Mutations": mut_str}
        for ni, lbl in zip(phenotype_nodes, phenotype_labels):
            row[lbl] = float(Y[ni - 1, -1])
        rows.append(row)

    df = pd.DataFrame(rows)
    if save_csv:
        from pathlib import Path as _Path
        out = _Path(csv_path) if csv_path is not None else _Path.cwd() / "sweep_combinations.csv"
        df.to_csv(out, index=False)
        if verbose:
            print(f"[sweep] CSV saved - {out}")
    return df


# ---------------------------------------------------------------------------
# All pairwise double-mutant screen
# ---------------------------------------------------------------------------

def sweep_pairwise(
    F: np.ndarray,
    varF: np.ndarray,
    nv: np.ndarray,
    p: int,
    c: np.ndarray,
    node_names: list[str],
    phenotype_nodes: list[int],
    value_a: int = 0,
    value_b: int = 0,
    nodes_to_sweep: Optional[list[int]] = None,
    phenotype_labels: Optional[list[str]] = None,
    nsteps: int = 20,
    nins: int = 500,
    noise: float = 0.0,
    n_jobs: int = 1,
    seed: Optional[int] = None,
    verbose: bool = True,
    save_csv: bool = False,
    csv_path: "str | Path | None" = None,
) -> pd.DataFrame:
    """
    Screen all pairwise double-node perturbations.

    Enumerates all unique pairs (i, j) where i != j and fixes both
    node i to value_a and node j to value_b simultaneously.

    Note: For n nodes, this generates n*(n-1)/2 conditions. For n=38,
    that is 703 conditions. Use nins=500 or lower for speed.

    Parameters
    ----------
    value_a : int
        Value to fix the first node of each pair (default 0 = knockout).
    value_b : int
        Value to fix the second node of each pair (default 0 = knockout).
    nodes_to_sweep : list of int, optional
        Subset of 1-indexed nodes to include. Default = all.

    Returns
    -------
    pd.DataFrame
        Columns: Node_A, Node_B, NodeName_A, NodeName_B, then phenotypes.
    """
    n = F.shape[1]
    if nodes_to_sweep is None:
        nodes_to_sweep = list(range(1, n + 1))
    if phenotype_labels is None:
        phenotype_labels = [node_names[i - 1] for i in phenotype_nodes]

    pairs = list(itertools.combinations(nodes_to_sweep, 2))
    total = len(pairs)
    if verbose:
        print(f"[sweep] Pairwise screen: {total} pairs "
              f"(value_a={value_a}, value_b={value_b})")

    rows = []
    for idx, (na, nb) in enumerate(pairs):
        if verbose and idx % 50 == 0:
            print(f"  [{idx+1}/{total}] {node_names[na-1]} + {node_names[nb-1]}...")
        FF = fix_nodes(F, nv, p, node_value_pairs=[(na, value_a), (nb, value_b)])
        Y, _ = simulate(FF, varF, nv, p=p, c=c, nsteps=nsteps,
                        nins=nins, noise=noise, n_jobs=n_jobs, seed=seed)
        row = {
            "Node_A": na, "NodeName_A": node_names[na - 1],
            "Node_B": nb, "NodeName_B": node_names[nb - 1],
        }
        for ni, lbl in zip(phenotype_nodes, phenotype_labels):
            row[lbl] = float(Y[ni - 1, -1])
        rows.append(row)

    df = pd.DataFrame(rows)
    if save_csv:
        from pathlib import Path as _Path
        out = _Path(csv_path) if csv_path is not None else _Path.cwd() / "sweep_pairwise.csv"
        df.to_csv(out, index=False)
        if verbose:
            print(f"[sweep] CSV saved - {out}")
    return df


# ---------------------------------------------------------------------------
# Delta analysis: compute change vs wildtype
# ---------------------------------------------------------------------------

def compute_delta(
    sweep_df: pd.DataFrame,
    phenotype_labels: list[str],
    wt_row_label: str = "wildtype",
    label_col: str = "NodeName",
) -> pd.DataFrame:
    """
    Compute change in phenotype endpoints relative to wildtype.

    Parameters
    ----------
    sweep_df : pd.DataFrame
        Output from sweep_single_nodes or sweep_combinations.
    phenotype_labels : list of str
        Column names of phenotype endpoints.
    wt_row_label : str
        Value in label_col identifying the wildtype row.
    label_col : str
        Column to use as row identifier.

    Returns
    -------
    pd.DataFrame
        Same structure as sweep_df with phenotype columns replaced by
        delta values (condition - wildtype). Wildtype row has all zeros.
    """
    df = sweep_df.copy()
    wt_mask = df[label_col] == wt_row_label
    if wt_mask.sum() == 0:
        # Try first row as wildtype
        wt_vals = {lbl: df.iloc[0][lbl] for lbl in phenotype_labels}
    else:
        wt_vals = {lbl: df.loc[wt_mask, lbl].values[0] for lbl in phenotype_labels}

    for lbl in phenotype_labels:
        df[f"delta_{lbl}"] = df[lbl] - wt_vals[lbl]

    return df


# ---------------------------------------------------------------------------
# Heatmap visualization
# ---------------------------------------------------------------------------

def plot_sweep_heatmap(
    sweep_df: pd.DataFrame,
    phenotype_labels: list[str],
    label_col: str = "NodeName",
    value_col: Optional[str] = "FixedValue",
    title: str = "Single-Node Perturbation Screen",
    delta: bool = True,
    figsize: Optional[tuple] = None,
    font_size: int = 11,
    save_path: Optional[str] = None,
    dpi: int = 300,
    show: bool = True,
) -> plt.Figure:
    """
    Heatmap of phenotype endpoint values across sweep conditions.

    Parameters
    ----------
    sweep_df : pd.DataFrame
        Output from any sweep function.
    phenotype_labels : list of str
        Which columns to display (phenotype endpoint columns).
    label_col : str
        Column to use as row labels.
    value_col : str or None
        If provided, appended to label for disambiguation (e.g. "=0" vs "=1").
    title : str
        Figure title.
    delta : bool
        If True, show delta from wildtype row. If False, show raw values.
    figsize : tuple or None
        Auto-sized if None.
    font_size : int
    save_path : str or None
    dpi : int
    show : bool

    Returns
    -------
    plt.Figure
    """
    df = sweep_df.copy()

    # Build row labels
    if value_col and value_col in df.columns:
        df["_label"] = df[label_col].astype(str) + " (=" + df[value_col].astype(str) + ")"
        baseline_rows = df[value_col].isna()
        df.loc[baseline_rows, "_label"] = df.loc[baseline_rows, label_col].astype(str)
    else:
        df["_label"] = df[label_col].astype(str)

    # Choose columns
    if delta:
        delta_cols = [f"delta_{lbl}" for lbl in phenotype_labels
                      if f"delta_{lbl}" in df.columns]
        if not delta_cols:
            # Auto-compute delta
            from .sweep import compute_delta
            df = compute_delta(df, phenotype_labels, label_col=label_col)
            delta_cols = [f"delta_{lbl}" for lbl in phenotype_labels]
        data_cols = delta_cols
        col_labels = [c.replace("delta_", "\u0394") for c in delta_cols]
        cmap = "RdBu_r"
        vmin, vmax = -1, 1
        center = 0
    else:
        data_cols = phenotype_labels
        col_labels = phenotype_labels
        cmap = "YlOrRd"
        vmin, vmax = 0, 1
        center = None

    matrix = df[data_cols].values.astype(float)
    row_labels = df["_label"].tolist()

    nrows, ncols = matrix.shape
    if figsize is None:
        figsize = (max(6, ncols * 1.5), max(6, nrows * 0.35))

    with plt.rc_context({
        "font.size": font_size,
        "axes.titlesize": font_size + 2,
        "axes.labelsize": font_size,
    }):
        fig, ax = plt.subplots(figsize=figsize)

        norm = mcolors.TwoSlopeNorm(vmin=vmin, vcenter=center, vmax=vmax) \
            if center is not None else mcolors.Normalize(vmin=vmin, vmax=vmax)

        im = ax.imshow(matrix, aspect="auto", cmap=cmap, norm=norm)

        ax.set_xticks(range(ncols))
        ax.set_xticklabels(col_labels, rotation=45, ha="right", fontsize=font_size)
        ax.set_yticks(range(nrows))
        ax.set_yticklabels(row_labels, fontsize=max(6, font_size - 2))

        # Annotate cells
        for i in range(nrows):
            for j in range(ncols):
                val = matrix[i, j]
                txt_color = "white" if abs(val) > 0.6 else "black"
                ax.text(j, i, f"{val:+.2f}" if delta else f"{val:.2f}",
                        ha="center", va="center",
                        color=txt_color, fontsize=max(6, font_size - 3))

        plt.colorbar(im, ax=ax, fraction=0.03, pad=0.04,
                     label="Delta from WT" if delta else "Expression Frequency")
        ax.set_title(title, fontsize=font_size + 2, pad=12)

        # Highlight wildtype row
        wt_idx = next((i for i, l in enumerate(row_labels) if "wildtype" in l.lower()), None)
        if wt_idx is not None:
            ax.add_patch(plt.Rectangle((-0.5, wt_idx - 0.5), ncols, 1,
                                       fill=False, edgecolor="black", linewidth=2))

        plt.tight_layout()

        if save_path:
            fig.savefig(save_path, dpi=dpi, bbox_inches="tight")
        if show:
            plt.show()

    return fig


def plot_sweep_ranked(
    sweep_df: pd.DataFrame,
    phenotype_label: str,
    label_col: str = "NodeName",
    value_col: Optional[str] = "FixedValue",
    target_value: Optional[int] = None,
    title: Optional[str] = None,
    top_n: int = 20,
    figsize: tuple = (10, 7),
    font_size: int = 12,
    save_path: Optional[str] = None,
    dpi: int = 300,
    show: bool = True,
) -> plt.Figure:
    """
    Ranked bar chart of one phenotype across all sweep conditions.

    Useful for identifying which single-node perturbation has the
    largest effect on a specific phenotype (e.g. Cell Death or PDL1).

    Parameters
    ----------
    sweep_df : pd.DataFrame
        Output from sweep_single_nodes.
    phenotype_label : str
        Which phenotype column to rank by.
    target_value : int or None
        If provided, filter to rows where FixedValue == target_value.
    top_n : int
        Show only the top N conditions.
    """
    df = sweep_df.copy()

    if value_col and value_col in df.columns and target_value is not None:
        df = df[(df[value_col] == target_value) | (df[label_col] == "wildtype")]

    df = df.sort_values(phenotype_label, ascending=False).head(top_n)

    if value_col and value_col in df.columns:
        labels = [
            f"{row[label_col]}" if row[label_col] == "wildtype"
            else f"{row[label_col]}={int(row[value_col])}"
            for _, row in df.iterrows()
        ]
    else:
        labels = df[label_col].tolist()

    values = df[phenotype_label].values
    colors = ["#94A3B8" if "wildtype" in lbl else "#2563EB" for lbl in labels]

    if title is None:
        title = f"Top {top_n} conditions by {phenotype_label}"

    with plt.rc_context({
        "font.size": font_size,
        "axes.titlesize": font_size + 2,
        "axes.labelsize": font_size,
        "axes.spines.top": False,
        "axes.spines.right": False,
    }):
        fig, ax = plt.subplots(figsize=figsize)
        bars = ax.barh(range(len(labels)), values, color=colors, edgecolor="white")
        ax.set_yticks(range(len(labels)))
        ax.set_yticklabels(labels, fontsize=font_size - 1)
        ax.set_xlabel(f"{phenotype_label} (endpoint frequency)")
        ax.set_xlim(0, 1.1)
        ax.set_title(title)
        ax.invert_yaxis()

        for bar, val in zip(bars, values):
            ax.text(min(val + 0.02, 1.05), bar.get_y() + bar.get_height() / 2,
                    f"{val:.3f}", va="center", ha="left", fontsize=font_size - 2)

        plt.tight_layout()
        if save_path:
            fig.savefig(save_path, dpi=dpi, bbox_inches="tight")
        if show:
            plt.show()

    return fig
