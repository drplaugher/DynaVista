"""
config.py - Pipeline runner that reads from dynavista_config.py.

Loads a Python-based config file (dynavista_config.py), builds SDDS structures,
runs all mutation and control conditions, optionally runs attractor analysis
and sweep, and returns structured results.

Usage
-----
    from dynavista.config import run_from_config

    results = run_from_config("dynavista_config.py")

Or call from the notebook:
    import importlib.util, dynavista.config as dc
    results = dc.run_from_config("dynavista_config.py")
"""

from __future__ import annotations

import importlib.util
import itertools
import pickle
import warnings
from pathlib import Path

import numpy as np
import openpyxl
from openpyxl.styles import Font, PatternFill, Alignment

from .sdds_build import sdds_build
from .sdds_sim import simulate
from .sdds_next_state import build_lookup, bn_next_state_fast
from .truth_table_mutations import fix_nodes
from .attr_search import load_attractors_csv
from .plotting import plot_simulation, plot_attractor_basins, set_publication_style


# ---------------------------------------------------------------------------
# Load a Python config file by path
# ---------------------------------------------------------------------------

def load_config(config_path: str | Path) -> object:
    """
    Load a dynavista_config.py file and return it as a module object.

    Parameters
    ----------
    config_path : str or Path
        Path to the dynavista_config.py file.

    Returns
    -------
    module object - access settings as cfg.RULES, cfg.NODE_NAMES, etc.
    """
    path = Path(config_path).resolve()
    spec = importlib.util.spec_from_file_location("dynavista_config", path)
    cfg = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(cfg)
    return cfg


# ---------------------------------------------------------------------------
# Build condition list from mutation + control settings
# ---------------------------------------------------------------------------

def _build_mutation_conditions(cfg) -> list[tuple[str, dict]]:
    """
    Build the list of (name, node_value_dict) pairs for mutation conditions.

    Returns list of (condition_name, {node_id: value}) tuples.
    Wildtype is always first if included.
    """
    mode = getattr(cfg, "MUTATION_MODE", "off").lower()

    if mode == "off":
        return [("wildtype", {})]

    node_names = getattr(cfg, "NODE_NAMES", [])

    def _node_label(node):
        # node is 1-indexed; fall back to xN if name map unavailable
        if node_names and 1 <= node <= len(node_names):
            return node_names[node - 1]
        return f"x{node}"

    if mode == "exhaustive":
        candidates = getattr(cfg, "MUTATION_CANDIDATES", [])
        conditions = [("wildtype", {})]
        for r in range(1, len(candidates) + 1):
            for combo in itertools.combinations(candidates, r):
                name = "_".join(f"{_node_label(node)}={'ON' if val==1 else 'OFF'}"
                                for node, val in combo)
                conditions.append((name, {node: val for node, val in combo}))
        return conditions

    if mode == "manual":
        manual = getattr(cfg, "MUTATION_MANUAL", [{}])
        conditions = []
        for bg in manual:
            if not bg:
                conditions.append(("wildtype", {}))
            else:
                name = "_".join(f"{_node_label(node)}={'ON' if val==1 else 'OFF'}"
                                for node, val in bg.items())
                conditions.append((name, bg))
        return conditions

    raise ValueError(f"MUTATION_MODE must be 'exhaustive', 'manual', or 'off'. Got: {mode!r}")


def _build_control_conditions(cfg) -> list[tuple[str, dict]]:
    """Build (name, node_value_dict) pairs for control conditions."""
    mode = getattr(cfg, "CONTROL_MODE", "off").lower()

    node_names = getattr(cfg, "NODE_NAMES", [])

    def _node_label(node):
        if node_names and 1 <= node <= len(node_names):
            return node_names[node - 1]
        return f"x{node}"

    if mode == "off":
        return []

    if mode == "exhaustive":
        candidates = getattr(cfg, "CONTROL_CANDIDATES", [])
        conditions = [("no_control", {})]
        for r in range(1, len(candidates) + 1):
            for combo in itertools.combinations(candidates, r):
                name = "_".join(f"{_node_label(node)}={'ON' if val==1 else 'OFF'}"
                                for node, val in combo)
                conditions.append((name, {node: val for node, val in combo}))
        return conditions

    if mode == "manual":
        manual = getattr(cfg, "CONTROL_MANUAL", [{}])
        conditions = []
        for ctrl in manual:
            if not ctrl:
                conditions.append(("no_control", {}))
            else:
                name = "_".join(f"{_node_label(node)}={'ON' if val==1 else 'OFF'}"
                                for node, val in ctrl.items())
                conditions.append((name, ctrl))
        return conditions

    raise ValueError(f"CONTROL_MODE must be 'exhaustive', 'manual', or 'off'. Got: {mode!r}")


def _apply_overrides(F: np.ndarray, nv: np.ndarray, p: int,
                     overrides: dict) -> np.ndarray:
    """Apply a dict of {node_id: value} overrides to F."""
    if not overrides:
        return F
    return fix_nodes(F, nv, p, node_value_pairs=list(overrides.items()))


def _background_label(background: dict, node_names: list) -> str:
    """Build a short filesystem-safe label for a mutation background.

    {12: 1} with node 12 named 'KRAS' -> 'KRAS_ON'
    {12: 1, 5: 0}                      -> 'KRAS_ON_TP53_OFF'
    Falls back to 'xNODE' when no name is available.
    """
    parts = []
    for node_id, val in background.items():
        if node_names and 1 <= node_id <= len(node_names):
            name = node_names[node_id - 1]
        else:
            name = f"x{node_id}"
        parts.append(f"{name}_{'ON' if val else 'OFF'}")
    return "_".join(parts) if parts else "wildtype"


# ---------------------------------------------------------------------------
# Main pipeline runner
# ---------------------------------------------------------------------------

def run_from_config(
    config_path: str | Path,
    verbose: bool = True,
    save_figures: bool = None,
    show_figures: bool = None,
) -> dict:
    """
    Run the full DynaVista pipeline from a dynavista_config.py file.

    Reads all settings from the config, builds SDDS structures, simulates
    every mutation and control condition, optionally runs attractor analysis
    and sweep, saves figures, and returns a structured results dict.

    Parameters
    ----------
    config_path : str or Path
        Path to your dynavista_config.py file.
    verbose : bool
        Print progress (default True).
    save_figures : bool or None
        Override SAVE_FIGURES from config if set.
    show_figures : bool or None
        Override SHOW_FIGURES from config if set.

    Returns
    -------
    dict
        Top-level keys are condition names (e.g. "wildtype", "x3=ON_x2=OFF").
        Each value is a dict with:
            "Y"          : np.ndarray (n, nsteps+1) - trajectory frequencies
            "My"         : list - per-run state matrices
            "Ylast"      : np.ndarray (n,) - endpoint frequencies
            "phenotype"  : dict {label: value} - phenotype endpoint reads
            "AttrFreq"   : np.ndarray or None - from attr_search()
            "AttrSummary": pd.DataFrame or None
    """
    cfg = load_config(config_path)
    config_dir = Path(config_path).resolve().parent

    # - Settings ---------------------------
    network_name  = getattr(cfg, "NETWORK_NAME", "Network")
    rules         = cfg.RULES
    node_names    = getattr(cfg, "NODE_NAMES", [f"x{i+1}" for i in range(len(rules))])
    p             = getattr(cfg, "P", 2)
    nins          = getattr(cfg, "NINS", 1000)
    nsteps        = getattr(cfg, "NSTEPS", 20)
    noise         = getattr(cfg, "NOISE", 0.0)
    propensity    = getattr(cfg, "PROPENSITY", 0.9)
    n_jobs        = getattr(cfg, "N_JOBS", 1)
    seed          = getattr(cfg, "SEED", None)
    output_dir    = Path(getattr(cfg, "OUTPUT_DIR", "dynavista_output"))
    _save_figs    = save_figures if save_figures is not None else getattr(cfg, "SAVE_FIGURES", True)
    _show_figs    = show_figures if show_figures is not None else getattr(cfg, "SHOW_FIGURES", True)
    results_file  = getattr(cfg, "RESULTS_FILE", None)

    phenotype_nodes = getattr(cfg, "PHENOTYPE_NODES", [])
    plot_nodes_cfg  = getattr(cfg, "PLOT_NODES", None)
    plot_nodes      = plot_nodes_cfg if plot_nodes_cfg else [n for n, _ in phenotype_nodes]

    attractor_csv   = getattr(cfg, "ATTRACTOR_CSV", None)
    # Resolve a relative ATTRACTOR_CSV against the config file's directory, so
    # the pipeline finds it regardless of the current working directory. An
    # absolute path is used as-is.
    if attractor_csv:
        _attr_path = Path(attractor_csv)
        if not _attr_path.is_absolute():
            _attr_path = config_dir / _attr_path
        attractor_csv = _attr_path

    run_sweep       = getattr(cfg, "RUN_SWEEP", False)
    sweep_values    = getattr(cfg, "SWEEP_VALUES", [0, 1])
    sweep_nins      = getattr(cfg, "SWEEP_NINS", 500)
    sweep_nodes     = getattr(cfg, "SWEEP_NODES", None)
    sweep_background = getattr(cfg, "SWEEP_BACKGROUND", {}) or {}

    run_stationary  = getattr(cfg, "RUN_STATIONARY", False)
    sd_n_samples    = getattr(cfg, "SD_N_SAMPLES", 10000)
    sd_nsteps       = getattr(cfg, "SD_NSTEPS", 300)
    sd_g            = getattr(cfg, "SD_G", 0.85)
    sd_top_k        = getattr(cfg, "SD_TOP_K", 10)
    # Largest state count (p**n) for which the exact transition matrix is built.
    # At/below this, run_from_config uses the exact MATLAB-matching method;
    # above it, the sampled estimator. 2**12 = 4096 (n <= 12 Boolean) keeps the
    # exact build within practical time and memory, matching the warning
    # threshold in markov.multistate_A.
    sd_exact_max_states = getattr(cfg, "SD_EXACT_MAX_STATES", 2 ** 12)

    control_on_mut  = getattr(cfg, "CONTROL_ON_MUTATIONS", False)
    plot_cfg        = getattr(cfg, "PLOT_CONFIG", None)

    output_dir.mkdir(parents=True, exist_ok=True)
    set_publication_style()

    # - Build -----------------------------
    if verbose:
        print(f"[DynaVista] {network_name}")
        print(f"[DynaVista] {len(rules)} nodes, p={p}, nins={nins}, nsteps={nsteps}, noise={noise}")
        print("[DynaVista] Building SDDS structures...")
    varF, nv, F_wt = sdds_build(rules, node_names, p=p)
    n = len(node_names)
    c = propensity * np.ones((2, n))

    # - Build conditions ------------------------
    mut_conditions  = _build_mutation_conditions(cfg)
    ctrl_conditions = _build_control_conditions(cfg)

    # Combine: for each mutation background, apply each control
    all_conditions = []
    for mut_name, mut_bg in mut_conditions:
        if ctrl_conditions and control_on_mut:
            for ctrl_name, ctrl_bg in ctrl_conditions:
                combined_bg = {**mut_bg, **ctrl_bg}
                cname = f"{mut_name}__{ctrl_name}" if ctrl_name != "no_control" else mut_name
                all_conditions.append((cname, combined_bg))
        elif ctrl_conditions and mut_name == "wildtype":
            # Controls on wildtype only
            for ctrl_name, ctrl_bg in ctrl_conditions:
                cname = f"control__{ctrl_name}" if ctrl_name != "no_control" else "wildtype"
                all_conditions.append((cname, ctrl_bg))
        else:
            all_conditions.append((mut_name, mut_bg))

    # If controls exist but control_on_mut=False, only added on wildtype above.
    # Make sure wildtype appears once.
    if not ctrl_conditions or not control_on_mut:
        pass  # already handled

    if verbose:
        print(f"[DynaVista] Conditions to run: {len(all_conditions)}")
        for cname, bg in all_conditions:
            def _nlbl(k): return node_names[k-1] if 1 <= k <= len(node_names) else f"x{k}"
            tag = "" if not bg else f"  ({', '.join(f'{_nlbl(k)}={v}' for k,v in bg.items())})"
            print(f"  - {cname}{tag}")

    # - Load attractor CSV if provided -----------------
    Attrs, Natt = None, None
    if attractor_csv:
        try:
            Attrs = load_attractors_csv(attractor_csv)
            Natt  = Attrs.shape[1]
            if verbose:
                print(f"[DynaVista] Loaded {Natt} attractors from {attractor_csv}")
        except Exception as e:
            warnings.warn(f"Could not load attractor CSV: {e}")

    # - Run each condition -----------------------
    results = {}
    for idx, (cond_name, overrides) in enumerate(all_conditions):
        if verbose:
            print(f"[DynaVista] [{idx+1}/{len(all_conditions)}] {cond_name}...")

        F_cond = _apply_overrides(F_wt, nv, p, overrides)

        Y, My = simulate(F_cond, varF, nv, p=p, c=c,
                         nsteps=nsteps, nins=nins, noise=noise,
                         n_jobs=n_jobs, seed=seed)
        Ylast = Y[:, -1]

        # Phenotype reads
        phenotype = {label: float(Ylast[node_i - 1])
                     for node_i, label in phenotype_nodes}
        if verbose and phenotype:
            for label, val in phenotype.items():
                print(f"    {label:<25} {val:.4f}")

        # AttrSearch (if CSV provided). attr_search matches simulation endpoints
        # to the supplied attractors (the columns of ATTRACTOR_CSV, i.e.
        # attractors_<model>.csv) and is only valid on NOISE-FREE trajectories.
        # When the phenotype simulation above used noise, run a dedicated
        # noise-free ensemble just for attractor matching so the basins and the
        # attractor summary are always produced and valid.
        AttrFreq, AttrSummary = None, None
        if Attrs is not None:
            from .attr_search import attr_search, summarize_attractors
            if noise == 0.0:
                My_attr = My
            else:
                _, My_attr = simulate(F_cond, varF, nv, p=p, c=c,
                                      nsteps=nsteps, nins=nins, noise=0.0,
                                      n_jobs=n_jobs, seed=seed)
            FndAttr, AttrFreq = attr_search(nins, n, Natt, My_attr, Attrs)
            AttrSummary = summarize_attractors(AttrFreq, nins)

        # Figures — trajectory only (endpoint reads go to workbook below)
        safe_name = cond_name.replace(" ", "_")
        tp = (output_dir / f"{safe_name}_trajectory.png") if _save_figs else None
        plot_simulation(Y, node_names, nodes_to_plot=plot_nodes,
                        title=f"{network_name} - {cond_name}",
                        save_path=tp, show=_show_figs,
                        plot_cfg=plot_cfg)

        if AttrSummary is not None:
            # Write the sorted count/frequency table to disk (readable output).
            summ_path = output_dir / f"{safe_name}_attractor_summary.csv"
            AttrSummary.to_csv(summ_path, index=False)
            if verbose:
                nz = AttrSummary[AttrSummary["Count"] > 0]
                print(f"    Attractors reached ({len(nz)} of {Natt}):")
                for _, row in nz.iterrows():
                    print(f"      {row['Attractor']:<12} "
                          f"{int(row['Count']):>6}  ({row['Frequency (%)']:.1f}%)")
                print(f"    Attractor summary -> {summ_path}")

        if AttrFreq is not None and _save_figs:
            ap = output_dir / f"{safe_name}_basins.png"
            n_matched = int((FndAttr.sum(axis=1) > 0).sum())
            plot_attractor_basins(AttrFreq, nins,
                                  n_matched=n_matched,
                                  title=f"{network_name} - {cond_name}",
                                  save_path=ap, show=_show_figs,
                                  plot_cfg=plot_cfg)

        results[cond_name] = {
            "Y": Y, "My": My, "Ylast": Ylast,
            "phenotype": phenotype,
            "AttrFreq": AttrFreq,
            "AttrSummary": AttrSummary,
        }

    # - Sweep -----------------------------
    if run_sweep:
        from .sweep import sweep_single_nodes, compute_delta, plot_sweep_heatmap
        phen_indices = [ni for ni, _ in phenotype_nodes]
        phen_labels  = [lbl for _, lbl in phenotype_nodes]

        # Sweep background: if SWEEP_BACKGROUND is set (e.g. {KRAS: 1}), the
        # sweep runs on top of that fixed mutant background instead of wildtype.
        # The background nodes are held fixed in EVERY run, the sweep perturbs
        # each remaining node one at a time, and all deltas are measured against
        # the unperturbed *background* baseline (not true wildtype). Clamped
        # background nodes are excluded from the swept set so we don't fight the
        # clamp. SWEEP_BACKGROUND = {} (default) reproduces the wildtype sweep.
        if sweep_background:
            bg_label = _background_label(sweep_background, node_names)
            F_sweep  = _apply_overrides(F_wt, nv, p, sweep_background)
            baseline_label = f"{bg_label}_baseline"
            tag = "_" + bg_label
            # Exclude clamped nodes from the swept set.
            bg_ids = set(sweep_background.keys())
            if sweep_nodes is None:
                nodes_for_sweep = [i for i in range(1, len(rules) + 1)
                                   if i not in bg_ids]
            else:
                nodes_for_sweep = [i for i in sweep_nodes if i not in bg_ids]
        else:
            bg_label = "wildtype"
            F_sweep  = F_wt
            baseline_label = "wildtype"
            tag = ""
            nodes_for_sweep = sweep_nodes

        if verbose:
            if sweep_background:
                print(f"[DynaVista] Running single-node sweep on background: "
                      f"{bg_label} ({len(nodes_for_sweep)} nodes)...")
            else:
                print("[DynaVista] Running single-node sweep (wildtype)...")

        df_sweep = sweep_single_nodes(
            F_sweep, varF, nv, p=p, c=c,
            node_names=node_names,
            phenotype_nodes=phen_indices,
            phenotype_labels=phen_labels,
            nsteps=nsteps, nins=sweep_nins,
            noise=noise, values=sweep_values,
            nodes_to_sweep=nodes_for_sweep,
            n_jobs=n_jobs, seed=seed, verbose=verbose,
        )

        # Relabel the auto-generated baseline row so it names the true reference.
        if baseline_label != "wildtype":
            df_sweep.loc[df_sweep["NodeName"] == "wildtype",
                         "NodeName"] = baseline_label

        df_delta = compute_delta(df_sweep, phen_labels,
                                 wt_row_label=baseline_label)
        results["_sweep"] = {"raw": df_sweep, "delta": df_delta,
                             "background": sweep_background,
                             "baseline_label": baseline_label}
        # Write readable CSVs (named by background when one is set).
        raw_path   = output_dir / f"sweep_raw{tag}.csv"
        delta_path = output_dir / f"sweep_delta{tag}.csv"
        df_sweep.to_csv(raw_path, index=False)
        df_delta.to_csv(delta_path, index=False)
        if verbose:
            print(f"  Baseline for deltas: {baseline_label}")
            print(f"  Sweep tables -> {raw_path}, {delta_path}")
        if _save_figs:
            plot_sweep_heatmap(df_delta, phen_labels, delta=True,
                               title=f"{network_name} - Sweep ({bg_label})",
                               save_path=output_dir / f"sweep_heatmap{tag}.png",
                               show=_show_figs)
        if verbose:
            print(f"  Sweep complete: {len(df_sweep)} conditions")

    # - Endpoint reads workbook -------------------
    if verbose:
        print("[DynaVista] Writing endpoint reads workbook...")
    _write_endpoint_workbook(
        results, all_conditions, node_names, phenotype_nodes,
        output_dir / "endpoint_reads.xlsx",
    )

    # - Stationary distribution -------------------
    if run_stationary:
        if verbose:
            print("[DynaVista] Running stationary distribution analysis...")
        # For networks small enough to enumerate (p**n states fit in the exact
        # p**n x p**n transition matrix), use the exact stochastic SDDS chain:
        # multistate_A -> google_matrix -> stationary_distribution. This is the
        # path validated element-for-element against MATLAB, so run_from_config
        # reports the MATLAB-matching distribution wherever it is feasible.
        # Above that size the exact matrix is infeasible, so fall back to the
        # scalable sampled estimator (an attractor-ranking heuristic that does
        # NOT reproduce exact SDDS probabilities — see markov.py).
        n_nodes = len(nv)
        exact_feasible = (p ** n_nodes) <= sd_exact_max_states
        sd_results = {}
        for cond_name, overrides in all_conditions:
            F_cond = _apply_overrides(F_wt, nv, p, overrides)
            if exact_feasible:
                sd_results[cond_name] = _exact_stationary(
                    F_cond, varF, nv, c, p=p,
                    node_names=node_names, g=sd_g, top_k=sd_top_k,
                )
            else:
                from .markov import stationary_distribution_sampled
                sd_results[cond_name] = stationary_distribution_sampled(
                    F_cond, varF, nv, p=p,
                    node_names=node_names,
                    n_samples=sd_n_samples,
                    nsteps=sd_nsteps,
                    g=sd_g,
                    top_k=sd_top_k,
                    seed=seed,
                )
            if verbose:
                top = sd_results[cond_name]["top_states"]
                method = sd_results[cond_name]["method"]
                print(f"  {cond_name}: {sd_results[cond_name]['n_states_visited']} states, "
                      f"top state p={top[0]['probability']:.4f} ({top[0]['type']}) [{method}]")
        _write_stationary_workbook(
            sd_results, node_names,
            output_dir / "stationary_distribution.xlsx",
            p=p,
        )
        results["_stationary"] = sd_results
        if verbose:
            print(f"[DynaVista] Stationary distribution saved to {output_dir}/stationary_distribution.xlsx")

    # - Save results --------------------------
    if results_file:
        save_path = output_dir / results_file
        with open(save_path, "wb") as f:
            pickle.dump(results, f)
        if verbose:
            print(f"[DynaVista] Results saved to {save_path}")

    if verbose:
        print(f"[DynaVista] Done. Output in {output_dir}/")

    return results


# ---------------------------------------------------------------------------
# Workbook helpers
# ---------------------------------------------------------------------------

def _wb_header_style():
    """Bold white font on dark blue background, centred."""
    fill = PatternFill("solid", fgColor="1F3864")
    font = Font(bold=True, color="FFFFFF")
    align = Alignment(horizontal="center", vertical="center", wrap_text=True)
    return fill, font, align


def _write_endpoint_workbook(
    results: dict,
    all_conditions: list,
    node_names: list,
    phenotype_nodes: list,
    path: Path,
) -> None:
    """
    Write endpoint frequency workbook.

    Sheets
    ------
    One sheet per condition — all nodes with their endpoint frequency.
    Summary sheet — rows = conditions, columns = phenotype nodes.
    """
    wb = openpyxl.Workbook()
    wb.remove(wb.active)  # remove default blank sheet
    fill, font, align = _wb_header_style()

    phen_labels  = [lbl for _, lbl in phenotype_nodes]

    summary_data = []  # list of (cond_name, {label: value})

    for cond_name, _ in all_conditions:
        if cond_name not in results:
            continue
        Ylast = results[cond_name]["Ylast"]

        # Per-condition sheet — all nodes
        sheet_name = cond_name[:31]  # Excel sheet name limit
        ws = wb.create_sheet(title=sheet_name)

        # Header row
        for col, header in enumerate(["Node", "Endpoint Frequency"], start=1):
            cell = ws.cell(row=1, column=col, value=header)
            cell.fill = fill
            cell.font = font
            cell.alignment = align

        for row_i, name in enumerate(node_names, start=2):
            ws.cell(row=row_i, column=1, value=name)
            ws.cell(row=row_i, column=2, value=round(float(Ylast[row_i - 2]), 6))

        ws.column_dimensions["A"].width = 22
        ws.column_dimensions["B"].width = 20

        # Collect phenotype values for summary
        phen_vals = {lbl: round(float(Ylast[ni - 1]), 6) for ni, lbl in phenotype_nodes}
        summary_data.append((cond_name, phen_vals))

    # Summary sheet
    ws_sum = wb.create_sheet(title="Summary", index=0)
    headers = ["Condition"] + phen_labels
    for col, header in enumerate(headers, start=1):
        cell = ws_sum.cell(row=1, column=col, value=header)
        cell.fill = fill
        cell.font = font
        cell.alignment = align

    for row_i, (cond_name, phen_vals) in enumerate(summary_data, start=2):
        ws_sum.cell(row=row_i, column=1, value=cond_name)
        for col_i, lbl in enumerate(phen_labels, start=2):
            ws_sum.cell(row=row_i, column=col_i, value=phen_vals.get(lbl, ""))

    ws_sum.column_dimensions["A"].width = 35
    for col_i in range(2, len(phen_labels) + 2):
        ws_sum.column_dimensions[
            openpyxl.utils.get_column_letter(col_i)
        ].width = 16

    wb.save(path)


def _exact_stationary(
    F: np.ndarray,
    varF: np.ndarray,
    nv: np.ndarray,
    c: np.ndarray,
    p: int,
    node_names: list,
    g: float,
    top_k: int,
) -> dict:
    """
    Exact stochastic-SDDS stationary distribution for a small network.

    Builds the full p**n transition matrix (multistate_A), applies Google
    damping (google_matrix), and solves for the stationary distribution
    (stationary_distribution) — the path validated element-for-element against
    the MATLAB SMATA/BNPBN reference. Returns the same dict shape as
    markov.stationary_distribution_sampled so the workbook writer and summary
    print consume either interchangeably.
    """
    from .markov import multistate_A, google_matrix, stationary_distribution
    from .utils import dec2multistate

    n = len(nv)
    A = multistate_A(F, varF, nv, c, p=p)
    G = google_matrix(A, g=g)
    pi = stationary_distribution(G)

    order = np.argsort(pi)[::-1]
    lookup = build_lookup(varF, nv, p)

    top_states = []
    for rank, s0 in enumerate(order[:top_k], start=1):
        vec = tuple(int(v) for v in dec2multistate(int(s0), p, n))
        nxt = bn_next_state_fast(np.asarray(vec, dtype=np.int32), F, lookup, n)
        is_fp = tuple(int(v) for v in nxt) == vec
        top_states.append({
            "rank": rank,
            "state": vec,
            "state_labels": {node_names[i]: vec[i] for i in range(n)},
            "probability": float(pi[s0]),
            "type": "fixed_point" if is_fp else "non_fixed_point",
        })

    return {
        "stationary_dist": {
            tuple(int(v) for v in dec2multistate(int(s0), p, n)): float(pi[s0])
            for s0 in range(len(pi))
        },
        "top_states": top_states,
        "n_states_visited": int(p ** n),
        "method": "exact_google",
    }


# Above this node count the 1-indexed decimal state id exceeds ~18 digits and
# is no longer a usable label, so the Decimal column is written as "NaN" and the
# node columns carry the state. (At n=60 the id is already ~18 digits.)
_DECIMAL_MAX_NODES = 60


def _state_to_decimal(state, p: int) -> int:
    """
    1-indexed decimal id of a base-p state vector, using Python big-ints.

    Matches the multistate2dec convention (most-significant node first,
    +1 for 1-indexing) but is arbitrary-precision, so it stays correct for
    large networks where the numpy-based multistate2dec overflows int64.
    """
    n = len(state)
    dec = 0
    for i, v in enumerate(state):
        dec += int(v) * (p ** (n - 1 - i))
    return dec + 1


def _write_stationary_workbook(
    sd_results: dict,
    node_names: list,
    path: Path,
    p: int = 2,
) -> None:
    """
    Write stationary distribution workbook.

    One sheet per condition. Layout:
        Row 1 header: Rank | Probability | Decimal | node1 | ... | nodeN | Method
        Data rows:    rank | probability | decimal id | state values (0/1) |
                      method, one row per top-ranked state

    Each row is a distinct observed state with its occupation-time probability.
    The node state values are exact 0 (OFF) / 1 (ON). The Method column names
    how the probability was obtained — "exact" (full Google-matrix stationary
    solve) or "sampled heuristic" (trajectory-sampled estimate) — so a sampled
    estimate is never read as an exact value.
    """
    wb = openpyxl.Workbook()
    wb.remove(wb.active)
    fill, font, align = _wb_header_style()

    n = len(node_names)

    # Human-readable name for the method the pipeline recorded on each result.
    _method_label = {
        "exact_google": "exact",
        "sampling_google": "sampled heuristic",
    }

    for cond_name, sd in sd_results.items():
        sheet_name = cond_name[:31]
        ws = wb.create_sheet(title=sheet_name)

        top_states = sd["top_states"]
        method = sd.get("method", "")
        method_text = _method_label.get(method, method or "unknown")

        # Header row
        headers = ["Rank", "Probability", "Decimal"] + node_names + ["Method"]
        for col, header in enumerate(headers, start=1):
            cell = ws.cell(row=1, column=col, value=header)
            cell.fill = fill
            cell.font = font
            cell.alignment = align

        # Data rows — write exact 0/1 state values directly
        for row_i, s in enumerate(top_states, start=2):
            ws.cell(row=row_i, column=1, value=s["rank"])
            ws.cell(row=row_i, column=2, value=round(s["probability"], 6))
            # 1-indexed decimal state id, computed with exact Python big-ints.
            # multistate2dec uses numpy int64 (p**k with k up to n-1), which
            # silently overflows past ~63 nodes and yields a wrong/negative id;
            # _state_to_decimal below is arbitrary-precision and never overflows.
            # Above _DECIMAL_MAX_NODES the id is a >18-digit number that is not
            # human-usable as a label, so we write "NaN" and rely on the node
            # columns instead. Below that, small ids stay numeric.
            if n > _DECIMAL_MAX_NODES:
                ws.cell(row=row_i, column=3, value="NaN")
            else:
                ws.cell(row=row_i, column=3, value=_state_to_decimal(s["state"], p))
            for col_i, v in enumerate(s["state"], start=4):
                ws.cell(row=row_i, column=col_i, value=int(v))
            # Method column (trailing): names exact vs sampled heuristic.
            ws.cell(row=row_i, column=n + 4, value=method_text)

        ws.column_dimensions["A"].width = 8
        ws.column_dimensions["B"].width = 14
        ws.column_dimensions["C"].width = 12
        for col_i in range(4, n + 4):
            ws.column_dimensions[
                openpyxl.utils.get_column_letter(col_i)
            ].width = max(10, len(node_names[col_i - 4]) + 2)
        ws.column_dimensions[
            openpyxl.utils.get_column_letter(n + 4)
        ].width = 18

    wb.save(path)
