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

    run_stationary  = getattr(cfg, "RUN_STATIONARY", False)
    sd_n_samples    = getattr(cfg, "SD_N_SAMPLES", 10000)
    sd_nsteps       = getattr(cfg, "SD_NSTEPS", 300)
    sd_g            = getattr(cfg, "SD_G", 0.85)
    sd_top_k        = getattr(cfg, "SD_TOP_K", 10)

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

        # AttrSearch (if CSV provided)
        AttrFreq, AttrSummary = None, None
        if Attrs is not None and noise == 0.0:
            from .attr_search import attr_search, summarize_attractors
            FndAttr, AttrFreq = attr_search(nins, n, Natt, My, Attrs)
            AttrSummary = summarize_attractors(AttrFreq, nins)

        # Figures — trajectory only (endpoint reads go to workbook below)
        safe_name = cond_name.replace(" ", "_")
        tp = (output_dir / f"{safe_name}_trajectory.png") if _save_figs else None
        plot_simulation(Y, node_names, nodes_to_plot=plot_nodes,
                        title=f"{network_name} - {cond_name}",
                        save_path=tp, show=_show_figs,
                        plot_cfg=plot_cfg)

        if AttrFreq is not None and _save_figs:
            ap = output_dir / f"{safe_name}_basins.png"
            plot_attractor_basins(AttrFreq, nins,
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
        if verbose:
            print("[DynaVista] Running single-node sweep...")
        from .sweep import sweep_single_nodes, compute_delta, plot_sweep_heatmap
        phen_indices = [ni for ni, _ in phenotype_nodes]
        phen_labels  = [lbl for _, lbl in phenotype_nodes]
        df_sweep = sweep_single_nodes(
            F_wt, varF, nv, p=p, c=c,
            node_names=node_names,
            phenotype_nodes=phen_indices,
            phenotype_labels=phen_labels,
            nsteps=nsteps, nins=sweep_nins,
            noise=noise, values=sweep_values,
            nodes_to_sweep=sweep_nodes,
            n_jobs=n_jobs, seed=seed, verbose=verbose,
        )
        df_delta = compute_delta(df_sweep, phen_labels)
        results["_sweep"] = {"raw": df_sweep, "delta": df_delta}
        if _save_figs:
            plot_sweep_heatmap(df_delta, phen_labels, delta=True,
                               title=f"{network_name} - Sweep",
                               save_path=output_dir / "sweep_heatmap.png",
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
        from .markov import stationary_distribution_sampled
        sd_results = {}
        for cond_name, overrides in all_conditions:
            F_cond = _apply_overrides(F_wt, nv, p, overrides)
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
                print(f"  {cond_name}: {sd_results[cond_name]['n_states_visited']} states visited, "
                      f"top state p={top[0]['probability']:.4f} ({top[0]['type']})")
        _write_stationary_workbook(
            sd_results, node_names,
            output_dir / "stationary_distribution.xlsx",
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


def _write_stationary_workbook(
    sd_results: dict,
    node_names: list,
    path: Path,
) -> None:
    """
    Write stationary distribution workbook.

    One sheet per condition. Layout:
        Row 1 header: Rank | Probability | node1 | node2 | ... | nodeN
        Data rows:    rank | probability | exact state values (0 or 1),
                      one row per top-ranked state

    Each row is a distinct observed state with its occupation-time probability.
    Values are exact — 0 (OFF) or 1 (ON) — no cycling annotation needed,
    as each rank corresponds to a specific snapshot of the Markov chain.
    """
    wb = openpyxl.Workbook()
    wb.remove(wb.active)
    fill, font, align = _wb_header_style()

    n = len(node_names)

    for cond_name, sd in sd_results.items():
        sheet_name = cond_name[:31]
        ws = wb.create_sheet(title=sheet_name)

        top_states = sd["top_states"]

        # Header row
        headers = ["Rank", "Probability"] + node_names
        for col, header in enumerate(headers, start=1):
            cell = ws.cell(row=1, column=col, value=header)
            cell.fill = fill
            cell.font = font
            cell.alignment = align

        # Data rows — write exact 0/1 state values directly
        for row_i, s in enumerate(top_states, start=2):
            ws.cell(row=row_i, column=1, value=s["rank"])
            ws.cell(row=row_i, column=2, value=round(s["probability"], 6))
            for col_i, v in enumerate(s["state"], start=3):
                ws.cell(row=row_i, column=col_i, value=int(v))

        ws.column_dimensions["A"].width = 8
        ws.column_dimensions["B"].width = 14
        for col_i in range(3, n + 3):
            ws.column_dimensions[
                openpyxl.utils.get_column_letter(col_i)
            ].width = max(10, len(node_names[col_i - 3]) + 2)

    wb.save(path)
