"""
generate_figures.py - Publication-quality benchmark figures for dynavista.

Run from the project root:
    python figures/generate_figures.py

Produces:
    figures/fig1_wall_clock.pdf   - dynavista vs MATLAB wall-clock comparison
    figures/fig2_scaling.pdf      - scaling vs network size (log-log)
    figures/fig3_throughput.pdf   - throughput vs ensemble size (KLK)

All networks are loaded from their example configs; no rules are hardcoded here.
"""

from __future__ import annotations

import sys
import time
import importlib.util
from pathlib import Path

import matplotlib
matplotlib.use("Agg")   # non-interactive backend - no plt.show() calls

# ---------------------------------------------------------------------------
# Resolve project root so this script can be run from anywhere
# ---------------------------------------------------------------------------
SCRIPT_DIR  = Path(__file__).resolve().parent          # figures/
PROJECT_ROOT = SCRIPT_DIR.parent                        # repo root
EXAMPLES_DIR = PROJECT_ROOT / "examples"
MATLAB_CSV   = SCRIPT_DIR / "dynavista_matlab_benchmarks.csv"

# Allow importing dynavista from the project root without a full install
sys.path.insert(0, str(PROJECT_ROOT))

from dynavista import PlotConfig
from dynavista.benchmarks import (
    compare_to_matlab,
    plot_wall_clock,
    scaling_vs_nodes,
    plot_scaling,
    throughput_vs_nins,
    plot_throughput,
)

FIGURES_DIR = SCRIPT_DIR
FIGURES_DIR.mkdir(exist_ok=True)


# ---------------------------------------------------------------------------
# Helper: load a dynavista_config_*.py from an examples sub-directory
# ---------------------------------------------------------------------------

def _save_summary_and_raw(df, times_col, stem, id_cols):
    """Write a clean summary CSV (per-repeat list dropped) plus a tidy raw CSV
    with one row per timing repeat, so ALL raw data is available for your own
    statistics. Returns (summary_path, raw_path)."""
    summary = df.drop(columns=[times_col]) if times_col in df.columns else df
    summary_path = FIGURES_DIR / f"{stem}_data.csv"
    summary.to_csv(summary_path, index=False)
    raw_path = None
    if times_col in df.columns:
        raw = df[id_cols + [times_col]].explode(times_col).reset_index(drop=True)
        raw = raw.rename(columns={times_col: "time_s"})
        raw["repeat"] = raw.groupby(id_cols).cumcount() + 1
        raw = raw[id_cols + ["repeat", "time_s"]]
        raw_path = FIGURES_DIR / f"{stem}_raw.csv"
        raw.to_csv(raw_path, index=False)
    return summary_path, raw_path


def _load_config(network_key: str):
    """
    Import the dynavista_config_<network_key>.py from examples/<network_key>/.

    Returns the module so callers can access RULES, NODE_NAMES, NINS, etc.
    """
    config_path = EXAMPLES_DIR / network_key / f"dynavista_config_{network_key}.py"
    if not config_path.exists():
        raise FileNotFoundError(f"Config not found: {config_path}")
    spec = importlib.util.spec_from_file_location(f"config_{network_key}", config_path)
    mod  = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _build_network_dict(network_key: str, name_override: str = None) -> dict:
    """
    Build a networks-list entry for compare_to_matlab() from an example config.
    """
    cfg = _load_config(network_key)
    return {
        "name":       name_override or network_key,
        "rules":      cfg.RULES,
        "node_names": cfg.NODE_NAMES,
        "nins":       cfg.NINS,
        "nsteps":     cfg.NSTEPS,
        "noise":      cfg.NOISE,
    }


# ---------------------------------------------------------------------------
# Network ordering for Fig 1: ascending n_nodes
# TLGL6 (6), PCC_small (22), KLK (38), TLGL_large (60), PCC_large (69)
# ---------------------------------------------------------------------------

NETWORK_KEYS_ORDERED = [
    "TLGL6",
    "PCC_small",
    "KLK",
    "TLGL_large",
    "PCC_large",
]

# n_nodes for the x-axis labels
NETWORK_N_NODES = {
    "TLGL6":     6,
    "PCC_small": 22,
    "KLK":       38,
    "TLGL_large": 60,
    "PCC_large": 69,
}


# ---------------------------------------------------------------------------
# Locate MATLAB CSV - search a few candidate locations
# ---------------------------------------------------------------------------

def _find_matlab_csv() -> Path:
    candidates = [
        MATLAB_CSV,                                       # data/dynavista_matlab_benchmarks.csv (canonical location)
        PROJECT_ROOT / "dynavista_matlab_benchmarks.csv",
        Path("dynavista_matlab_benchmarks.csv"),
    ]
    for p in candidates:
        if p.exists():
            return p.resolve()
    raise FileNotFoundError(
        "dynavista_matlab_benchmarks.csv not found. "
        "Place it in the project root or alongside generate_figures.py."
    )


# ---------------------------------------------------------------------------
# Figure 1 - Wall-clock comparison
# ---------------------------------------------------------------------------

def generate_fig1(networks: list[dict], matlab_csv: Path) -> None:
    print("Generating Figure 1: wall-clock comparison...")
    t0 = time.perf_counter()

    df = compare_to_matlab(networks, str(matlab_csv))

    # Re-order rows to match desired network order
    order_map = {name: i for i, name in enumerate(NETWORK_KEYS_ORDERED)}
    df["_order"] = df["network"].map(order_map)
    df = df.sort_values(["_order", "operation"]).drop(columns=["_order"])

    s_path, r_path = _save_summary_and_raw(df, "dynavista_times_s", "fig1_wall_clock", ["network", "operation"])
    print(f"  Fig 1 data - {s_path}")
    print(f"  Fig 1 raw  - {r_path}")

    cfg = PlotConfig(
        figsize=(12, 6),
        dpi=300,
        fontsize=12,
        save_path=str(FIGURES_DIR / "fig1_wall_clock.pdf"),
        save_format="pdf",
        show=False,
    )
    plot_wall_clock(df, plot_cfg=cfg)

    elapsed = time.perf_counter() - t0
    print(f"  Fig 1 done in {elapsed:.1f}s - {FIGURES_DIR/'fig1_wall_clock.pdf'}")
    return df


# ---------------------------------------------------------------------------
# Figure 2 - Scaling analysis
# ---------------------------------------------------------------------------

def generate_fig2() -> None:
    print("Generating Figure 2: scaling vs. network size...")
    t0 = time.perf_counter()

    df_scale = scaling_vs_nodes(
        n_list    = [5, 10, 20, 38, 60, 69, 100, 150, 200, 300, 500, 1000, 1500, 2000],
        nins      = 3000,
        nsteps    = 20,
        noise     = 0.01,
        n_repeats = 5,
        operations= ["sim", "sim_noise"],
    )

    s_path, r_path = _save_summary_and_raw(df_scale, "times_s", "fig2_scaling", ["n_nodes", "operation"])
    print(f"  Fig 2 data - {s_path}")
    print(f"  Fig 2 raw  - {r_path}")

    real_nets = {name: n for name, n in NETWORK_N_NODES.items()}

    cfg = PlotConfig(
        figsize=(8, 6),
        dpi=300,
        fontsize=12,
        save_path=str(FIGURES_DIR / "fig2_scaling.pdf"),
        save_format="pdf",
        show=False,
    )
    plot_scaling(df_scale, real_networks=real_nets, plot_cfg=cfg)

    elapsed = time.perf_counter() - t0
    print(f"  Fig 2 done in {elapsed:.1f}s - {FIGURES_DIR/'fig2_scaling.pdf'}")


# ---------------------------------------------------------------------------
# Figure 3 - Throughput (KLK network)
# ---------------------------------------------------------------------------

def generate_fig3() -> None:
    print("Generating Figure 3: throughput vs. ensemble size (KLK)...")
    t0 = time.perf_counter()

    klk = _build_network_dict("KLK")

    df_tp = throughput_vs_nins(
        rules      = klk["rules"],
        node_names = klk["node_names"],
        nins_list  = [100, 500, 1000, 2000, 3000, 5000, 10000],
        nsteps     = 300,
        noise      = 0.01,
        n_repeats  = 5,
    )

    s_path, r_path = _save_summary_and_raw(df_tp, "times_s", "fig3_throughput", ["nins", "operation"])
    print(f"  Fig 3 data - {s_path}")
    print(f"  Fig 3 raw  - {r_path}")

    cfg = PlotConfig(
        figsize=(10, 5),
        dpi=300,
        fontsize=12,
        save_path=str(FIGURES_DIR / "fig3_throughput.pdf"),
        save_format="pdf",
        show=False,
    )
    plot_throughput(df_tp, plot_cfg=cfg)

    elapsed = time.perf_counter() - t0
    print(f"  Fig 3 done in {elapsed:.1f}s - {FIGURES_DIR/'fig3_throughput.pdf'}")


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main() -> None:
    print("=" * 60)
    print("dynavista benchmark figure generation")
    print("=" * 60)

    matlab_csv = _find_matlab_csv()
    print(f"MATLAB CSV: {matlab_csv}")

    # Load all five networks from example configs
    networks = [_build_network_dict(key) for key in NETWORK_KEYS_ORDERED]
    print(f"Networks: {[n['name'] for n in networks]}")
    print()

    t_total = time.perf_counter()

    generate_fig1(networks, matlab_csv)
    print()
    generate_fig2()
    print()
    generate_fig3()
    print()

    total = time.perf_counter() - t_total
    print("=" * 60)
    print(f"All figures complete in {total:.1f}s")
    print(f"Output directory: {FIGURES_DIR}")
    print("=" * 60)


if __name__ == "__main__":
    main()
