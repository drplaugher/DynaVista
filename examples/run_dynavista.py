"""
run_dynavista.py  —  one-click runner for every bundled example model.

Click Run (Spyder/VS Code) or ``python run_dynavista.py`` and wait. For each
model it runs the full configured pipeline (build -> simulate -> sweep ->
stationary -> attractors) via ``run_from_config``, writing figures and tables to
that model's own ``dynavista_output/`` folder, then adds three worked
mutation/control examples using the SDDS API:

    (1) a single fixed node            fix_node(model, node, v)
    (2) multiple fixed nodes           fix_node(model, [(n1, v1), (n2, v2), ...])
    (3) a control screen               test several control options and report
                                       which one best moves a target phenotype

The example tables are written to ``dynavista_output/mutation_control_examples/``
in each model's folder. Everything is driven by the existing
``dynavista_config_<MODEL>.py`` files — edit those, not this script, to change a
network or its mutations/controls.

Run a subset by editing MODELS below. No other files need editing.
"""

# %% Settings
import os
import sys
from pathlib import Path

# Models to run (folder names under examples/). Trim this list to run fewer.
MODELS = ["TLGL6", "PCC_small", "KLK", "TLGL_large", "PCC_large"]

# Target phenotype for the control screen: {model: node name to maximize}.
# Any model not listed defaults to the LAST entry of its PHENOTYPE_NODES.
TARGET_PHENOTYPE = {
    "TLGL6": "Apoptosis",     # therapeutic goal: drive apoptosis
    "KLK":   "Cell_Death",    # therapeutic goal: drive cell death
}

# Initializations for the example simulations (kept modest for speed; the full
# pipeline above uses each config's own NINS).
EXAMPLE_NINS = 500


# %% Imports (with a fallback so the script runs from a source checkout too)
EXAMPLES_DIR = Path(__file__).resolve().parent
REPO_ROOT = EXAMPLES_DIR.parent
try:
    import dynavista  # noqa: F401
except ModuleNotFoundError:
    sys.path.insert(0, str(REPO_ROOT))

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")  # headless: save figures, never block on a window

from dynavista import SDDS, sdds_build, simulate, fix_node
from dynavista.config import run_from_config, load_config


# %% Helpers
def _name(cfg, nid):
    """1-indexed node id -> display name (falls back to x<id>)."""
    names = getattr(cfg, "NODE_NAMES", []) or []
    return names[nid - 1] if 0 < nid <= len(names) else f"x{nid}"


def _lab(cfg, nid, v):
    return f"{_name(cfg, nid)}={'ON' if int(v) else 'OFF'}"


def _sim_endpoints(model, cfg, c, nins, seed):
    """Simulate an SDDS model and return the endpoint frequency per node."""
    n = len(cfg.NODE_NAMES)
    Y, _ = simulate(model.F, model.varF, model.nv, model.p, c,
                    nsteps=cfg.NSTEPS, nins=nins,
                    noise=cfg.NOISE, seed=seed)
    return Y[:, -1]


def _single_demo(cfg):
    """Pick one (node, v) to showcase a single fixed node (prefer a mutation)."""
    cand = getattr(cfg, "MUTATION_CANDIDATES", None) or []
    if cand:
        return tuple(cand[0])
    for d in getattr(cfg, "MUTATION_MANUAL", []) or []:
        if d:
            k = next(iter(d)); return (k, d[k])
    cand = getattr(cfg, "CONTROL_CANDIDATES", None) or []
    if cand:
        return tuple(cand[0])
    return (1, 1)


def _multi_demo(cfg):
    """Pick a list of (node, v) to showcase several fixed nodes."""
    for d in getattr(cfg, "MUTATION_MANUAL", []) or []:
        if d and len(d) >= 2:
            return [(k, v) for k, v in d.items()]
    cand = getattr(cfg, "MUTATION_CANDIDATES", None) or []
    if len(cand) >= 2:
        return [tuple(x) for x in cand[:3]]
    for d in getattr(cfg, "CONTROL_MANUAL", []) or []:
        if d and len(d) >= 2:
            return [(k, v) for k, v in d.items()]
    # last resort: the single demo plus one other node held OFF
    s = _single_demo(cfg)
    other = 2 if s[0] != 2 else 1
    return [s, (other, 0)]


def _control_options(cfg):
    """A list of (label, {node: v}) control options for the screen.

    Prefer the curated CONTROL_MANUAL set (the modeller's intended interventions,
    e.g. FLIP=OFF & FAS=ON for TLGL6); then CONTROL_CANDIDATES; then a fallback.
    """
    manual = [d for d in (getattr(cfg, "CONTROL_MANUAL", []) or []) if d]
    if manual:
        return [(" & ".join(_lab(cfg, k, v) for k, v in d.items()), dict(d))
                for d in manual]
    cand = getattr(cfg, "CONTROL_CANDIDATES", None) or []
    if cand:
        return [(_lab(cfg, k, v), {k: v}) for k, v in cand]
    # fall back to knocking out a few mutation-candidate nodes
    muts = getattr(cfg, "MUTATION_CANDIDATES", None) or []
    if muts:
        return [(_lab(cfg, k, 0), {k: 0}) for k, _ in muts][:5]
    # final fallback: knock out the first few non-phenotype-readout nodes
    excl = set(getattr(cfg, "PHENOTYPE_NODES_FILTER", []) or [])
    nodes = [i for i in range(1, len(cfg.NODE_NAMES) + 1) if i not in excl][:3]
    return [(_lab(cfg, i, 0), {i: 0}) for i in nodes]


def _disease_background(cfg):
    """The background to test controls on, honoring the config's CONTROL_ON_MUTATIONS.

    When CONTROL_ON_MUTATIONS is False (the usual case) controls are screened on
    wildtype; when True, on the first defined mutation background.
    """
    if not getattr(cfg, "CONTROL_ON_MUTATIONS", False):
        return {}  # wildtype
    for d in getattr(cfg, "MUTATION_MANUAL", []) or []:
        if d:
            return dict(d)
    cand = getattr(cfg, "MUTATION_CANDIDATES", None) or []
    return {k: v for k, v in cand[:1]} if cand else {}


def _target_node(cfg, model_key):
    """(node_id, label) of the phenotype the control screen maximizes."""
    want = TARGET_PHENOTYPE.get(model_key)
    names = getattr(cfg, "NODE_NAMES", []) or []
    if want and want in names:
        nid = names.index(want) + 1
        return nid, want
    phen = getattr(cfg, "PHENOTYPE_NODES", None) or [(len(names), names[-1] if names else "x1")]
    nid, lab = phen[-1]
    return nid, lab


# %% Per-model runner
def run_examples(cfg, model_key, out_dir):
    """Three worked mutation/control examples for one model; writes CSVs to out_dir."""
    ex_dir = out_dir / "mutation_control_examples"
    ex_dir.mkdir(parents=True, exist_ok=True)

    n = len(cfg.NODE_NAMES)
    c = cfg.PROPENSITY * np.ones((2, n))
    seed = getattr(cfg, "SEED", None) or 42
    varF, nv, F = sdds_build(cfg.RULES, cfg.NODE_NAMES, p=cfg.P)
    base = SDDS(F, nv, varF, cfg.P, node_names=tuple(cfg.NODE_NAMES))
    phen = getattr(cfg, "PHENOTYPE_NODES", None) or [(i + 1, nm) for i, nm in enumerate(cfg.NODE_NAMES)]

    wt_end = _sim_endpoints(base, cfg, c, EXAMPLE_NINS, seed)

    def endpoints_row(label, end):
        row = {"condition": label}
        for nid, plab in phen:
            row[plab] = round(float(end[nid - 1]), 4)
        return row

    # (1) single fixed node
    s_node, s_val = _single_demo(cfg)
    m1 = fix_node(base, int(s_node), int(s_val))
    e1 = _sim_endpoints(m1, cfg, c, EXAMPLE_NINS, seed)
    df1 = pd.DataFrame([endpoints_row("wildtype", wt_end),
                        endpoints_row(_lab(cfg, s_node, s_val), e1)])
    df1.to_csv(ex_dir / "example1_single_fixed_node.csv", index=False)

    # (2) multiple fixed nodes
    multi = _multi_demo(cfg)
    m2 = fix_node(base, [(int(k), int(v)) for k, v in multi])
    e2 = _sim_endpoints(m2, cfg, c, EXAMPLE_NINS, seed)
    multi_lab = " & ".join(_lab(cfg, k, v) for k, v in multi)
    df2 = pd.DataFrame([endpoints_row("wildtype", wt_end),
                        endpoints_row(multi_lab, e2)])
    df2.to_csv(ex_dir / "example2_multiple_fixed_nodes.csv", index=False)

    # (3) control screen: test options on a disease background, pick the best
    tgt_id, tgt_lab = _target_node(cfg, model_key)
    bg = _disease_background(cfg)
    bg_model = fix_node(base, [(int(k), int(v)) for k, v in bg.items()]) if bg else base
    bg_label = (" & ".join(_lab(cfg, k, v) for k, v in bg.items())) if bg else "wildtype"
    bg_end = _sim_endpoints(bg_model, cfg, c, EXAMPLE_NINS, seed)

    rows = [{"control": f"(baseline: {bg_label})", tgt_lab: round(float(bg_end[tgt_id - 1]), 4)}]
    for label, ctrl in _control_options(cfg):
        m = fix_node(bg_model, [(int(k), int(v)) for k, v in ctrl.items()])
        e = _sim_endpoints(m, cfg, c, EXAMPLE_NINS, seed)
        rows.append({"control": label, tgt_lab: round(float(e[tgt_id - 1]), 4)})
    dfc = pd.DataFrame(rows)
    options = dfc.iloc[1:]
    best = options.loc[options[tgt_lab].idxmax()] if not options.empty else None
    dfc["is_best"] = [False] + [bool(best is not None and r[tgt_lab] == best[tgt_lab])
                                for _, r in options.iterrows()]
    dfc.to_csv(ex_dir / "example3_control_screen.csv", index=False)

    print(f"    (1) single fixed node : {_lab(cfg, s_node, s_val)}")
    print(f"    (2) multiple fixed    : {multi_lab}")
    print(f"    (3) control screen    : maximize {tgt_lab} on background [{bg_label}]")
    if best is not None:
        print(f"        best control -> {best['control']}  ({tgt_lab}={best[tgt_lab]})")

    return ex_dir


def filter_sweep(cfg, out_dir):
    """Write filtered copies of sweep tables, excluding PHENOTYPE_NODES_FILTER nodes."""
    flt = getattr(cfg, "PHENOTYPE_NODES_FILTER", None)
    if not flt:
        return None  # not defined for this model -> skip (per spec)
    excl_names = {_name(cfg, i) for i in flt}
    written = []
    for csv in sorted(out_dir.glob("sweep_delta*.csv")):
        if csv.stem.endswith("_filtered"):
            continue
        try:
            df = pd.read_csv(csv)
        except Exception:
            continue
        if "NodeName" not in df.columns:
            continue
        kept = df[~df["NodeName"].isin(excl_names)]
        dest = csv.with_name(csv.stem + "_filtered.csv")
        kept.to_csv(dest, index=False)
        written.append(dest.name)
    return written


# %% Main
def main(models=None):
    models = models or MODELS
    start_cwd = Path.cwd()
    summary = []
    for key in models:
        model_dir = EXAMPLES_DIR / key
        cfg_path = model_dir / f"dynavista_config_{key}.py"
        if not cfg_path.exists():
            print(f"[skip] {key}: no config at {cfg_path}")
            continue
        print(f"\n{'='*70}\n{key}\n{'='*70}")
        os.chdir(model_dir)
        try:
            cfg = load_config(cfg_path.name)
            out_dir = model_dir / getattr(cfg, "OUTPUT_DIR", "dynavista_output")

            # full configured pipeline -> OUTPUT_DIR
            print("  running full pipeline (run_from_config)...")
            run_from_config(cfg_path.name, show_figures=False, save_figures=True)

            # three worked mutation/control examples
            print("  mutation / control examples:")
            ex_dir = run_examples(cfg, key, out_dir)

            # honor PHENOTYPE_NODES_FILTER on the sweep output
            filtered = filter_sweep(cfg, out_dir)
            if filtered:
                print(f"    filtered sweep tables : {', '.join(filtered)}")

            summary.append((key, str(out_dir.relative_to(EXAMPLES_DIR)), "ok"))
        except Exception as exc:  # keep going; report at the end
            import traceback
            traceback.print_exc()
            summary.append((key, "-", f"FAILED: {exc}"))
        finally:
            os.chdir(start_cwd)

    print(f"\n{'='*70}\nSUMMARY\n{'='*70}")
    for key, loc, status in summary:
        print(f"  {key:12s} {status:10s} {loc}")

    # collate everything into one browsable HTML report
    try:
        import build_results_report
        report = build_results_report.build([k for k, _, s in summary if s == "ok"])
        print(f"\nResults report: {report}")
    except Exception as exc:  # never fail the run over the report
        print(f"\n[warn] results report not generated: {exc}")

    print("\nDone. Each model's results are in examples/<MODEL>/dynavista_output/")
    print("(mutation/control examples under .../dynavista_output/mutation_control_examples/);")
    print("open examples/results_report.html to browse everything in one page.")


if __name__ == "__main__":
    main()
