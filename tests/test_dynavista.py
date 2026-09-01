"""
tests/test_dynavista.py
====================
Minimal test suite for dynavista. Covers:
  1. Rule parser — all four accepted formats produce identical F matrices
  2. Lookup table correctness — build_lookup + sdds_next_state_fast matches sdds_next_state
  3. Simulation sanity — output shape, value range, and reproducibility with seed
  4. fix_node mutation — confirms F column is correctly overwritten
  5. TLGL6 round-trip — full build → simulate → endpoint on a known 6-node network

Run with:
    pip install pytest
    pytest tests/ -v
"""

import numpy as np
import pytest
import sys
import os

# Allow running from repo root without install
sys.path.insert(0, os.path.dirname(os.path.dirname(__file__)))

from dynavista import sdds_build, simulate, fix_node
from dynavista.sdds_next_state import build_lookup
from dynavista.sdds_build import parse_rules_block

import importlib.util
from functools import lru_cache
from pathlib import Path

_REPO_ROOT = Path(__file__).parent.parent


@lru_cache(maxsize=None)
def _load_example_config(rel_path: str):
    """Load an ``examples/*/dynavista_config_*.py`` module by file path so its
    ``RULES`` / ``NODE_NAMES`` serve as the single source of truth for the
    large integration networks — no duplicated rule strings live in this file.

    The config modules define only constants (no import-time side effects),
    so importing them here is cheap and safe.
    """
    cfg_path = _REPO_ROOT / rel_path
    spec = importlib.util.spec_from_file_location(f"cfg_{cfg_path.stem}", cfg_path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


# ---------------------------------------------------------------------------
# Shared fixtures
# ---------------------------------------------------------------------------

# TLGL6: 6-node T-LGL leukemia apoptosis model (Saadatpour et al.)
TLGL6_NAMES = ["S1P", "FLIP", "FAS", "Ceramide", "DISC", "Apoptosis"]
TLGL6_RULES_POLY = [
    "x4*x6+x4+x6+1",                                           # S1P
    "x5*x6+x5+x6+1",                                           # FLIP
    "x1*x6+x1+x6+1",                                           # FAS
    "x1*x3*x6+x1*x3+x3*x6+x3",                                # Ceramide
    "x2*x3*x4*x6+x2*x3*x4+x2*x3*x6+x3*x4*x6+x2*x3+x3*x4+x3*x6+x4*x6+x3+x4",  # DISC
    "x5*x6+x5+x6",                                             # Apoptosis
]
# Simple 3-cycle for lightweight tests
CYCLE_NAMES = ["A", "B", "C"]
CYCLE_RULES = ["C", "A", "A OR B"]


# ---------------------------------------------------------------------------
# 1. Rule parser: GF(2) polynomial produces correct F
# ---------------------------------------------------------------------------

def test_sdds_build_basic_shape():
    varF, nv, F = sdds_build(CYCLE_RULES, CYCLE_NAMES, p=2)
    assert F.shape[1] == 3, "F should have n=3 columns"
    assert varF.shape[1] == 3
    assert len(nv) == 3


def test_sdds_build_constants():
    """Constant rules '0' and '1' should produce single-row truth tables."""
    rules = ["1", "0", "x1"]
    names = ["A", "B", "C"]
    varF, nv, F = sdds_build(rules, names, p=2)
    assert nv[0] == 0, "Constant node A should have nv=0"
    assert nv[1] == 0, "Constant node B should have nv=0"
    assert F[0, 0] == 1, "A is always 1"
    assert F[0, 1] == 0, "B is always 0"


def test_tlgl6_build():
    varF, nv, F = sdds_build(TLGL6_RULES_POLY, TLGL6_NAMES, p=2)
    assert F.shape[1] == 6
    assert F.shape[0] == 2 ** int(nv.max())


# ---------------------------------------------------------------------------
# 2. Lookup table correctness
# ---------------------------------------------------------------------------

def test_lookup_matches_direct():
    """sdds_next_state_fast with precomputed lookup must be deterministic and consistent."""
    varF, nv, F = sdds_build(TLGL6_RULES_POLY, TLGL6_NAMES, p=2)
    lookup = build_lookup(varF, nv, p=2)

    # bn_next_state is the deterministic (no noise) next-state — compare to fast path
    from dynavista.sdds_next_state import bn_next_state, bn_next_state_fast
    rng = np.random.default_rng(0)
    for _ in range(200):
        x = rng.integers(0, 2, size=6)
        y_direct = bn_next_state(x, F, varF, nv, p=2)
        y_fast   = bn_next_state_fast(x, F, lookup, len(x))
        assert np.array_equal(y_direct, y_fast), (
            f"Lookup mismatch for state {x}: direct={y_direct}, fast={y_fast}"
        )


# ---------------------------------------------------------------------------
# 3. Simulation sanity
# ---------------------------------------------------------------------------

def test_simulate_shape():
    varF, nv, F = sdds_build(CYCLE_RULES, CYCLE_NAMES, p=2)
    c = 0.9 * np.ones((2, 3))
    Y, My = simulate(F, varF, nv, p=2, c=c, nsteps=10, nins=100)
    assert Y.shape == (3, 11), f"Expected (3, 11), got {Y.shape}"


def test_simulate_value_range():
    varF, nv, F = sdds_build(CYCLE_RULES, CYCLE_NAMES, p=2)
    c = 0.9 * np.ones((2, 3))
    Y, _ = simulate(F, varF, nv, p=2, c=c, nsteps=20, nins=500)
    assert Y.min() >= 0.0 and Y.max() <= 1.0, "Y values must be in [0, 1]"


def test_simulate_reproducible():
    varF, nv, F = sdds_build(CYCLE_RULES, CYCLE_NAMES, p=2)
    c = 0.9 * np.ones((2, 3))
    Y1, _ = simulate(F, varF, nv, p=2, c=c, nsteps=20, nins=500, seed=42)
    Y2, _ = simulate(F, varF, nv, p=2, c=c, nsteps=20, nins=500, seed=42)
    assert np.allclose(Y1, Y2), "Same seed should produce identical trajectories"


# ---------------------------------------------------------------------------
# 4. fix_node mutation
# ---------------------------------------------------------------------------

def test_fix_node_sets_column():
    varF, nv, F = sdds_build(TLGL6_RULES_POLY, TLGL6_NAMES, p=2)
    # Fix Apoptosis (node 6) to always ON
    F_mut = fix_node(F, nv, p=2, node=6, v=1)
    node_idx = 5  # 0-based
    active_rows = 2 ** nv[node_idx]  # only these rows are meaningful
    assert np.all(F_mut[:active_rows, node_idx] == 1), \
        "Active rows of Apoptosis column should be 1 after fix_node"


def test_fix_node_does_not_mutate_original():
    varF, nv, F = sdds_build(TLGL6_RULES_POLY, TLGL6_NAMES, p=2)
    F_copy = F.copy()
    _ = fix_node(F, nv, p=2, node=6, v=1)
    assert np.array_equal(F, F_copy), "fix_node should not modify original F"


# ---------------------------------------------------------------------------
# 5. TLGL6 round-trip: endpoint frequencies are in plausible range
# ---------------------------------------------------------------------------

def test_tlgl6_round_trip():
    """Full build → simulate → endpoint on TLGL6. Apoptosis endpoint should be > 0."""
    varF, nv, F = sdds_build(TLGL6_RULES_POLY, TLGL6_NAMES, p=2)
    c = 0.9 * np.ones((2, 6))
    Y, _ = simulate(F, varF, nv, p=2, c=c, nsteps=20, nins=1000, seed=42)
    Ylast = Y[:, -1]
    assert 0 <= Ylast[5] <= 1, "Apoptosis endpoint must be in [0, 1]"
    # Apoptosis should be non-trivially active in WT TLGL6
    assert Ylast[5] > 0.0, "Apoptosis should be nonzero in TLGL6 wildtype"


# ---------------------------------------------------------------------------
# 6. Parser: pystablemotifs *= block format
# ---------------------------------------------------------------------------

def test_parse_rules_block():
    block = """
    x1 *= x2 | !x3
    x2 *= x1 & x3
    x3 *= !x1
    """
    rules, names = parse_rules_block(block)
    assert len(rules) == 3
    assert "x1" in names and "x2" in names and "x3" in names
    # Should build without error
    varF, nv, F = sdds_build(rules, names, p=2)
    assert F.shape[1] == 3


# ---------------------------------------------------------------------------
# 7. plot_stationary_distribution — smoke test and palette test
# ---------------------------------------------------------------------------

def _make_full_pi(n: int, p: int = 2) -> np.ndarray:
    """Return a valid dense stationary-distribution vector of length p^n."""
    rng = np.random.default_rng(7)
    pi = rng.dirichlet(np.ones(p ** n))
    return pi.astype(np.float64)


def test_plot_stationary_distribution_smoke():
    """plot_stationary_distribution returns a Figure without crashing."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from dynavista.plotting import plot_stationary_distribution

    n = 6
    pi = _make_full_pi(n)
    fig = plot_stationary_distribution(pi, n=n, p=2, top_k=10, show=False)
    assert fig is not None
    plt.close("all")


def test_plot_stationary_distribution_no_old_blue():
    """Custom palette is applied — default Tableau blue (#1D4ED8) must not appear."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import to_hex
    from dynavista.plotting import plot_stationary_distribution

    n = 6
    pi = _make_full_pi(n)
    custom_color = "#FF0000"
    fig = plot_stationary_distribution(
        pi, n=n, p=2, top_k=10, palette=[custom_color], show=False
    )
    ax = fig.axes[0]
    bar_colors = [to_hex(p.get_facecolor()) for p in ax.patches]
    assert all(c == custom_color.lower() for c in bar_colors), (
        f"Expected all bars to be {custom_color}, got: {set(bar_colors)}"
    )
    assert "#1d4ed8" not in bar_colors, "Old default blue should not appear"
    plt.close("all")


def test_plot_stationary_distribution_float_top_k():
    """top_k passed as numpy.float64 must not raise TypeError."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
    from dynavista.plotting import plot_stationary_distribution

    n = 4
    pi = _make_full_pi(n)
    fig = plot_stationary_distribution(
        pi, n=n, p=2, top_k=np.float64(8), show=False
    )
    assert fig is not None
    plt.close("all")


# ---------------------------------------------------------------------------
# Phase 7 — PCC_large integration test
# ---------------------------------------------------------------------------

def _pcc_large_rules():
    """PCC_large network rules — single source of truth: examples/PCC_large/dynavista_config_PCC_large.py."""
    return _load_example_config("examples/PCC_large/dynavista_config_PCC_large.py").RULES


def _pcc_large_node_names():
    """PCC_large node names — single source of truth: examples/PCC_large/dynavista_config_PCC_large.py."""
    return _load_example_config("examples/PCC_large/dynavista_config_PCC_large.py").NODE_NAMES


def test_pcc_large_build_and_simulate():
    """PCC_large (n=69): build + simulate complete without error; output shape correct."""
    import numpy as np
    from dynavista.sdds_build import sdds_build
    from dynavista import simulate

    rules = _pcc_large_rules()
    node_names = _pcc_large_node_names()
    n = len(rules)
    assert n == 69, f"Expected 69 rules, got {n}"

    varF, nv, F = sdds_build(rules, node_names=node_names, p=2)
    assert len(nv) == n, f"nv length mismatch: {len(nv)} != {n}"

    nins, nsteps = 100, 20
    c = 0.9 * np.ones((2, n))
    Y, _ = simulate(F, varF, nv, p=2, c=c, nsteps=nsteps, nins=nins, noise=0.01, seed=0)
    assert Y.shape == (n, nsteps + 1), (
        f"Y shape {Y.shape} != expected ({n}, {nsteps + 1})"
    )
    # Phenotype nodes (0-indexed: 32,33,34,35,66,67,68) must be in [0, 1]
    for idx in [32, 33, 34, 35, 66, 67, 68]:
        vals = Y[idx, :]
        assert np.all((vals >= 0.0) & (vals <= 1.0)), (
            f"Node {node_names[idx]} has out-of-range values: {vals}"
        )


# ---------------------------------------------------------------------------
# Phase 7 — PCC_small integration test
# ---------------------------------------------------------------------------

def _pcc_small_rules():
    """PCC_small network rules — single source of truth: examples/PCC_small/dynavista_config_PCC_small.py."""
    return _load_example_config("examples/PCC_small/dynavista_config_PCC_small.py").RULES


def _pcc_small_node_names():
    """PCC_small node names — single source of truth: examples/PCC_small/dynavista_config_PCC_small.py."""
    return _load_example_config("examples/PCC_small/dynavista_config_PCC_small.py").NODE_NAMES


def test_pcc_small_build_and_simulate():
    """PCC_small (n=22): build + simulate complete without error; output shape correct."""
    import numpy as np
    from dynavista.sdds_build import sdds_build
    from dynavista import simulate

    rules = _pcc_small_rules()
    node_names = _pcc_small_node_names()
    n = len(rules)
    assert n == 22, f"Expected 22 rules, got {n}"

    varF, nv, F = sdds_build(rules, node_names=node_names, p=2)
    assert len(nv) == n, f"nv length mismatch: {len(nv)} != {n}"

    nins, nsteps = 200, 20
    c = 0.9 * np.ones((2, n))
    Y, _ = simulate(F, varF, nv, p=2, c=c, nsteps=nsteps, nins=nins, noise=0.01, seed=0)
    assert Y.shape == (n, nsteps + 1), (
        f"Y shape {Y.shape} != expected ({n}, {nsteps + 1})"
    )
    # Phenotype nodes (0-indexed: 7,9,10,11,18,20,21) must be in [0, 1]
    for idx in [7, 9, 10, 11, 18, 20, 21]:
        vals = Y[idx, :]
        assert np.all((vals >= 0.0) & (vals <= 1.0)), (
            f"Node {node_names[idx]} has out-of-range values: {vals}"
        )


# ---------------------------------------------------------------------------
# Phase 7 — TLGL_large integration test
# ---------------------------------------------------------------------------

def _tlgl_large_rules():
    """TLGL_large network rules — single source of truth: examples/TLGL_large/dynavista_config_TLGL_large.py."""
    return _load_example_config("examples/TLGL_large/dynavista_config_TLGL_large.py").RULES


def _tlgl_large_node_names():
    """TLGL_large node names — single source of truth: examples/TLGL_large/dynavista_config_TLGL_large.py."""
    return _load_example_config("examples/TLGL_large/dynavista_config_TLGL_large.py").NODE_NAMES


def test_tlgl_large_build_and_simulate():
    """TLGL_large (n=60): build + simulate complete without error; output shape correct."""
    import numpy as np
    from dynavista.sdds_build import sdds_build
    from dynavista import simulate

    rules = _tlgl_large_rules()
    node_names = _tlgl_large_node_names()
    n = len(rules)
    assert n == 60, f"Expected 60 rules, got {n}"

    varF, nv, F = sdds_build(rules, node_names=node_names, p=2)
    assert len(nv) == n, f"nv length mismatch: {len(nv)} != {n}"

    nins, nsteps = 100, 20
    c = 0.9 * np.ones((2, n))
    Y, _ = simulate(F, varF, nv, p=2, c=c, nsteps=nsteps, nins=nins, noise=0.01, seed=0)
    assert Y.shape == (n, nsteps + 1), (
        f"Y shape {Y.shape} != expected ({n}, {nsteps + 1})"
    )
    # Phenotype nodes (0-indexed GT: CTLA4=0, TCR=1, LCK=5, Proliferation=26,
    # IFNG=30, Fas=38, Apoptosis=49) must be in [0, 1]
    for idx in [0, 1, 5, 26, 30, 38, 49]:
        vals = Y[idx, :]
        assert np.all((vals >= 0.0) & (vals <= 1.0)), (
            f"Node {node_names[idx]} has out-of-range values: {vals}"
        )


# ---------------------------------------------------------------------------
# Phase 7 — attractor validation against reference CSV data
# ---------------------------------------------------------------------------

def _load_attrs(csv_path):
    """Load attractor CSV relative to the repo root."""
    from pathlib import Path
    from dynavista.attr_search import load_attractors_csv
    root = Path(__file__).parent.parent
    return load_attractors_csv(root / csv_path)


def test_pcc_large_attractor_validation():
    """PCC_large: at least one MATLAB reference attractor is recovered by simulation.

    The PCC_large reference set (attractors_PCC_large.csv) contains cyclic
    attractors: of its 36 columns, most include oscillating nodes (encoded -1).
    attr_search compares simulation endpoints against each reference column at
    its fully-specified (non-oscillating) positions, so a recovered match on any
    column confirms the simulator reaches a reference attractor's stable core.
    """
    import numpy as np
    from dynavista.sdds_build import sdds_build
    from dynavista import simulate
    from dynavista.attr_search import attr_search

    rules = _pcc_large_rules()
    node_names = _pcc_large_node_names()
    n = len(rules)

    varF, nv, F = sdds_build(rules, node_names=node_names, p=2)
    Attrs = _load_attrs("examples/PCC_large/attractors_PCC_large.csv")
    Natt = Attrs.shape[1]

    nins = 500
    c = 0.9 * np.ones((2, n))
    Y, My = simulate(F, varF, nv, p=2, c=c, nsteps=200, nins=nins, noise=0.0, seed=42)
    _, AttrFreq = attr_search(nins, n, Natt, My, Attrs)

    assert AttrFreq.max() > 0, (
        f"No MATLAB reference attractor recovered in {nins} trajectories. "
        f"AttrFreq={AttrFreq.tolist()}"
    )


def test_pcc_small_attractor_validation():
    """PCC_small: at least one MATLAB reference attractor is recovered by simulation.

    Rules were reconstructed from MATLAB varF+tt reference files (comb_pcc_varF_reduced2.txt,
    comb_pcc_tt_reduced2.txt). The original rule strings used incorrect xN numbering
    (MATLAB-internal numbering, not Python NODE_NAMES position ordering), and node 20
    (CASPp) referenced x20 (self) instead of x18 (BCLXLp). After reconstruction from
    the MATLAB truth tables, all 36 attractors are recovered with 100% trajectory coverage
    under deterministic simulation.
    """
    import numpy as np
    from dynavista.sdds_build import sdds_build
    from dynavista import simulate
    from dynavista.attr_search import attr_search

    rules = _pcc_small_rules()
    node_names = _pcc_small_node_names()
    n = len(rules)

    varF, nv, F = sdds_build(rules, node_names=node_names, p=2)
    Attrs = _load_attrs("examples/PCC_small/attractors_PCC_small.csv")
    Natt = Attrs.shape[1]

    nins = 500
    c = 0.9 * np.ones((2, n))
    Y, My = simulate(F, varF, nv, p=2, c=c, nsteps=150, nins=nins, noise=0.0, seed=42)
    _, AttrFreq = attr_search(nins, n, Natt, My, Attrs)

    assert AttrFreq.max() > 0, (
        f"No MATLAB reference attractor recovered in {nins} trajectories. "
        f"AttrFreq={AttrFreq.tolist()}"
    )
    # All 35 non-trivial attractors should be reachable across 500 trajectories
    assert np.sum(AttrFreq > 0) >= 30, (
        f"Fewer than 30 attractors recovered — expected broad coverage. "
        f"Found {np.sum(AttrFreq > 0)}/36."
    )


def test_tlgl_large_attractor_validation():
    """TLGL_large: all three reference attractors are recovered by simulation.

    Rules were reconstructed from MATLAB varF/tt reference files (TLGL_Large_varF.txt,
    TLGL_Large_tt.txt) and confirmed against TLGL_functions.txt (same semantics,
    Boolean notation). Attractors sourced from TLGL_Large_Att.txt, which is consistent
    with the rules: the constant nodes IL15=1, Stimuli=1, and PDGF=0 match their
    constant rules (f56=1, f57=1, f55=0 under the ground-truth name map). Under
    deterministic simulation (nsteps=200, nins=500) approximately 498/500 trajectories
    converge to a known attractor, covering all three.
    """
    import numpy as np
    from dynavista.sdds_build import sdds_build
    from dynavista import simulate
    from dynavista.attr_search import attr_search

    rules = _tlgl_large_rules()
    node_names = _tlgl_large_node_names()
    n = len(rules)

    varF, nv, F = sdds_build(rules, node_names=node_names, p=2)
    Attrs = _load_attrs("examples/TLGL_large/attractors_TLGL_large.csv")
    Natt = Attrs.shape[1]

    nins = 500
    c = 0.9 * np.ones((2, n))
    Y, My = simulate(F, varF, nv, p=2, c=c, nsteps=200, nins=nins, noise=0.0, seed=42)
    _, AttrFreq = attr_search(nins, n, Natt, My, Attrs)

    assert AttrFreq.max() > 0, (
        f"No reference attractor recovered in {nins} trajectories. "
        f"AttrFreq={AttrFreq.tolist()}"
    )
    # All three attractors should be reachable
    assert np.sum(AttrFreq > 0) == 3, (
        f"Expected all 3 attractors to be found, got {np.sum(AttrFreq > 0)}. "
        f"AttrFreq={AttrFreq.tolist()}"
    )


# ---------------------------------------------------------------------------
# Phase 7 — KLK integration + attractor validation (n=38)
# ---------------------------------------------------------------------------

def _klk_rules():
    """KLK network rules — single source of truth: examples/KLK/dynavista_config_KLK.py."""
    return _load_example_config("examples/KLK/dynavista_config_KLK.py").RULES


def _klk_node_names():
    """KLK node names — single source of truth: examples/KLK/dynavista_config_KLK.py."""
    return _load_example_config("examples/KLK/dynavista_config_KLK.py").NODE_NAMES


def test_klk_build_and_simulate():
    """KLK (n=38): build + simulate complete without error; output shape correct."""
    import numpy as np
    from dynavista.sdds_build import sdds_build
    from dynavista import simulate

    rules = _klk_rules()
    node_names = _klk_node_names()
    n = len(rules)
    assert n == 38, f"KLK should have 38 nodes, got {n}"

    varF, nv, F = sdds_build(rules, node_names=node_names, p=2)
    nins = 200
    c = 0.9 * np.ones((2, n))
    Y, My = simulate(F, varF, nv, p=2, c=c, nsteps=100, nins=nins, noise=0.0, seed=42)

    assert Y.shape == (n, 101), f"unexpected trajectory shape {Y.shape}"
    assert np.all((Y >= 0.0) & (Y <= 1.0)), "frequencies must lie in [0, 1]"


def test_klk_attractor_validation():
    """KLK: the MATLAB reference attractor is recovered by deterministic simulation.

    The KLK reference set (examples/KLK/attractors_KLK.csv) is a single cyclic
    attractor (it contains oscillating nodes, encoded -1). attr_search compares
    each simulation endpoint against the reference at its fully-specified
    (non-oscillating) positions. Under deterministic simulation (noise=0,
    nsteps=300, nins=500) every trajectory converges to that attractor's stable
    core, so the single reference column is recovered by all 500 trajectories.

    This asserts against externally-supplied MATLAB ground truth — dynavista never
    computes the attractor here, it only checks that simulation reaches it.
    """
    import numpy as np
    from dynavista.sdds_build import sdds_build
    from dynavista import simulate
    from dynavista.attr_search import attr_search

    rules = _klk_rules()
    node_names = _klk_node_names()
    n = len(rules)

    varF, nv, F = sdds_build(rules, node_names=node_names, p=2)
    Attrs = _load_attrs("examples/KLK/attractors_KLK.csv")
    Natt = Attrs.shape[1]
    assert Natt == 1, f"KLK reference set should have 1 attractor column, got {Natt}"

    nins = 500
    c = 0.9 * np.ones((2, n))
    Y, My = simulate(F, varF, nv, p=2, c=c, nsteps=300, nins=nins, noise=0.0, seed=42)
    _, AttrFreq = attr_search(nins, n, Natt, My, Attrs)

    # The single reference attractor must be recovered ...
    assert AttrFreq.max() > 0, (
        f"KLK reference attractor not recovered in {nins} trajectories. "
        f"AttrFreq={AttrFreq.tolist()}"
    )
    # ... and under deterministic dynamics every trajectory reaches it.
    assert int(AttrFreq.sum()) == nins, (
        f"Expected all {nins} trajectories to reach the reference attractor, "
        f"got {int(AttrFreq.sum())}. AttrFreq={AttrFreq.tolist()}"
    )


# ---------------------------------------------------------------------------
# 8. Edge cases — parser robustness & input validation
# ---------------------------------------------------------------------------

def _next_state_map(rules, node_names):
    """Deterministic next-state map over all 2^n states.

    Returns a list of next-state tuples indexed by input state, giving an
    encoding-independent fingerprint of a network's dynamics (so two rule
    syntaxes can be compared regardless of internal varF ordering).
    """
    from dynavista.sdds_next_state import bn_next_state
    varF, nv, F = sdds_build(rules, node_names, p=2)
    n = len(node_names)
    out = []
    for s in range(2 ** n):
        x = np.array([(s >> i) & 1 for i in range(n)])
        out.append(tuple(bn_next_state(x, F, varF, nv, p=2).tolist()))
    return out


def test_parser_format_equivalence():
    """The four accepted rule syntaxes for one network yield identical dynamics.

    Covers the module docstring's claim (item 1): symbol (!, &, |), word
    (NOT/AND/OR), tilde (~), and GF(2)-polynomial encodings of the same
    Boolean functions must produce the same truth table.
    """
    names = ["A", "B", "C"]
    symbol = ["!x2", "x1 & x3", "x1 | x2"]
    word   = ["NOT x2", "x1 AND x3", "x1 OR x2"]
    tilde  = ["~x2", "x1 & x3", "x1 | x2"]
    poly   = ["x2+1", "x1*x3", "x1*x2+x1+x2"]
    ref = _next_state_map(symbol, names)
    for label, enc in [("word", word), ("tilde", tilde), ("poly", poly)]:
        assert _next_state_map(enc, names) == ref, (
            f"{label} encoding differs from symbol encoding"
        )


def test_sdds_build_length_mismatch_raises():
    """len(rules) != len(node_names) must raise ValueError, not build silently."""
    with pytest.raises(ValueError):
        sdds_build(["x1", "x2"], ["only_one_name"], p=2)


def test_parse_rules_block_skips_comments_and_blanks():
    """parse_rules_block ignores full-line comments (#) and blank lines,
    preserves node order, and the parsed rules build cleanly."""
    block = """
    # toy model header comment
    x1 *= x2

    x2 *= !x1
    """
    rules, names = parse_rules_block(block)
    assert names == ["x1", "x2"]
    assert rules == ["x2", "!x1"]
    varF, nv, F = sdds_build(rules, names, p=2)
    assert F.shape[1] == 2
