"""
test_attractor_validation.py — reference-attractor checks (no computation).

dynavista validates trajectories *against* externally-supplied reference
attractors (examples/*/attractors_*.csv); it does not compute attractors from
the rules. These tests confirm:

  1. the fully-specified TLGL6 reference states are genuine deterministic
     fixed points of the Python rules, and
  2. the lookup-built-once `bn_asparse` produces exactly the same transition
     vector as the state-by-state `bn_next_state` path (guards the efficiency
     change as behavior-preserving).

CSV convention (load_attractors_csv): rows = nodes in order, columns =
attractors, value -1 = oscillating node (limit-cycle member).
"""

import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from dynavista import sdds_build
from dynavista.markov import bn_asparse
from dynavista.sdds_next_state import bn_next_state

_REPO_ROOT = Path(__file__).parent.parent
_TLGL6 = _REPO_ROOT / "examples" / "TLGL6"


def _load_config():
    spec = importlib.util.spec_from_file_location(
        "cfg_tlgl6_attr", _TLGL6 / "dynavista_config_TLGL6.py"
    )
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


@pytest.fixture(scope="module")
def tlgl6():
    cfg = _load_config()
    varF, nv, F = sdds_build(cfg.RULES, cfg.NODE_NAMES, p=cfg.P)
    return cfg, F, varF, nv


def _reference_fixed_points():
    """Fully-specified reference attractor columns (no -1) as state tuples."""
    df = pd.read_csv(_TLGL6 / "attractors_TLGL6.csv")
    node_col = df.columns[0]
    cols = [c for c in df.columns if c != node_col]
    fps = set()
    for c in cols:
        vals = df[c].to_numpy()
        if not np.any(vals < 0):
            fps.add(tuple(int(v) for v in vals))
    return fps


def test_reference_states_are_fixed_points(tlgl6):
    """Each fully-specified reference state maps to itself deterministically."""
    _cfg, F, varF, nv = tlgl6
    ref_fps = _reference_fixed_points()
    assert len(ref_fps) == 2  # apoptosis + survival
    for state in ref_fps:
        x = np.array(state, dtype=np.int32)
        assert np.all(bn_next_state(x, F, varF, nv, 2) == x)


def test_bn_asparse_behavior_preserving(tlgl6):
    """The lookup-built-once bn_asparse matches an independent slow computation.

    Guards the efficiency change: building the lookup once must produce exactly
    the same deterministic transition vector as calling bn_next_state (which
    rebuilds the lookup) state-by-state.
    """
    _cfg, F, varF, nv = tlgl6
    n = len(nv)
    _, Avec_fast = bn_asparse(F, varF, nv, 2)

    pows = 2 ** np.arange(n - 1, -1, -1)
    Avec_slow = np.empty(2 ** n, dtype=int)
    for i in range(2 ** n):
        x = np.array([(i >> (n - 1 - k)) & 1 for k in range(n)], dtype=np.int32)
        y = bn_next_state(x, F, varF, nv, 2)
        Avec_slow[i] = int(y @ pows) + 1

    assert np.array_equal(Avec_fast, Avec_slow)
