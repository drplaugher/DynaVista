"""
test_markov_validation.py — Markov-reconstruction validation against MATLAB.

Continuous guard for the Phase D scientific claim: dynavista's exact Markov core
(``multistate_A`` + ``google_matrix`` + ``stationary_distribution``) reproduces
the MATLAB SMATA/BNPBN pipeline (``multistateA`` + Google-matrix stationary
distribution) for the TLGL6 network.

Reference artifacts (shipped in ``examples/TLGL6/``, produced by Daniel's MATLAB
run) are the ground truth a reviewer can re-derive:

    TLGL6_transition_matrix.csv               — MATLAB ``multistateA()`` output (Trans)
    TLGL6_google_matrix_distribution.csv       — 64x64 ``G^10000`` (every row == pi)
    TLGL6_google_matrix_distribution_ordered.csv — pi sorted desc + 1-indexed states

The MATLAB Google recipe these guard against:

    K = (1/2^n) * ones(2^n)          # uniform noise
    g = 0.9
    G = g*Trans + (1-g)*K            # Google matrix (regular -> Perron-Frobenius)
    pi = asymptotics(dtmc(G))        # stationary distribution

This test loads the network from the shipped example config (single source of
truth), so it also guards the TLGL6 config against drift.
"""

import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from dynavista import sdds_build, multistate_A, google_matrix, stationary_distribution

_REPO_ROOT = Path(__file__).parent.parent
_TLGL6_DIR = _REPO_ROOT / "examples" / "TLGL6"
_CONFIG = _TLGL6_DIR / "dynavista_config_TLGL6.py"
_G = 0.9  # MATLAB Google damping factor used to produce the reference CSVs


def _load_config():
    spec = importlib.util.spec_from_file_location("cfg_tlgl6_markov", _CONFIG)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _load_matrix(path: Path) -> np.ndarray:
    """Robust CSV -> float array: strips the UTF-8 BOM and any trailing-comma
    empty column that MATLAB's csvwrite can leave behind."""
    df = pd.read_csv(path, header=None, encoding="utf-8-sig")
    df = df.dropna(axis=1, how="all")
    return df.to_numpy(dtype=float)


@pytest.fixture(scope="module")
def tlgl6_exact():
    """Build TLGL6 and compute dynavista's exact transition matrix + stationary pi."""
    cfg = _load_config()
    varF, nv, F = sdds_build(cfg.RULES, cfg.NODE_NAMES, p=cfg.P)
    n = len(nv)
    c = cfg.PROPENSITY * np.ones((2, n))
    A = multistate_A(F, varF, nv, c, p=cfg.P)
    G = google_matrix(A, g=_G)
    pi = stationary_distribution(G)
    return {"n": n, "A": A, "pi": pi}


def test_transition_matrix_matches_matlab(tlgl6_exact):
    """dynavista multistate_A == MATLAB multistateA (Trans), to machine precision."""
    A = tlgl6_exact["A"]
    ref_T = _load_matrix(_TLGL6_DIR / "TLGL6_transition_matrix.csv")

    assert A.shape == ref_T.shape == (64, 64)
    # Row-stochastic sanity on the reconstruction itself.
    assert np.allclose(A.sum(axis=1), 1.0)
    # MATLAB and dynavista agree to floating-point noise (same closed-form products).
    assert np.max(np.abs(A - ref_T)) < 1e-9


def test_stationary_distribution_matches_matlab(tlgl6_exact):
    """Google-damped (g=0.9) exact stationary distribution == MATLAB asymptotics."""
    pi = tlgl6_exact["pi"]
    ref_dist = _load_matrix(_TLGL6_DIR / "TLGL6_google_matrix_distribution.csv")

    # Every row of G^10000 is the stationary distribution.
    assert np.allclose(ref_dist, ref_dist[0], atol=1e-6)
    ref_pi = ref_dist[0]

    assert np.isclose(pi.sum(), 1.0)
    # Tolerance reflects MATLAB's G^10000 convergence + CSV rounding (~9 dp).
    assert np.max(np.abs(pi - ref_pi)) < 1e-6


def test_state_ranking_matches_matlab(tlgl6_exact):
    """Full 64-state descending rank order matches MATLAB's sort(G_dist,'descend')."""
    pi = tlgl6_exact["pi"]
    ordered = pd.read_csv(
        _TLGL6_DIR / "TLGL6_google_matrix_distribution_ordered.csv",
        header=None,
        encoding="utf-8-sig",
    )
    ref_states = ordered.iloc[1, 1:].to_numpy(dtype=int)   # MATLAB 1-indexed labels
    ref_prob = ordered.iloc[0, 1:].to_numpy(dtype=float)   # descending probabilities

    mine_states = np.argsort(pi)[::-1] + 1                  # dynavista 1-indexed labels
    mine_prob = np.sort(pi)[::-1]

    # Probabilities in ranked order agree (tie-robust check).
    assert np.max(np.abs(mine_prob - ref_prob)) < 1e-6
    # And the actual state labels line up (no ambiguous ties here).
    assert np.array_equal(ref_states, mine_states)
    # Dominant attractor is MATLAB state 2 (~0.744 long-run weight).
    assert ref_states[0] == 2
