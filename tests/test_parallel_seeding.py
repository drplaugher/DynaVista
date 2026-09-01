"""
test_parallel_seeding.py — reproducibility of simulate() under parallelism.

Phase D bug fix: previously simulate(seed=...) set the *global* np.random
state, which joblib workers do not inherit deterministically, so n_jobs>1 was
not reproducible (and, under a forking backend, could even duplicate initial
states across workers). Each trajectory now draws from its own independent,
seed-derived RNG stream (np.random.SeedSequence(seed).spawn(nins)), so results
are identical for a given seed regardless of n_jobs.

These tests use a small network and modest nins to keep the parallel path fast.
"""

import numpy as np

from dynavista import sdds_build, simulate


def _net():
    # Small 6-node TLGL6 network (inline; keeps the test self-contained/fast).
    rules = [
        "x4*x6+x4+x6+1",
        "x5*x6+x5+x6+1",
        "x1*x6+x1+x6+1",
        "x1*x3*x6+x1*x3+x3*x6+x3",
        "x2*x3*x4*x6+x2*x3*x4+x2*x3*x6+x3*x4*x6+x2*x3+x3*x4+x3*x6+x4*x6+x3+x4",
        "x5*x6+x5+x6",
    ]
    names = ["S1P", "FLIP", "FAS", "Ceramide", "DISC", "Apoptosis"]
    varF, nv, F = sdds_build(rules, names, p=2)
    c = 0.9 * np.ones((2, 6))
    return F, varF, nv, c


def _sim(F, varF, nv, c, seed, n_jobs, noise=0.0):
    Y, _ = simulate(F, varF, nv, p=2, c=c, nsteps=20, nins=200,
                    noise=noise, n_jobs=n_jobs, seed=seed)
    return Y


def test_serial_reproducible():
    F, varF, nv, c = _net()
    assert np.allclose(_sim(F, varF, nv, c, 42, 1), _sim(F, varF, nv, c, 42, 1))


def test_parallel_reproducible():
    F, varF, nv, c = _net()
    assert np.allclose(_sim(F, varF, nv, c, 42, 2), _sim(F, varF, nv, c, 42, 2))


def test_serial_matches_parallel():
    """The core invariant: identical results whether serial or parallel."""
    F, varF, nv, c = _net()
    y1 = _sim(F, varF, nv, c, 42, 1)
    y2 = _sim(F, varF, nv, c, 42, 2)
    assert np.allclose(y1, y2), "seed result must not depend on n_jobs"


def test_parallel_reproducible_with_noise():
    F, varF, nv, c = _net()
    y1 = _sim(F, varF, nv, c, 42, 2, noise=0.05)
    y2 = _sim(F, varF, nv, c, 42, 2, noise=0.05)
    y_serial = _sim(F, varF, nv, c, 42, 1, noise=0.05)
    assert np.allclose(y1, y2)
    assert np.allclose(y1, y_serial), "noisy path must also be n_jobs-independent"


def test_different_seeds_differ():
    F, varF, nv, c = _net()
    assert not np.allclose(_sim(F, varF, nv, c, 42, 2), _sim(F, varF, nv, c, 7, 2))


def test_seed_none_is_fresh():
    """seed=None should draw fresh entropy each call (not accidentally fixed)."""
    F, varF, nv, c = _net()
    assert not np.allclose(
        _sim(F, varF, nv, c, None, 2), _sim(F, varF, nv, c, None, 2)
    )
