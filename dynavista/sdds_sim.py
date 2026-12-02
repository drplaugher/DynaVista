"""
sdds_sim.py - Ensemble SDDS simulation over many random initializations.

Direct Python port of:
    SDDS_sim.m       (Daniel Plaugher, 2021)
    SDDS_simNoise.m  (Daniel Plaugher, 2021)

Key optimization: lookup tables from build_lookup() are computed once
and shared across all nins simulation runs, eliminating the main bottleneck.
"""

import numpy as np
from typing import Optional
from joblib import Parallel, delayed

from .sdds_next_state import build_lookup
from .sdds_run import sdds_run, sdds_run_noise
from .utils import unpack_model


def sdds_sim(
    F: np.ndarray,
    varF: np.ndarray,
    nv: np.ndarray,
    p: int,
    c: np.ndarray,
    n: int,
    nsteps: int,
    nins: int,
    n_jobs: int = 1,
    seed: Optional[int] = None,
) -> tuple[np.ndarray, list]:
    """
    Ensemble SDDS simulation - no global noise.

    Equivalent to MATLAB SDDS_sim(F, varF, nv, p, c, n, nsteps, nins).

    Returns
    -------
    Y  : np.ndarray, shape (n, nsteps+1) - average expression frequencies
    My : list of np.ndarray             - per-run state matrices
    """
    lookup = build_lookup(varF, nv, p)  # computed once, reused for all runs

    # One independent, seed-derived RNG stream per trajectory. Because each
    # run's randomness is keyed to its index (not a shared global state), the
    # result is identical for a given seed regardless of n_jobs - joblib
    # workers no longer need to inherit the parent's np.random state.
    child_seeds = np.random.SeedSequence(seed).spawn(nins)

    def _run_one(i):
        rng = np.random.default_rng(child_seeds[i])
        x0 = rng.integers(0, p, size=n, dtype=np.int32)
        _, y = sdds_run(x0, F, varF, nv, p, c, nsteps, _lookup=lookup, rng=rng)
        return y

    if n_jobs == 1:
        My = [_run_one(i) for i in range(nins)]
    else:
        My = Parallel(n_jobs=n_jobs)(delayed(_run_one)(i) for i in range(nins))

    freq = np.zeros((nsteps + 1, n), dtype=float)
    for y in My:
        freq += y
    Y = (freq / nins).T

    return Y, My


def sdds_sim_noise(
    g: float,
    F: np.ndarray,
    varF: np.ndarray,
    nv: np.ndarray,
    p: int,
    c: np.ndarray,
    n: int,
    nsteps: int,
    nins: int,
    n_jobs: int = 1,
    seed: Optional[int] = None,
) -> tuple[np.ndarray, list]:
    """
    Ensemble SDDS simulation with global state noise.

    Equivalent to MATLAB SDDS_simNoise(g, F, varF, nv, p, c, n, nsteps, nins).

    When g > 0, trajectories do not converge to attractors. Use for
    stationary frequency analysis only - not attractor search.

    Returns
    -------
    Y  : np.ndarray, shape (n, nsteps+1)
    My : list of np.ndarray
    """
    lookup = build_lookup(varF, nv, p)

    # Independent, seed-derived stream per trajectory (see sdds_sim for why).
    child_seeds = np.random.SeedSequence(seed).spawn(nins)

    def _run_one(i):
        rng = np.random.default_rng(child_seeds[i])
        x0 = rng.integers(0, p, size=n, dtype=np.int32)
        _, y = sdds_run_noise(g, x0, F, varF, nv, p, c, nsteps, _lookup=lookup, rng=rng)
        return y

    if n_jobs == 1:
        My = [_run_one(i) for i in range(nins)]
    else:
        My = Parallel(n_jobs=n_jobs)(delayed(_run_one)(i) for i in range(nins))

    freq = np.zeros((nsteps + 1, n), dtype=float)
    for y in My:
        freq += y
    Y = (freq / nins).T

    return Y, My


def simulate(
    F,
    varF: np.ndarray = None,
    nv: np.ndarray = None,
    p: int = None,
    c: np.ndarray = None,
    nsteps: int = 20,
    nins: int = 1000,
    noise: float = 0.0,
    n_jobs: int = 1,
    seed: Optional[int] = None,
) -> tuple[np.ndarray, list]:
    """
    Unified simulation entry point.

    Calls sdds_sim (noise=0) or sdds_sim_noise (noise>0).
    This is the recommended API for all user-facing code.

    Accepts either an ``SDDS`` model or the legacy raw-array form:

        simulate(model, nsteps=20, nins=3000, noise=0.01)   # model object
        simulate(F, varF, nv, p, c, nsteps=20, nins=3000)    # raw arrays

    When a model is passed, ``c`` defaults to 0.9 for every node if omitted.

    Parameters
    ----------
    F : SDDS model, or the F truth table (raw-array form)
    varF, nv, p, c : SDDS structures from sdds_build (raw-array form)
    nsteps  : int   - time steps per trajectory (default 20)
    nins    : int   - number of random initializations (default 1000)
    noise   : float - global noise probability (default 0.0 = clean)
    n_jobs  : int   - parallel workers (-1 = all cores)
    seed    : int   - random seed for reproducibility

    Returns
    -------
    Y  : np.ndarray, shape (n, nsteps+1)
    My : list of np.ndarray, length nins
    """
    _m = unpack_model(F)
    if _m is not None:
        if varF is not None or nv is not None:
            raise TypeError(
                "With an SDDS model, pass run parameters by keyword, e.g. "
                "simulate(model, c=c, nsteps=20, nins=3000, noise=0.01).")
        F, varF, nv, p, _ = _m
    if c is None:
        c = 0.9 * np.ones((2, len(nv)))
    n = F.shape[1]
    if noise > 0:
        return sdds_sim_noise(noise, F, varF, nv, p, c, n, nsteps, nins, n_jobs, seed)
    else:
        return sdds_sim(F, varF, nv, p, c, n, nsteps, nins, n_jobs, seed)
