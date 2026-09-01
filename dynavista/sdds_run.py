"""
sdds_run.py - Run a single SDDS trajectory from an initial state.

Direct Python port of:
    SDDSRun.m      (Shmulevich 2001, Aguilar 2011)
    SDDSRunNoise.m (Shmulevich 2001, Aguilar 2011)

Uses precomputed lookup tables for ~10x speed improvement over the
original per-node loop implementation.
"""

import numpy as np
from .sdds_next_state import build_lookup, sdds_next_state_fast


def sdds_run(
    x: np.ndarray,
    F: np.ndarray,
    varF: np.ndarray,
    nv: np.ndarray,
    p: int,
    c: np.ndarray,
    nsteps: int,
    _lookup: dict = None,
    rng: "np.random.Generator | None" = None,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Run a single SDDS trajectory without global noise.

    Parameters
    ----------
    x : np.ndarray, shape (n,)  - initial state
    F : np.ndarray              - truth table from sdds_build
    varF : np.ndarray           - variable indices from sdds_build
    nv : np.ndarray             - number of inputs per node
    p : int                     - number of discrete states
    c : np.ndarray, shape (2,n) - propensity matrix
    nsteps : int                - number of update steps
    _lookup : dict, optional    - precomputed from build_lookup() for speed
    rng : np.random.Generator, optional
        Per-trajectory generator for reproducible parallel runs. None falls
        back to the global ``np.random`` state (unchanged legacy behavior).

    Returns
    -------
    traj : np.ndarray, shape (nsteps+1,)  - decimal state at each step (1-indexed)
    y    : np.ndarray, shape (nsteps+1, n) - full state matrix
    """
    n = len(x)
    lookup = _lookup if _lookup is not None else build_lookup(varF, nv, p)
    pows = p ** np.arange(n - 1, -1, -1)

    traj = np.zeros(nsteps + 1, dtype=int)
    y = np.zeros((nsteps + 1, n), dtype=np.int32)

    x = np.asarray(x, dtype=np.int32)
    y[0] = x
    traj[0] = int(x @ pows) + 1

    for step in range(1, nsteps + 1):
        x = sdds_next_state_fast(x, F, lookup, c, n, rng=rng)
        y[step] = x
        traj[step] = int(x @ pows) + 1

    return traj, y


def sdds_run_noise(
    g: float,
    x: np.ndarray,
    F: np.ndarray,
    varF: np.ndarray,
    nv: np.ndarray,
    p: int,
    c: np.ndarray,
    nsteps: int,
    _lookup: dict = None,
    rng: "np.random.Generator | None" = None,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Run a single SDDS trajectory with global state noise.

    At each step, after the SDDS update, with probability g the entire
    state is replaced by a uniformly random state. Models global stochastic
    perturbations. When g > 0, do not use for attractor analysis.

    All parameters other than ``g`` and ``rng`` are the same as in ``sdds_run``.

    Parameters
    ----------
    g : float
        Global noise probability per step (0 = no noise).
    rng : np.random.Generator, optional
        Per-trajectory generator for reproducible parallel runs. None falls
        back to the global ``np.random`` state (unchanged legacy behavior).

    Returns
    -------
    traj : np.ndarray, shape (nsteps+1,)
    y    : np.ndarray, shape (nsteps+1, n)
    """
    n = len(x)
    lookup = _lookup if _lookup is not None else build_lookup(varF, nv, p)
    pows = p ** np.arange(n - 1, -1, -1)

    traj = np.zeros(nsteps + 1, dtype=int)
    y = np.zeros((nsteps + 1, n), dtype=np.int32)

    x = np.asarray(x, dtype=np.int32)
    y[0] = x
    traj[0] = int(x @ pows) + 1

    for step in range(1, nsteps + 1):
        x = sdds_next_state_fast(x, F, lookup, c, n, rng=rng)
        noise_draw = rng.random() if rng is not None else np.random.rand()
        if noise_draw < g:
            x = (rng.integers(0, p, size=n, dtype=np.int32) if rng is not None
                 else np.random.randint(0, p, size=n, dtype=np.int32))
        y[step] = x
        traj[step] = int(x @ pows) + 1

    return traj, y
