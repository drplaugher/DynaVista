"""
sdds_next_state.py - One-step SDDS state update (stochastic and deterministic).

Vectorized rewrite: computes next state for all n nodes simultaneously
using numpy array operations instead of a Python loop over nodes.

For a 38-node network this is ~10x faster than the original per-node loop.

MATLAB equivalents:
    SDDSNextState.m  (Boris Aguilar 2011, modified David Murrugarra 2012)
    bnNextState.m    (deterministic variant)
"""

import numpy as np


# ---------------------------------------------------------------------------
# Precomputed lookup tables (call once after sdds_build, reuse every step)
# ---------------------------------------------------------------------------

def build_lookup(varF: np.ndarray, nv: np.ndarray, p: int = 2) -> dict:
    """
    Precompute index structures for vectorized state updates.

    Call this ONCE after sdds_build() and pass the result to the fast
    variants sdds_next_state_fast() and bn_next_state_fast(). This avoids
    rebuilding the lookup tables on every simulation step.

    Parameters
    ----------
    varF : np.ndarray, shape (MAXnv, n)
        Input variable indices from sdds_build (1-indexed, -1 = unused).
    nv : np.ndarray, shape (n,)
        Number of inputs per node.
    p : int
        Number of discrete states.

    Returns
    -------
    dict with keys:
        'varF_safe' : (MAXnv, n) int32  - 0-indexed varF, sentinels -> 0
        'pows'      : (MAXnv, n) int32  - positional weights per slot
        'mask'      : (MAXnv, n) int32  - 1 where slot is a real input
    """
    MAXnv, n = varF.shape
    varF_safe = np.where(varF >= 1, varF - 1, 0).astype(np.int32)

    pows = np.zeros((MAXnv, n), dtype=np.int32)
    for i in range(n):
        for j in range(int(nv[i])):
            pows[j, i] = p ** (int(nv[i]) - 1 - j)

    mask = (varF >= 1).astype(np.int32)
    return {"varF_safe": varF_safe, "pows": pows, "mask": mask}


# ---------------------------------------------------------------------------
# Fast vectorized variants (use these in simulations)
# ---------------------------------------------------------------------------

def sdds_next_state_fast(
    x: np.ndarray,
    F: np.ndarray,
    lookup: dict,
    c: np.ndarray,
    n: int,
    rng: "np.random.Generator | None" = None,
) -> np.ndarray:
    """
    One stochastic SDDS step - vectorized across all nodes.

    ~10x faster than sdds_next_state() for large networks.
    Requires lookup dict from build_lookup().

    Parameters
    ----------
    x : np.ndarray, shape (n,), dtype int32
    F : np.ndarray, shape (p^MAXnv, n)
    lookup : dict from build_lookup()
    c : np.ndarray, shape (2, n)  - propensity matrix
    n : int - number of nodes
    rng : np.random.Generator, optional
        Per-trajectory random generator. When provided, all randomness is
        drawn from it, which is what makes parallel runs reproducible (each
        worker gets its own independent, seed-derived stream). When None,
        falls back to the legacy global ``np.random`` state (unchanged
        behavior for existing single-process callers).

    Returns
    -------
    np.ndarray, shape (n,), dtype int32
    """
    x_inputs = x[lookup["varF_safe"]] * lookup["mask"]
    row_indices = (x_inputs * lookup["pows"]).sum(axis=0)
    z = F[row_indices, np.arange(n)]

    r = rng.random(n) if rng is not None else np.random.rand(n)
    y = x.copy()
    act = x < z
    deg = x > z
    y[act & (r < c[0])] = z[act & (r < c[0])]
    y[deg & (r < c[1])] = z[deg & (r < c[1])]
    return y


def bn_next_state_fast(
    x: np.ndarray,
    F: np.ndarray,
    lookup: dict,
    n: int,
) -> np.ndarray:
    """
    One deterministic step - vectorized across all nodes.

    Used by markov.py for attractor enumeration.

    Parameters
    ----------
    x : np.ndarray, shape (n,), dtype int32
    F : np.ndarray
    lookup : dict from build_lookup()
    n : int

    Returns
    -------
    np.ndarray, shape (n,), dtype int32
    """
    x_inputs = x[lookup["varF_safe"]] * lookup["mask"]
    row_indices = (x_inputs * lookup["pows"]).sum(axis=0)
    return F[row_indices, np.arange(n)].astype(np.int32)


# ---------------------------------------------------------------------------
# Original API - kept for backward compatibility
# ---------------------------------------------------------------------------

def sdds_next_state(
    x: np.ndarray,
    F: np.ndarray,
    varF: np.ndarray,
    nv: np.ndarray,
    p: int,
    c: np.ndarray,
) -> np.ndarray:
    """
    One stochastic SDDS step. Builds lookup on every call.

    For repeated calls (simulation loops), prefer sdds_next_state_fast()
    with a precomputed lookup from build_lookup().
    """
    lookup = build_lookup(varF, nv, p)
    return sdds_next_state_fast(x, F, lookup, c, len(x))


def bn_next_state(
    x: np.ndarray,
    F: np.ndarray,
    varF: np.ndarray,
    nv: np.ndarray,
    p: int,
) -> np.ndarray:
    """
    One deterministic step. Builds lookup on every call.

    For repeated calls, prefer bn_next_state_fast() with build_lookup().
    """
    lookup = build_lookup(varF, nv, p)
    return bn_next_state_fast(x, F, lookup, len(x))
