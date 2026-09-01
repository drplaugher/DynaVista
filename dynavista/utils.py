"""
utils.py - Base conversion utilities for p-state discrete networks.

Direct Python ports of:
    dec2multistate.m  (Murrugarra / Aguilar)
    multistate2dec.m  (Murrugarra / Aguilar)
"""

import numpy as np


def dec2multistate(y: int, p: int, n: int) -> np.ndarray:
    """
    Convert a decimal state index to a length-n base-p state vector.

    Equivalent to MATLAB dec2multistate(y, p, n).

    Parameters
    ----------
    y : int
        State in decimal representation (0-indexed).
    p : int
        Number of possible states per node (2 for Boolean).
    n : int
        Number of nodes.

    Returns
    -------
    np.ndarray, shape (n,), dtype int
        State vector in base-p representation, most-significant digit first.

    Examples
    --------
    >>> dec2multistate(5, 2, 4)
    array([0, 1, 0, 1])
    >>> dec2multistate(0, 2, 3)
    array([0, 0, 0])
    """
    B = np.zeros(n, dtype=int)
    c = int(y)
    digits = []
    while c > 0:
        digits.append(c % p)
        c = c // p
    # digits are least-significant first; reverse and right-align in B
    for k, d in enumerate(reversed(digits)):
        B[n - len(digits) + k] = d
    return B


def multistate2dec(x: np.ndarray, p: int, n: int) -> int:
    """
    Convert a length-n base-p state vector to a 1-indexed decimal integer.

    Equivalent to MATLAB multistate2dec(x, p, n).
    Note: returns 1-indexed value to match MATLAB convention used as F row index.

    Parameters
    ----------
    x : array-like, shape (n,)
        State vector in base-p representation.
    p : int
        Number of possible states per node.
    n : int
        Number of nodes.

    Returns
    -------
    int
        1-indexed decimal representation (matches MATLAB indexing for F lookup).

    Examples
    --------
    >>> multistate2dec(np.array([0, 1, 0, 1]), 2, 4)
    6
    """
    x = np.asarray(x, dtype=int)
    pows = p ** np.arange(n - 1, -1, -1)
    return int(x @ pows) + 1  # +1 for 1-based indexing matching MATLAB F rows


def _state_to_index(x: np.ndarray, varF_col: np.ndarray, nv_i: int, p: int) -> int:
    """
    Compute the row index into F for node i given current state x.

    NOTE: retained for reference only; not part of the public API and not
    currently called anywhere in the package. The vectorized lookup in
    sdds_next_state.build_lookup() supersedes it for all runtime paths.

    This is the Python equivalent of the MATLAB expression:
        F(x(varF(1:nv(i),i)) * b(end-nv(i)+1:end) + 1, i)

    Parameters
    ----------
    x : np.ndarray
        Current full state vector (0-indexed values).
    varF_col : np.ndarray
        Column i of varF - input variable indices for node i (1-indexed, -1 = unused).
    nv_i : int
        Number of inputs for node i.
    p : int
        Number of states.

    Returns
    -------
    int
        0-based row index into F[:, i].
    """
    inputs = varF_col[:nv_i]           # 1-indexed variable numbers
    x_inputs = x[inputs - 1]           # convert to 0-based, gather values
    pows = p ** np.arange(nv_i - 1, -1, -1)
    return int(x_inputs @ pows)        # 0-based index into F column
