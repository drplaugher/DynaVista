"""
markov.py - Markov chain analysis for discrete networks.

Direct Python ports of:
    bnAsparse.m    (Ilya Shmulevich 2002, modified Harri Lahdesmaki 2003)
    bnAttractor.m  (Shmulevich & Lahdesmaki 2002)
    multistateA.m  (Shmulevich 2001, Aguilar 2010, Murrugarra 2013)

Reconstructed from first principles (no source available):
    multistateAi   - transition probabilities from state i under SDDS propensities
    bn_next_state  - deterministic update (equivalent to bnNextState.m)

SCALABILITY GUIDE
-----------------
    n <= 12 (Boolean): use multistate_A + google_matrix + stationary_distribution
        Builds the exact p^n x p^n transition matrix. Exact stationary distribution.

    n <= 20 (Boolean): use bn_asparse + bn_attractor + basin_sizes
        Exact attractor enumeration. Feasible up to ~1M states.

    n >= 20 (e.g. KLK at n=38): use stationary_distribution_sampled
        Sampling-based. Runs 10k random trajectories, builds a sparse empirical
        transition matrix over observed states only, applies Google damping,
        solves for stationary distribution via power iteration. Returns ranked
        top-k attractors/fixed points without enumerating 2^n states.
"""

import numpy as np
import scipy.sparse as sp
import warnings
from typing import Optional

from .sdds_next_state import bn_next_state, bn_next_state_fast, build_lookup
from .utils import dec2multistate, unpack_model

# ---------------------------------------------------------------------------
# Deterministic state transition (Boolean, exact enumeration)
# ---------------------------------------------------------------------------

def bn_asparse(
    F: np.ndarray,
    varF: np.ndarray,
    nv: np.ndarray,
    p: int = 2,
) -> tuple[sp.csr_matrix, np.ndarray]:
    """
    Build the sparse deterministic state transition matrix.

    Equivalent to MATLAB bnAsparse(F, varF, nv).

    Enumerates all p^n states, computes the deterministic next state for each,
    and returns the state transition matrix as a scipy sparse matrix.

    Parameters
    ----------
    F : np.ndarray, shape (p^MAXnv, n)
        Truth table from sdds_build.
    varF : np.ndarray, shape (MAXnv, n)
        Input variable indices (1-indexed). Unused = -1.
    nv : np.ndarray, shape (n,)
        Number of inputs per node.
    p : int
        Number of discrete states (default 2).

    Returns
    -------
    A : scipy.sparse.csr_matrix, shape (p^n, p^n)
        Sparse state transition matrix. A[i, j] = 1 if state i maps to state j.
    Avec : np.ndarray, shape (p^n,), dtype int
        Vector form: Avec[i] = 1-indexed decimal index of next state from state i.

    Warnings
    --------
    Raises a warning for n >= 20 (Boolean) where p^n > 1M states.
    """
    n = len(nv)
    total_states = p ** n

    if total_states > 1_000_000:
        warnings.warn(
            f"Network has {n} nodes ({total_states:,} states). "
            "Exact enumeration may be slow or exceed memory. "
            "Consider stationary_distribution_sampled() for large networks.",
            UserWarning,
        )

    pows = p ** np.arange(n - 1, -1, -1)
    Avec = np.zeros(total_states, dtype=int)

    # Build the input-lookup once and reuse it for every state, instead of
    # rebuilding it inside bn_next_state on each of the p^n calls. This is the
    # same optimization already used in the sampling path and is fully
    # behavior-preserving (identical deterministic transitions), giving a large
    # speedup on the exact attractor path for larger feasible networks.
    lookup = build_lookup(varF, nv, p)
    for i in range(total_states):
        x = dec2multistate(i, p, n).astype(np.int32)
        y = bn_next_state_fast(x, F, lookup, n)
        Avec[i] = int(y @ pows) + 1  # 1-indexed

    # Build sparse transition matrix: from state i, to state Avec[i]
    rows = np.arange(total_states)
    cols = Avec - 1  # 0-indexed columns
    data = np.ones(total_states, dtype=int)
    A = sp.csr_matrix((data, (rows, cols)), shape=(total_states, total_states))

    return A, Avec


def bn_attractor(Avec: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """
    Find attractors and basin distances from the deterministic transition vector.

    Equivalent to MATLAB bnAttractor(Avec).

    Traverses the functional graph defined by Avec (where Avec[i] is the
    1-indexed next state from state i) to identify all attractors and their
    basins. Attractors are labeled with negative integers (-1, -2, ...) and
    basin states with the corresponding positive integers.

    Parameters
    ----------
    Avec : np.ndarray, shape (p^n,), dtype int
        1-indexed state transition vector from bn_asparse.

    Returns
    -------
    ab : np.ndarray, shape (p^n,), dtype int
        Attractor/basin labels. Negative = on attractor, positive = in basin.
        ab[i] = -k means state i is on attractor k.
        ab[i] = k means state i is in the basin of attractor k.
    d : np.ndarray, shape (p^n,), dtype int
        Distance from each state to its attractor (0 = on attractor).
    """
    nstates = len(Avec)
    ab = np.zeros(nstates, dtype=int)
    d = np.zeros(nstates, dtype=int)
    k = 1      # current attractor counter
    ptr = 0    # current unvisited state pointer (0-indexed)
    abk = np.zeros(nstates, dtype=int)

    while ptr < nstates:
        ab[ptr] = k
        abkidx = 0
        abk[abkidx] = ptr
        dist = 1
        d[ptr] = dist
        nextstate = Avec[ptr] - 1  # convert to 0-indexed

        while ab[nextstate] == 0:  # unexplored state
            ab[nextstate] = k
            abkidx += 1
            abk[abkidx] = nextstate
            dist += 1
            d[nextstate] = dist
            nextstate = Avec[nextstate] - 1

        maxdist = d[nextstate] - 1

        if ab[nextstate] == k:
            # Found a new attractor cycle - mark all cycle states as -k
            while ab[nextstate] == k:
                d[nextstate] = 0
                ab[nextstate] = -k
                abkidx -= 1
                nextstate = Avec[nextstate] - 1
            indbasin = abk[:abkidx + 1]
            d[indbasin] = maxdist - d[indbasin] + 1
            k += 1

        elif ab[nextstate] < 0:
            # Merged into an existing attractor
            indbasin = abk[:abkidx + 1]
            d[indbasin] = dist - d[indbasin] + 1
            ab[indbasin] = -ab[nextstate]

        else:
            # Merged into an existing basin
            indbasin = abk[:abkidx + 1]
            d[indbasin] = dist + d[nextstate] - d[indbasin] + 1
            ab[indbasin] = ab[nextstate]

        # Advance ptr to next unvisited state
        while ptr < nstates and ab[ptr] != 0:
            ptr += 1

    return ab, d


def get_attractor_states(
    ab: np.ndarray,
    Avec: np.ndarray,
    n: int,
    p: int = 2,
) -> dict:
    """
    Extract attractor states in binary/multistate representation.

    Parameters
    ----------
    ab : np.ndarray
        Attractor/basin labels from bn_attractor.
    Avec : np.ndarray
        State transition vector from bn_asparse.
    n : int
        Number of nodes.
    p : int
        Number of states.

    Returns
    -------
    dict mapping attractor index (1, 2, ...) to list of state vectors.
    Each state vector is a np.ndarray of shape (n,).
    """
    attr_indices = np.unique(ab[ab < 0])
    attractors = {}
    for neg_k in attr_indices:
        k = -neg_k
        states_in_attr = np.where(ab == neg_k)[0]
        attractors[k] = [dec2multistate(s, p, n) for s in states_in_attr]
    return attractors


def basin_sizes(ab: np.ndarray) -> dict:
    """
    Compute basin sizes for each attractor.

    Parameters
    ----------
    ab : np.ndarray
        Attractor/basin labels from bn_attractor.

    Returns
    -------
    dict mapping attractor index (1, 2, ...) to basin size (count of states).
    """
    attr_indices = np.unique(-ab[ab < 0])
    sizes = {}
    for k in attr_indices:
        # Basin = states labeled +k OR -k
        sizes[k] = int(np.sum(np.abs(ab) == k))
    return sizes


# ---------------------------------------------------------------------------
# Stochastic transition matrix (SDDS propensities)
# ---------------------------------------------------------------------------

def multistate_A(
    F,
    varF: np.ndarray = None,
    nv: np.ndarray = None,
    c: np.ndarray = None,
    p: int = 2,
) -> np.ndarray:
    """
    Build the full stochastic SDDS transition matrix.

    Equivalent to MATLAB multistateA(F, varF, nv, c, p). Accepts either an
    ``SDDS`` model (``multistate_A(model)``, ``c`` defaults to 0.9) or the
    legacy raw-array form ``multistate_A(F, varF, nv, c, p)``.

    Each row i of A contains the probability of transitioning from state i
    to every other state in one SDDS step, given propensity matrix c.

    Parameters
    ----------
    F : np.ndarray, shape (p^MAXnv, n)
        Truth table from sdds_build.
    varF : np.ndarray, shape (MAXnv, n)
        Input variable indices (1-indexed). Unused = -1.
    nv : np.ndarray, shape (n,)
        Number of inputs per node.
    c : np.ndarray, shape (2, n)
        Propensity matrix. c[0, i] = activation prob, c[1, i] = degradation prob.
    p : int
        Number of discrete states.

    Returns
    -------
    A : np.ndarray, shape (p^n, p^n), dtype float
        Row-stochastic transition matrix. A[i, j] = P(state j | state i).

    Warnings
    --------
    For n > 12 (Boolean), the exact p^n x p^n matrix becomes impractical in time
    and memory. Use sparse or sampled methods.
    """
    _m = unpack_model(F)
    if _m is not None:
        if varF is not None or nv is not None:
            raise TypeError(
                "With an SDDS model, pass parameters by keyword, e.g. "
                "multistate_A(model, c=c).")
        F, varF, nv, p, _ = _m
    if c is None:
        c = 0.9 * np.ones((2, len(nv)))
    n = len(nv)
    total_states = p ** n

    if total_states > 4096:  # 2^12
        warnings.warn(
            f"Network has {n} nodes ({total_states:,} states). "
            f"Full {total_states}x{total_states} transition matrix requires "
            f"~{total_states**2 * 8 / 1e9:.1f} GB. Consider using "
            "stationary_distribution_sampled() instead.",
            UserWarning,
        )

    A = np.zeros((total_states, total_states), dtype=float)
    for i in range(total_states):
        A[i, :] = _multistate_Ai(F, varF, nv, c, i, p, total_states, n)

    return A


def _multistate_Ai(
    F: np.ndarray,
    varF: np.ndarray,
    nv: np.ndarray,
    c: np.ndarray,
    i: int,
    p: int,
    total_states: int,
    n: int,
) -> np.ndarray:
    """
    Compute row i of the SDDS transition matrix.

    Reconstructed from multistateAi.m logic: for state i, the deterministic
    target z is computed, then the probability of each possible next state j
    is the product of per-node update probabilities.

    Each node independently either updates to z[node] or stays at x[node]:
        - If x[node] != z[node]: updates with prob c[act/deg, node], stays with 1-c
        - If x[node] == z[node]: stays with prob 1

    The full next-state distribution is the outer product over all nodes.
    """
    row = np.zeros(total_states, dtype=float)

    x = dec2multistate(i, p, n)

    # Deterministic target state z
    z = bn_next_state(x, F, varF, nv, p)

    # Per-node: probability of updating to z[k] vs staying at x[k]
    # prob_update[k] = probability node k moves to z[k]
    # prob_stay[k]   = probability node k stays at x[k]
    prob_update = np.zeros(n, dtype=float)
    prob_stay = np.zeros(n, dtype=float)

    for k in range(n):
        if x[k] == z[k]:
            prob_update[k] = 0.0
            prob_stay[k] = 1.0
        elif x[k] < z[k]:  # activation
            prob_update[k] = c[0, k]
            prob_stay[k] = 1.0 - c[0, k]
        else:               # degradation
            prob_update[k] = c[1, k]
            prob_stay[k] = 1.0 - c[1, k]

    # Enumerate all 2^n subsets of nodes that update
    pows = p ** np.arange(n - 1, -1, -1)
    for subset in range(2 ** n):
        # Which nodes update in this subset?
        update_mask = np.array([(subset >> (n - 1 - k)) & 1 for k in range(n)], dtype=bool)

        # Only valid if updated nodes go to z and non-updated stay at x
        prob = 1.0
        next_x = x.copy()
        for k in range(n):
            if update_mask[k]:
                prob *= prob_update[k]
                next_x[k] = z[k]
            else:
                prob *= prob_stay[k]
                # next_x[k] = x[k] (already set)

        if prob > 0:
            j = int(next_x @ pows)  # 0-indexed
            row[j] += prob

    return row


# ---------------------------------------------------------------------------
# Google matrix and stationary distribution
# ---------------------------------------------------------------------------

def google_matrix(A: np.ndarray, g: float = 0.9) -> np.ndarray:
    """
    Compute the Google matrix from a transition matrix.

    G = g * A + (1 - g) * K

    where K = (1/p^n) * ones(p^n, p^n) is the uniform noise matrix.
    The Google matrix is ergodic (regular) so the Perron-Frobenius theorem
    guarantees a unique stationary distribution.

    Parameters
    ----------
    A : np.ndarray, shape (N, N)
        Row-stochastic transition matrix from multistate_A.
    g : float
        Damping factor (default 0.9). Higher = closer to true dynamics.

    Returns
    -------
    G : np.ndarray, shape (N, N)
        Google matrix (row-stochastic, ergodic).
    """
    N = A.shape[0]
    K = np.ones((N, N), dtype=float) / N
    return g * A + (1 - g) * K


def stationary_distribution(A: np.ndarray) -> np.ndarray:
    """
    Compute the stationary distribution of a row-stochastic transition matrix.

    Uses left eigenvector of A^T corresponding to eigenvalue 1.
    Equivalent to MATLAB asymptotics(dtmc(A)).

    Parameters
    ----------
    A : np.ndarray, shape (N, N)
        Row-stochastic matrix (each row sums to 1).

    Returns
    -------
    pi : np.ndarray, shape (N,)
        Stationary distribution (normalized, sums to 1).
        pi[i] = long-run fraction of time spent in state i.
    """
    # Left eigenvector: solve pi @ A = pi  =>  (A^T - I) @ pi = 0
    eigvals, eigvecs = np.linalg.eig(A.T)
    # Find eigenvector for eigenvalue closest to 1
    idx = np.argmin(np.abs(eigvals - 1.0))
    pi = np.real(eigvecs[:, idx])
    pi = np.abs(pi)
    pi /= pi.sum()
    return pi


# ---------------------------------------------------------------------------
# Scalable stationary distribution (sampling-based, for large networks)
# ---------------------------------------------------------------------------

def stationary_distribution_sampled(
    F,
    varF: np.ndarray = None,
    nv: np.ndarray = None,
    p: int = None,
    node_names: Optional[list] = None,
    n_samples: int = 10000,
    nsteps: int = 300,
    g: float = 0.85,
    top_k: int = 10,
    seed: Optional[int] = None,
    save_csv: bool = False,
    csv_path: "str | None" = None,
) -> dict:
    """
    Estimate a stationary-like distribution of a large network by sampling.

    Scalable *attractor-ranking* tool for networks too large for exact
    enumeration (n > 12). It does NOT reconstruct the exact stochastic SDDS
    stationary distribution: it builds its empirical chain from *deterministic*
    trajectories plus Google damping, so it targets the long-run visitation of
    the deterministic dynamics with uniform escape - a different object from the
    exact stochastic chain in multistate_A. In practice it reliably surfaces the
    dominant state and the true attractors (its top-ranked states agree with the
    exact method), but mid-rank probabilities are not expected to match
    multistate_A + stationary_distribution. For an exact stochastic stationary
    distribution, use those functions directly (feasible for n <= 12).

    It approximates the long-run visitation of each state by:

        1. Running n_samples random trajectories for nsteps deterministic steps.
        2. Building an empirical transition count matrix over observed states only
           (sparse - only states actually visited are tracked).
        3. Applying Google damping (adds uniform escape probability to ensure
           the chain is ergodic and has a unique stationary distribution).
        4. Solving for the stationary distribution via power iteration.

    The top_k states by stationary weight correspond to the most-visited
    attractors and near-attractor states. Fixed points appear as single
    states with high weight; limit cycles appear as sets of recurring states.

    Parameters
    ----------
    F, varF, nv, p : network structures from sdds_build
    n_samples : int
        Number of random trajectories (default 10000). Increase for rare
        attractors or more accurate basin fraction estimates.
    nsteps : int
        Steps per trajectory (default 300). Should be long enough for
        transients to die out. Rule of thumb: 5-10x the network size.
    g : float
        Google damping factor (default 0.85). Higher = truer to dynamics,
        but may miss rare attractors. Lower = more uniform, finds rare states.
    top_k : int
        Number of top states to return (default 10).
    seed : int or None
        Random seed for reproducibility.

    Returns
    -------
    dict with keys:

        "stationary_dist" : dict
            Maps state tuple -> stationary probability for all visited states.

        "top_states" : list of dict
            Top top_k states by stationary probability. Each dict contains:
                "rank"         : int
                "state"        : tuple -- node values in order
                "state_labels" : dict  -- {node_name: value}
                "probability"  : float -- stationary weight
                "type"         : str   -- "fixed_point" if state maps to itself,
                                         "non_fixed_point" otherwise

        "n_states_visited" : int
            Number of distinct states observed across all trajectories.

        "method" : str
            Always "sampling_google" for this function.

    Notes
    -----
    Fixed points are states where bn_next_state(x) == x (deterministic
    self-loop). States that do not map to themselves are labelled
    non_fixed_point (they may be transient or on a limit cycle). The top
    states here are ranked by long-run (stationary) probability.

    For small networks (n <= 12), use multistate_A + google_matrix +
    stationary_distribution for exact results.

    Examples
    --------
    >>> result = stationary_distribution_sampled(
    ...     F, varF, nv, p=2,
    ...     n_samples=10000, nsteps=300,
    ...     top_k=10, seed=42,
    ... )
    >>> print(f"Visited {result['n_states_visited']} distinct states")
    >>> for s in result['top_states']:
    ...     print(f"  Rank {s['rank']}: p={s['probability']:.4f}  type={s['type']}")
    ...     on = [k for k, v in s['state_labels'].items() if v == 1]
    ...     print(f"    ON: {', '.join(on)}")

    Accepts an ``SDDS`` model in place of ``F, varF, nv, p``
    (``stationary_distribution_sampled(model, n_samples=...)``); the model's
    node names are used automatically unless ``node_names`` is given.
    """
    _m = unpack_model(F)
    if _m is not None:
        if varF is not None or nv is not None:
            raise TypeError(
                "With an SDDS model, pass parameters by keyword, e.g. "
                "stationary_distribution_sampled(model, n_samples=10000).")
        F, varF, nv, p, _nn = _m
        if node_names is None:
            node_names = _nn

    if seed is not None:
        np.random.seed(seed)

    n = len(nv)
    if node_names is None:
        node_names = [f"x{i+1}" for i in range(n)]

    # Build lookup once - reused across all 10k trajectories instead of
    # rebuilding it on every bn_next_state call (was ~3M redundant builds)
    lookup = build_lookup(varF, nv, p)

    # Step 1: run trajectories, record all observed transitions.
    # Early termination: once a trajectory revisits a state it has entered
    # a cycle - all future steps are redundant, so we stop immediately.
    state_index: dict = {}
    transitions_from: list = []
    transitions_to: list = []

    def _get_idx(state_tuple):
        if state_tuple not in state_index:
            state_index[state_tuple] = len(state_index)
        return state_index[state_tuple]

    for _ in range(n_samples):
        x = np.random.randint(0, p, size=n).astype(np.int32)
        visited_this = {}                       # state_tuple -> step index
        prev_key = _get_idx(tuple(x.tolist()))
        visited_this[prev_key] = 0
        for step in range(nsteps):
            x = bn_next_state_fast(x, F, lookup, n)
            curr_key = _get_idx(tuple(x.tolist()))
            transitions_from.append(prev_key)
            transitions_to.append(curr_key)
            if curr_key in visited_this:
                break                           # cycle detected - stop early
            visited_this[curr_key] = step + 1
            prev_key = curr_key

    N = len(state_index)

    if N == 0:
        return {
            "stationary_dist": {},
            "top_states": [],
            "n_states_visited": 0,
            "method": "sampling_google",
        }

    # Step 2: build sparse empirical transition matrix and row-normalize
    data_t = np.ones(len(transitions_from), dtype=float)
    C = sp.csr_matrix(
        (data_t, (transitions_from, transitions_to)),
        shape=(N, N),
    )
    row_sums = np.array(C.sum(axis=1)).flatten()
    row_sums[row_sums == 0] = 1
    D_inv = sp.diags(1.0 / row_sums)
    A_emp = D_inv @ C  # row-stochastic

    # Step 3 & 4: Google-damped power iteration
    # pi_{t+1} = g * A^T pi_t + (1-g) * uniform
    pi = np.ones(N, dtype=float) / N
    uniform = np.ones(N, dtype=float) / N

    for _ in range(500):
        pi_new = g * (A_emp.T @ pi) + (1 - g) * uniform
        pi_new /= pi_new.sum()
        if np.max(np.abs(pi_new - pi)) < 1e-8:
            break
        pi = pi_new
    pi = pi_new

    # Step 5: build output
    idx_to_state = {v: k for k, v in state_index.items()}
    stationary_dist = {idx_to_state[i]: float(pi[i]) for i in range(N)}

    top_indices = np.argsort(pi)[::-1][:top_k]
    top_states = []
    for rank, idx in enumerate(top_indices, start=1):
        state_tuple = tuple(int(v) for v in idx_to_state[idx])
        state_vec = np.array(state_tuple, dtype=np.int32)
        next_vec = bn_next_state_fast(state_vec, F, lookup, n)
        is_fp = bool(np.all(next_vec == state_vec))
        top_states.append({
            "rank":         rank,
            "state":        state_tuple,
            "state_labels": {node_names[i]: state_tuple[i] for i in range(n)},
            "probability":  float(pi[idx]),
            "type":         "fixed_point" if is_fp else "non_fixed_point",
        })

    result = {
        "stationary_dist":  stationary_dist,
        "top_states":       top_states,
        "n_states_visited": N,
        "method":           "sampling_google",
    }

    if save_csv:
        import pandas as pd
        from pathlib import Path as _Path
        rows = []
        for s in top_states:
            row = {"rank": s["rank"], "probability": s["probability"], "type": s["type"]}
            row.update(s["state_labels"])
            rows.append(row)
        df_csv = pd.DataFrame(rows)
        out = _Path(csv_path) if csv_path is not None else _Path.cwd() / "stationary_distribution.csv"
        df_csv.to_csv(out, index=False)

    return result

