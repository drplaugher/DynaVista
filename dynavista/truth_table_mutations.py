"""
truth_table_mutations.py - Node and edge perturbations via truth table modification.

Direct Python port of:
    TruthTable_del_a_temp.m  (David Murrugarra, 2018)
    TruthTable_del_n_temp.m  (David Murrugarra, 2014)

These functions implement node and edge controls/mutations by modifying
the truth table F in-place (returning a copy). They are the backbone of
both mutation analysis and therapeutic control simulations.
"""

import numpy as np
from .utils import dec2multistate, multistate2dec


def delete_edge(
    F: np.ndarray,
    nv: np.ndarray,
    varF: np.ndarray,
    p: int,
    tail: int,
    head: int,
    v: int,
) -> np.ndarray:
    """
    Fix the edge tail -> head at value v (edge deletion / edge control).

    Equivalent to MATLAB TruthTable_del_a_temp(F, nv, varF, p, tail, head, v).

    For all rows in F[:, head] where the input corresponding to 'tail' is
    not equal to v, replace that input with v and remap the row to the
    equivalent row where tail = v. This effectively forces the influence
    of 'tail' on 'head' to always appear as if tail = v.

    Parameters
    ----------
    F : np.ndarray, shape (p^MAXnv, n), dtype int
        Truth table (will not be modified in-place; a copy is returned).
    nv : np.ndarray, shape (n,), dtype int
        Number of inputs per node.
    varF : np.ndarray, shape (MAXnv, n), dtype int
        Input variable indices (1-indexed). Unused = -1.
    p : int
        Number of discrete states.
    tail : int
        1-indexed source node of the edge to fix.
    head : int
        1-indexed target node of the edge to fix (column in F, 1-indexed).
    v : int
        Value to fix the tail input at (0 or 1 for Boolean).

    Returns
    -------
    FF : np.ndarray, shape (p^MAXnv, n), dtype int
        Modified truth table.

    Examples
    --------
    >>> FF = delete_edge(F, nv, varF, p=2, tail=2, head=3, v=0)
    """
    FF = F.copy()
    head_idx = head - 1  # convert to 0-based column index

    varF_col = varF[:, head_idx]
    nv_head = nv[head_idx]

    # Find the position of 'tail' in the input list for 'head'
    # varF uses 1-based variable numbers
    loc = None
    for j in range(nv_head):
        if varF_col[j] == tail:
            loc = j
            break
    if loc is None:
        # tail is not an input of head; no modification needed
        return FF

    size_ss = p ** nv_head

    for i in range(size_ss):
        x = dec2multistate(i, p, nv_head)
        if x[loc] != v:
            # Replace x[loc] with v and find the remapped row
            x_mod = x.copy()
            x_mod[loc] = v
            decx = multistate2dec(x_mod, p, nv_head) - 1  # 0-based
            FF[i, head_idx] = F[decx, head_idx]

    return FF


def delete_node(
    F: np.ndarray,
    nv: np.ndarray,
    varF: np.ndarray,
    p: int,
    node: int,
    v: int,
) -> np.ndarray:
    """
    Fix node at constant value v (node deletion / node control / mutation).

    Equivalent to MATLAB TruthTable_del_n_temp(F, nv, varF, p, node, v).

    For every node that receives input from 'node', removes that influence
    by fixing the input to v (calls delete_edge for each downstream target).
    Additionally, fixes the node's own update function to the constant v.

    Parameters
    ----------
    F : np.ndarray, shape (p^MAXnv, n), dtype int
        Truth table (a copy is returned).
    nv : np.ndarray, shape (n,), dtype int
        Number of inputs per node.
    varF : np.ndarray, shape (MAXnv, n), dtype int
        Input variable indices (1-indexed). Unused = -1.
    p : int
        Number of discrete states.
    node : int
        1-indexed node to fix (both its outgoing edges and its own column).
    v : int
        Value to fix the node at (0 = knock out, 1 = constitutively active).

    Returns
    -------
    FF : np.ndarray, shape (p^MAXnv, n), dtype int
        Modified truth table with 'node' locked to v.

    Examples
    --------
    # Knock out node 3 (e.g., KRAS = 0)
    >>> FF = delete_node(F, nv, varF, p=2, node=3, v=0)

    # Constitutively activate node 3 (e.g., KRAS = 1 mutation)
    >>> FF = delete_node(F, nv, varF, p=2, node=3, v=1)
    """
    n = len(nv)
    FF = F.copy()
    node_idx = node - 1  # 0-based

    # For each node i, check if 'node' is one of its inputs
    for i in range(n):
        for j in range(nv[i]):
            if varF[j, i] == node:
                # Remove edge node -> i+1 by fixing it to v
                FF = delete_edge(FF, nv, varF, p, node, i + 1, v)
                break  # each node appears at most once per column

    # Fix the node's own update column to constant v
    nv_node = nv[node_idx]
    FF[:p ** nv_node, node_idx] = v

    return FF


# ---------------------------------------------------------------------------
# Convenience: apply a list of mutations/controls in sequence
# ---------------------------------------------------------------------------

def apply_mutations(
    F: np.ndarray,
    nv: np.ndarray,
    varF: np.ndarray,
    p: int,
    mutations: list[dict],
) -> np.ndarray:
    """
    Apply a sequence of node or edge mutations/controls.

    Parameters
    ----------
    F, nv, varF, p : as in delete_node / delete_edge
    mutations : list of dict
        Each dict specifies one perturbation:
            Node mutation : {"type": "node", "node": int, "value": int}
            Edge mutation : {"type": "edge", "tail": int, "head": int, "value": int}

    Returns
    -------
    FF : np.ndarray
        Truth table after all mutations applied in order.

    Examples
    --------
    >>> mutations = [
    ...     {"type": "node", "node": 3, "value": 1},   # KRAS = 1
    ...     {"type": "node", "node": 2, "value": 0},   # LKB1 = 0
    ...     {"type": "edge", "tail": 5, "head": 7, "value": 0},
    ... ]
    >>> FF = apply_mutations(F, nv, varF, p=2, mutations=mutations)
    """
    FF = F.copy()
    for mut in mutations:
        mtype = mut.get("type", "node").lower()
        val = int(mut["value"])
        if mtype == "node":
            FF = delete_node(FF, nv, varF, p, int(mut["node"]), val)
        elif mtype == "edge":
            FF = delete_edge(FF, nv, varF, p, int(mut["tail"]), int(mut["head"]), val)
        else:
            raise ValueError(f"Unknown mutation type '{mtype}'. Use 'node' or 'edge'.")
    return FF


# ---------------------------------------------------------------------------
# Simple node fix: direct F column overwrite (preferred for pre-build use)
# ---------------------------------------------------------------------------

def fix_node(
    F: np.ndarray,
    nv: np.ndarray,
    p: int,
    node: int,
    v: int,
) -> np.ndarray:
    """
    Fix a node to a constant value by overwriting its F column.

    This is the direct Python equivalent of replacing a rule inline before
    calling sdds_build, e.g. MATLAB: f(3) = 1.

    Simpler and faster than delete_node for single-node mutations/controls
    because it does not remap downstream truth tables -- it simply locks
    the node's own output to v. Downstream nodes still receive the stochastic
    output of this node, but since it always evaluates to v, the effect
    propagates naturally through simulation.

    Use delete_node when you need to also remove the structural influence of
    a node from all downstream truth tables (edge-level rewiring).
    Use fix_node when you want to lock a node's expression to v (the common
    case for mutations and therapeutic controls).

    Parameters
    ----------
    F : np.ndarray, shape (p^MAXnv, n)
        Truth table from sdds_build. A copy is returned.
    nv : np.ndarray, shape (n,)
        Number of inputs per node.
    p : int
        Number of discrete states.
    node : int
        1-indexed node to fix.
    v : int
        Value to fix to (0 = knock out, 1 = constitutively active).

    Returns
    -------
    FF : np.ndarray
        Modified truth table with node column set to constant v.

    Examples
    --------
    >>> FF = fix_node(F, nv, p=2, node=3, v=1)   # KRAS = 1 (mutation)
    >>> FF = fix_node(F, nv, p=2, node=9, v=0)   # RAFi (inhibition)
    """
    FF = F.copy()
    node_idx = node - 1
    nv_node = nv[node_idx]
    FF[:p ** nv_node, node_idx] = v
    return FF


def fix_nodes(
    F: np.ndarray,
    nv: np.ndarray,
    p: int,
    node_value_pairs: list[tuple[int, int]],
) -> np.ndarray:
    """
    Fix multiple nodes to constant values in one call.

    Convenience wrapper around fix_node for applying several
    mutations or controls simultaneously.

    Parameters
    ----------
    F : np.ndarray
        Truth table from sdds_build.
    nv : np.ndarray
        Number of inputs per node.
    p : int
        Number of discrete states.
    node_value_pairs : list of (node, value) tuples
        Each tuple is (1-indexed node, value to fix at).

    Returns
    -------
    FF : np.ndarray
        Modified truth table.

    Examples
    --------
    >>> FF = fix_nodes(F, nv, p=2, node_value_pairs=[
    ...     (3, 1),   # KRAS = 1
    ...     (2, 0),   # LKB1 = 0
    ...     (1, 0),   # KEAP1 = 0
    ... ])
    """
    FF = F.copy()
    for node, v in node_value_pairs:
        FF = fix_node(FF, nv, p, node, v)
    return FF
