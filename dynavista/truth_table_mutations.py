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
from dataclasses import dataclass, replace
from .utils import dec2multistate, multistate2dec


@dataclass(eq=False)
class SDDS:
    """
    An SDDS model: the truth-table structures from sdds_build, bundled into one
    object so they can be threaded through a workflow and perturbed with
    ``fix_node`` / ``fix_edge`` without passing ``F``, ``nv``, ``varF`` and
    ``p`` by hand every time.

    Build it directly from rules::

        model = SDDS.build(RULES, NODE_NAMES)           # p defaults to 2

    or wrap tables you already have from sdds_build::

        varF, nv, F = sdds_build(RULES, NODE_NAMES, p=2)
        model = SDDS(F, nv, varF, p=2, node_names=NODE_NAMES)

    Nodes and edges can then be addressed either by 1-indexed number or by node
    name (names are resolved against ``node_names``)::

        mut  = fix_node(model, [("KRAS", 1), ("LKB1", 0)])   # mutant background
        test = fix_node(mut, "MEK", 0)                        # a control to test
        edge = fix_edge(model, "RAF", "MEK", 0)              # an edge control

    Each call returns a new ``SDDS``; the original is left unchanged. The raw
    tables remain available as ``model.F``, ``model.varF``, ``model.nv`` and
    ``model.p`` for ``simulate`` / Markov analysis.

    Attributes
    ----------
    F : np.ndarray, shape (p^MAXnv, n)
        Truth table.
    nv : np.ndarray, shape (n,)
        Number of inputs per node.
    varF : np.ndarray, shape (MAXnv, n)
        Input variable indices (1-indexed; unused = -1).
    p : int
        Number of discrete states (default 2 for Boolean).
    node_names : tuple of str
        Node names, in node order. Optional, but required to address nodes or
        edges by name rather than by number.
    """

    F: np.ndarray
    nv: np.ndarray
    varF: np.ndarray
    p: int = 2
    node_names: tuple = ()

    @classmethod
    def build(cls, rules, node_names, p: int = 2) -> "SDDS":
        """Build an SDDS model from rule strings (wraps ``sdds_build``)."""
        from .sdds_build import sdds_build  # local import avoids a cycle
        varF, nv, F = sdds_build(rules, node_names, p=p)
        return cls(F=F, nv=nv, varF=varF, p=p, node_names=tuple(node_names))

    def _resolve(self, node) -> int:
        """Map a node given as a 1-indexed int or a name string to its 1-indexed number."""
        if isinstance(node, (int, np.integer)):
            return int(node)
        try:
            return list(self.node_names).index(node) + 1
        except ValueError:
            raise ValueError(
                f"Unknown node name {node!r}. Known node names: {list(self.node_names)}"
            )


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

def fix_node(model_or_F, *args, **kwargs):
    """
    Fix one or more nodes to a constant value (mutation or control).

    This is the direct equivalent of replacing a rule inline before building,
    e.g. MATLAB: f(3) = 1. It locks a node's own output to v; downstream nodes
    keep reading that node's state, so the perturbation propagates through the
    dynamics the way a real mutation or control does. (Use delete_node only for
    the structural variant that also rewires downstream truth tables.)

    Two calling styles:

    1. SDDS model (recommended) -- one node or many, by number or name::

        model = SDDS.build(RULES, NODE_NAMES)
        m1 = fix_node(model, 3, 1)                      # node 3 -> 1
        m2 = fix_node(model, "KRAS", 1)                 # same, by name
        m3 = fix_node(model, [("KRAS", 1), ("LKB1", 0)])  # several at once

       Returns a new ``SDDS`` (the input is unchanged).

    2. Legacy arrays -- ``fix_node(F, nv, p, node, v)`` with a 1-indexed node::

        FF = fix_node(F, nv, p=2, node=3, v=1)

       Returns the modified truth table ``F``. Kept so existing code and the
       parity scripts keep working unchanged.

    Examples
    --------
    >>> m = fix_node(model, [("KRAS", 1), ("LKB1", 0)])  # mutant background
    >>> m = fix_node(m, "MEK", 0)                         # a control to test
    >>> FF = fix_node(F, nv, p=2, node=3, v=1)            # legacy form
    """
    if isinstance(model_or_F, SDDS):
        return _fix_node_sdds(model_or_F, *args, **kwargs)
    return _fix_node_column(model_or_F, *args, **kwargs)


def _fix_node_sdds(model: "SDDS", target, v: int = None) -> "SDDS":
    """SDDS form of fix_node: target is (node, v) single or a list of (node, v) pairs."""
    pairs = target if isinstance(target, list) else [(target, v)]
    FF = model.F.copy()
    for node, val in pairs:
        FF = _fix_node_column(FF, model.nv, model.p, model._resolve(node), val)
    return replace(model, F=FF)


def _fix_node_column(
    F: np.ndarray,
    nv: np.ndarray,
    p: int,
    node: int,
    v: int,
) -> np.ndarray:
    """
    Fix a node to constant v by overwriting its F column (the legacy core).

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


def fix_edge(model: "SDDS", tail_or_list, head=None, v: int = None) -> "SDDS":
    """
    Fix one or more edges to a constant value (pathway agonist / inhibitor).

    The edge counterpart of fix_node: it forces the influence of ``tail`` on
    ``head`` to behave as if ``tail`` were always ``v``. An edge has no state of
    its own, so this is inherently a structural operation (the same computation
    as ``delete_edge`` / MATLAB ``TruthTable_del_a_temp``) -- there is only one
    sensible way to control an edge.

    Takes an SDDS model and addresses nodes by number or name, one edge or many::

        model = SDDS.build(RULES, NODE_NAMES)
        e1 = fix_edge(model, 5, 7, 0)                     # edge 5 -> 7 held at 0
        e2 = fix_edge(model, "RAF", "MEK", 0)             # same, by name
        e3 = fix_edge(model, [(5, 7, 0), ("RAF", "MEK", 1)])  # several at once

    Returns a new ``SDDS``; the input is unchanged. For the legacy array form
    use ``delete_edge(F, nv, varF, p, tail, head, v)``.

    Parameters
    ----------
    model : SDDS
        The model to perturb.
    tail_or_list : int or str, or list of (tail, head, v)
        A single edge's tail (with ``head`` and ``v`` given), or a list of
        ``(tail, head, v)`` triples. Tail/head may be 1-indexed ints or names.
    head : int or str, optional
        Head node, for the single-edge form.
    v : int, optional
        Value to fix the edge at (0 or 1), for the single-edge form.

    Returns
    -------
    SDDS
        A new model with the edge(s) fixed.
    """
    triples = tail_or_list if isinstance(tail_or_list, list) else [(tail_or_list, head, v)]
    FF = model.F.copy()
    for tail, hd, val in triples:
        FF = delete_edge(FF, model.nv, model.varF, model.p,
                         model._resolve(tail), model._resolve(hd), val)
    return replace(model, F=FF)
