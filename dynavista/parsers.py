"""
parsers.py - Multi-format Boolean network rule parsers.

Converts common published network formats into the (rules, node_names)
tuple that sdds_build() accepts.

Supported input formats
-----------------------
1. BoolNet (.bnet)       - R BoolNet package format, widely used in literature
2. BooleanNet            - pystablemotifs / BooleanNet text format
3. Adjacency list (CSV)  - edge list with activator/inhibitor sign
4. Truth table CSV       - raw truth table, columns = nodes, rows = states
5. Plain text rules      - one rule per line, flexible syntax

All parsers return:
    rules      : list[str]   - GF(p) polynomial or Boolean rule strings
    node_names : list[str]   - ordered node names

Usage
-----
    from dynavista.parsers import parse_boolnet, parse_booleannet, parse_adjacency_csv

    rules, names = parse_boolnet("my_network.bnet")
    varF, nv, F = sdds_build(rules, names, p=2)
"""

from __future__ import annotations

import re
from pathlib import Path
from typing import Optional

import numpy as np
import pandas as pd


# ---------------------------------------------------------------------------
# BoolNet format (.bnet)
# ---------------------------------------------------------------------------

def parse_boolnet(path: str | Path) -> tuple[list[str], list[str]]:
    """
    Parse a BoolNet (.bnet) file into DynaVista rule format.

    BoolNet format (used by R BoolNet package and widely in published models):

        targets, factors
        NodeA, NodeB & NodeC
        NodeB, NodeA | !NodeC
        NodeC, 1

    Operators:
        &   -> AND
        |   -> OR
        !   -> NOT
        ~   -> NOT (alternative)
        <-> -> XNOR (not yet supported)

    Parameters
    ----------
    path : str or Path
        Path to .bnet file.

    Returns
    -------
    rules : list[str]
        Boolean form rules, ready to pass to sdds_build().
    node_names : list[str]
        Node names in rule order.

    Examples
    --------
    >>> rules, names = parse_boolnet("network.bnet")
    >>> varF, nv, F = sdds_build(rules, names, p=2)
    """
    path = Path(path)
    lines = path.read_text().splitlines()

    node_names = []
    rules = []

    for line in lines:
        line = line.strip()
        if not line or line.startswith("#") or line.lower().startswith("targets"):
            continue
        if "," not in line:
            continue

        parts = line.split(",", 1)
        target = parts[0].strip()
        rule_str = parts[1].strip()

        node_names.append(target)
        rules.append(_boolnet_to_dynavista(rule_str))

    return rules, node_names


def _boolnet_to_dynavista(rule: str) -> str:
    """Convert BoolNet operator syntax to DynaVista Boolean syntax."""
    # Normalize whitespace
    rule = rule.strip()
    # Replace ! and ~ with NOT
    rule = re.sub(r'[!~]\s*', 'NOT ', rule)
    # Replace & with AND, | with OR
    rule = re.sub(r'\s*&\s*', ' AND ', rule)
    rule = re.sub(r'\s*\|\s*', ' OR ', rule)
    # Normalize TRUE/FALSE/1/0
    rule = re.sub(r'\bTRUE\b', '1', rule, flags=re.IGNORECASE)
    rule = re.sub(r'\bFALSE\b', '0', rule, flags=re.IGNORECASE)
    return rule.strip()


# ---------------------------------------------------------------------------
# BooleanNet / pystablemotifs text format
# ---------------------------------------------------------------------------

def parse_booleannet(path: str | Path) -> tuple[list[str], list[str]]:
    """
    Parse a BooleanNet / pystablemotifs text format network file.

    Format (one rule per line):

        NodeA* = NodeB AND NodeC
        NodeB* = NodeA OR NOT NodeC
        NodeC* = True

    OR without asterisks:

        NodeA = NodeB AND NodeC

    Operators: AND, OR, NOT (case-insensitive).

    Parameters
    ----------
    path : str or Path
        Path to the network text file.

    Returns
    -------
    rules : list[str]
    node_names : list[str]
    """
    path = Path(path)
    lines = path.read_text().splitlines()

    node_to_rule = {}

    for line in lines:
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        if "=" not in line:
            continue

        lhs, rhs = line.split("=", 1)
        node = lhs.strip().rstrip("*").strip()
        rule = rhs.strip()
        node_to_rule[node] = rule

    node_names = list(node_to_rule.keys())
    rules = [node_to_rule[n] for n in node_names]

    return rules, node_names


# ---------------------------------------------------------------------------
# Plain text rules (flexible, DynaVista-native)
# ---------------------------------------------------------------------------

def parse_rules_txt(path: str | Path) -> tuple[list[str], list[str]]:
    """
    Parse a plain text file of DynaVista rules.

    Format - two accepted styles:

    Style 1 (name = rule):
        KEAP1 = 1
        LKB1 = 1
        KRAS = 0
        Methionine = Lat1 OR Homocysteine

    Style 2 (rule only, one per line, node names provided separately):
        1
        1
        0
        x5*x12+x5+x12

    Parameters
    ----------
    path : str or Path
        Path to the rules text file.

    Returns
    -------
    rules : list[str]
    node_names : list[str]
        If Style 2 (no names), returns ["x1", "x2", ...].
    """
    path = Path(path)
    lines = [l.strip() for l in path.read_text().splitlines()
             if l.strip() and not l.strip().startswith("#")]

    # Detect style: does any line contain "="?
    has_names = any("=" in line for line in lines)

    if has_names:
        node_names = []
        rules = []
        for line in lines:
            if "=" in line:
                name, rule = line.split("=", 1)
                node_names.append(name.strip())
                rules.append(rule.strip())
            else:
                # Bare rule without name - number it
                rules.append(line.strip())
                node_names.append(f"x{len(rules)}")
        return rules, node_names
    else:
        rules = lines
        node_names = [f"x{i+1}" for i in range(len(rules))]
        return rules, node_names


# ---------------------------------------------------------------------------
# Adjacency list CSV
# ---------------------------------------------------------------------------

def parse_adjacency_csv(
    path: str | Path,
    source_col: str = "source",
    target_col: str = "target",
    sign_col: Optional[str] = "sign",
    positive_values: list = None,
    negative_values: list = None,
    default_logic: str = "OR",
) -> tuple[list[str], list[str]]:
    """
    Convert an edge-list CSV to Boolean rules.

    Constructs a simple Boolean rule for each target node by combining
    its activating and inhibiting inputs with OR/AND logic.

    CSV format (minimum required columns):
        source, target, sign
    where sign indicates activation (+1, "activates", "positive") or
    inhibition (-1, "inhibits", "negative", "represses").

    Limitations: This parser produces simple OR-of-activators rules.
    Complex nested logic (e.g. "A AND (B OR C)") cannot be inferred
    from an edge list alone - use BoolNet or BooleanNet format for that.

    Parameters
    ----------
    path : str or Path
        Path to the CSV file.
    source_col, target_col : str
        Column names for source and target nodes.
    sign_col : str or None
        Column name for edge sign. If None, all edges treated as activation.
    positive_values : list
        Values in sign_col indicating activation. Default: [1, "+1", "+", "activates",
        "activation", "positive"].
    negative_values : list
        Values in sign_col indicating inhibition. Default: [-1, "-1", "-", "inhibits",
        "inhibition", "negative", "represses"].
    default_logic : str
        "OR" - activators combined with OR (default, most common)
        "AND" - activators combined with AND

    Returns
    -------
    rules : list[str]
        Boolean rules in DynaVista format.
    node_names : list[str]
        All nodes, targets first (in order of first appearance as target),
        then source-only nodes appended.
    """
    if positive_values is None:
        positive_values = [1, "+1", "+", "activates", "activation", "positive", "1"]
    if negative_values is None:
        negative_values = [-1, "-1", "-", "inhibits", "inhibition",
                           "negative", "represses", "-1"]

    df = pd.read_csv(path)
    df.columns = [c.lower().strip() for c in df.columns]

    # Normalize column names
    src = source_col.lower()
    tgt = target_col.lower()
    sgn = sign_col.lower() if sign_col else None

    # Collect all nodes
    all_nodes = list(dict.fromkeys(
        list(df[tgt].unique()) + list(df[src].unique())
    ))

    # Build activator/inhibitor lists per target
    activators = {n: [] for n in all_nodes}
    inhibitors = {n: [] for n in all_nodes}

    for _, row in df.iterrows():
        s, t = str(row[src]).strip(), str(row[tgt]).strip()
        if sgn and sgn in df.columns:
            sign_val = row[sgn]
            if str(sign_val).strip() in [str(v) for v in negative_values]:
                inhibitors[t].append(s)
            else:
                activators[t].append(s)
        else:
            activators[t].append(s)

    # Build rules
    rules = []
    node_names = all_nodes

    for node in node_names:
        acts = activators[node]
        inhs = inhibitors[node]

        act_parts = []
        for a in acts:
            act_parts.append(a)

        inh_parts = []
        for inh in inhs:
            inh_parts.append(f"NOT {inh}")

        all_parts = act_parts + inh_parts

        if not all_parts:
            rules.append("0")  # no inputs = off
        elif len(all_parts) == 1:
            rules.append(all_parts[0])
        else:
            joiner = f" {default_logic} "
            rules.append(joiner.join(all_parts))

    return rules, node_names


# ---------------------------------------------------------------------------
# Truth table CSV
# ---------------------------------------------------------------------------

def parse_truth_table_csv(
    path: str | Path,
    node_names: Optional[list[str]] = None,
    p: int = 2,
    header: str | bool = "infer",
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Load a pre-computed truth table from CSV directly into F, varF, nv.

    This bypasses sdds_build entirely. Use when you already have truth
    tables computed (e.g. from Macaulay2 or another tool) and want to
    use DynaVista for simulation.

    CSV format:
        - Rows = states (p^n rows for an all-inputs table, or p^MAXnv rows)
        - Columns = nodes (n columns)
        - Values = output states (0 to p-1)
        - Optional header row with node names

    Note: This format assumes a full truth table where every node has the
    same number of inputs (MAXnv). For the sparse varF structure needed by
    sdds_build outputs, use sdds_build from rules instead.

    Parameters
    ----------
    path : str or Path
    node_names : list of str, optional
        If None, reads from the CSV header when one is present, otherwise
        generates x1, x2, ...
    p : int
        Number of states.
    header : {"infer", True, False}
        Whether the first CSV row is a node-name header. "infer" (default)
        treats it as a header only if it is not a valid data row (an
        all-integer first row with values in 0..p-1 is data). True forces a
        header; False forces none, so a headerless table keeps all its rows.

    Returns
    -------
    varF : np.ndarray  - identity mapping (each node takes all inputs)
    nv   : np.ndarray
    F    : np.ndarray
    """
    path = Path(path)

    # Header handling is explicit so a headerless table keeps every row.
    #   header="infer" (default): the first row is a node-name header only if
    #     it is not itself a valid data row; an all-integer first row (every
    #     field a state value in 0..p-1) is data, not names.
    #   header=True : force the first row to be node-name labels.
    #   header=False: force no header; every row is data.
    first = pd.read_csv(path, header=None, nrows=1).iloc[0].tolist()

    def _is_data_row(vals):
        try:
            return all(0 <= int(v) < p for v in vals)
        except (ValueError, TypeError):
            return False

    if header == "infer":
        has_header = not _is_data_row(first)
    else:
        has_header = bool(header)

    df = pd.read_csv(path, header=0 if has_header else None)

    F = df.values.astype(int)
    n = F.shape[1]

    if node_names is None:
        if has_header:
            node_names = list(df.columns)
        else:
            node_names = [f"x{i+1}" for i in range(n)]

    nv_val = int(round(np.log(F.shape[0]) / np.log(p)))
    nv = nv_val * np.ones(n, dtype=int)

    # Build identity varF: every node reads inputs x1..x(nv_val) in order, so
    # output column k maps back to the same input variables the row index was
    # built from (varF[j, k] = j + 1).
    varF = np.tile(np.arange(1, nv_val + 1).reshape(-1, 1), (1, n)).astype(int)

    return varF, nv, F


# ---------------------------------------------------------------------------
# Auto-detect format and parse
# ---------------------------------------------------------------------------

def parse_network(path: str | Path, **kwargs) -> tuple[list[str], list[str]]:
    """
    Auto-detect network file format and parse to (rules, node_names).

    Detection logic:
        .bnet              -> parse_boolnet
        .txt with * =      -> parse_booleannet
        .txt without * =   -> parse_rules_txt
        .csv with source/target columns -> parse_adjacency_csv
        .csv otherwise     -> parse_truth_table_csv (returns F directly)

    Parameters
    ----------
    path : str or Path
    **kwargs : passed to the detected parser.

    Returns
    -------
    rules : list[str]
    node_names : list[str]
    """
    path = Path(path)
    suffix = path.suffix.lower()

    if suffix == ".bnet":
        return parse_boolnet(path, **kwargs)

    if suffix == ".csv":
        # Peek at header to detect adjacency vs truth table
        header = pd.read_csv(path, nrows=0).columns.tolist()
        lower_header = [c.lower() for c in header]
        if "source" in lower_header or "target" in lower_header:
            return parse_adjacency_csv(path, **kwargs)
        else:
            # Truth table - return F directly (different signature)
            raise ValueError(
                "CSV truth tables return (varF, nv, F) not (rules, names). "
                "Use parse_truth_table_csv() directly."
            )

    if suffix in (".txt", ".boolnet", ".bn"):
        # Peek at content to distinguish BooleanNet vs plain rules
        content = path.read_text()
        if "*" in content or (
            "=" in content and
            re.search(r'\b(AND|OR|NOT)\b', content, re.IGNORECASE)
        ):
            return parse_booleannet(path, **kwargs)
        elif "=" in content:
            return parse_rules_txt(path, **kwargs)
        else:
            return parse_rules_txt(path, **kwargs)

    raise ValueError(
        f"Cannot auto-detect format for '{path}'. "
        "Use parse_boolnet, parse_booleannet, parse_rules_txt, or "
        "parse_adjacency_csv directly."
    )
