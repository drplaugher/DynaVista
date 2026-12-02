"""
sdds_build.py - Build SDDS truth table structures from network rules.

Direct Python port of SDDS_Build.m (Daniel Plaugher, 2022).

Accepts all common Boolean/polynomial rule formats, mixed freely:
    Polynomial GF(2) : x1*x2 + x1 + x2
    Boolean word      : x1 AND x2, x1 OR x2, NOT x1
    Symbol operators  : x1 & x2, x1 | x2, !x1, ~x1
    pystablemotifs    : x1 *= x2 & !x3  (parsed from RULES_2 block form)
    Mixed             : (x1+1) | x2, (!x1) | x2 & x3
    Constants         : 1, 0, TRUE, FALSE

All formats are unified by first normalizing to pure sympy-evaluable
polynomial expressions over GF(2), then evaluating the truth table.
"""

import re
import numpy as np
import sympy as sp

from .utils import dec2multistate


# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------

def sdds_build(
    rules: list[str],
    node_names: list[str],
    p: int = 2,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Build SDDS truth table structures from network update rules.

    Equivalent to MATLAB SDDS_Build(syms, f, p).

    Parameters
    ----------
    rules : list of str
        Update rules for each node. One per node, in order. The format of
        each rule is detected automatically, so polynomial, Boolean word,
        symbol, and mixed syntax can be freely combined - the caller does
        not need to declare the format. Also accepts the pystablemotifs
        block string format via parse_rules_block() before passing here.
    node_names : list of str
        Ordered node names. node_names[0] = x1, node_names[1] = x2, ...
    p : int
        Number of discrete states (default 2 for Boolean).

        NOTE: Boolean-word and symbol operators (AND, OR, NOT, &, |, !, ~) are
        defined over GF(2) and are only valid for p = 2. For multi-state
        networks (p > 2) you must supply rules as explicit GF(p) polynomials
        (e.g. "2*x1 + x2"); passing Boolean/symbol operators with p > 2 raises
        a ValueError rather than silently producing incorrect truth tables.

    Returns
    -------
    varF : np.ndarray, shape (MAXnv, n), dtype int
        Input variable indices per node (1-indexed). Unused = -1.
    nv : np.ndarray, shape (n,), dtype int
        Number of input variables per node.
    F : np.ndarray, shape (p^MAXnv, n), dtype int
        Truth table. F[row, i] = output of node i for input state row.
        Unused entries = -1.
    """
    n = len(rules)
    if len(node_names) != n:
        raise ValueError(
            f"len(rules)={n} must equal len(node_names)={len(node_names)}"
        )

    # Boolean-word / symbol operators are GF(2)-only. For p > 2 they would be
    # translated with the p=2 polynomial identities (e.g. NOT x -> x+1), which
    # is incorrect over GF(p). Fail loudly instead of returning a wrong table.
    if p > 2:
        _bool_op = re.compile(r"(?<![A-Za-z0-9_])(AND|OR|NOT)(?![A-Za-z0-9_])",
                              re.IGNORECASE)
        for k, rule in enumerate(rules):
            if _bool_op.search(rule) or re.search(r"[&|!~]", rule):
                raise ValueError(
                    f"Rule {k} ({rule!r}) uses Boolean/symbol operators "
                    f"(AND, OR, NOT, &, |, !, ~), which are only valid for "
                    f"p=2. For p={p}, supply an explicit GF({p}) polynomial "
                    f"instead (e.g. '2*x1 + x2')."
                )

    # Build sympy symbol map: xi for positional references
    sym_map = {f"x{i+1}": sp.Symbol(f"x{i+1}") for i in range(n)}
    # Also allow node names directly
    name_to_sym = {
        name.lower(): sp.Symbol(f"x{i+1}")
        for i, name in enumerate(node_names)
    }

    # Parse all rules into sympy GF(2) polynomial expressions
    sym_rules = []
    for k, rule in enumerate(rules):
        expr = _rule_to_poly_expr(rule, node_names, sym_map, name_to_sym, p)
        sym_rules.append(expr)

    # nv: number of symbolic variables per rule
    nv = np.zeros(n, dtype=int)
    rule_vars = []
    for k, expr in enumerate(sym_rules):
        vs = sorted(
            sp.sympify(expr).free_symbols,
            key=lambda s: int(s.name[1:])
        )
        rule_vars.append(vs)
        nv[k] = len(vs)

    MAXnv = int(nv.max()) if nv.max() > 0 else 1

    # Build F truth table
    F = -1 * np.ones((p ** MAXnv, n), dtype=int)
    for k, expr in enumerate(sym_rules):
        vs = rule_vars[k]
        num_v = len(vs)
        size_ss = p ** num_v if num_v > 0 else 1

        if num_v == 0:
            const_val = int(sp.simplify(expr)) % p
            F[0, k] = const_val
        else:
            for j in range(size_ss):
                state = dec2multistate(j, p, num_v)
                subs_dict = {vs[m]: int(state[m]) for m in range(num_v)}
                val = expr.subs(subs_dict)
                F[j, k] = int(sp.simplify(val)) % p

    # Build varF
    varF = -1 * np.ones((MAXnv, n), dtype=int)
    for k in range(n):
        for j, sym in enumerate(rule_vars[k]):
            varF[j, k] = int(sym.name[1:])

    return varF, nv, F


# ---------------------------------------------------------------------------
# Block-format parser (pystablemotifs / RULES_2 style)
# ---------------------------------------------------------------------------

def parse_rules_block(block: str) -> tuple[list[str], list[str]]:
    """
    Parse a pystablemotifs-style multi-line rule block into (rules, node_ids).

    Accepts the format used in RULES_2 and the uploaded config reference:
        x1  *=  x22 | x45 | x50
        x2  *=  x55
        x3  *=  !x1 & x2

    Also accepts := as the separator.

    Parameters
    ----------
    block : str
        Multi-line string of rules, one per line.

    Returns
    -------
    rules : list[str]
        Rule expressions in order.
    node_ids : list[str]
        Node variable names in order (e.g. ["x1", "x2", ...]).
    """
    lines = block.strip().splitlines()
    node_ids = []
    rules = []
    for line in lines:
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        # Match: xN *= rule  or  xN := rule  or  NodeName *= rule
        m = re.match(r'^(\S+)\s*\*?=\s*(.+)$', line)
        if m:
            node_id = m.group(1).strip()
            rule    = m.group(2).strip()
            node_ids.append(node_id)
            rules.append(rule)
    return rules, node_ids


# ---------------------------------------------------------------------------
# Core conversion: any rule string - sympy GF(2) polynomial expression
# ---------------------------------------------------------------------------

def _rule_to_poly_expr(
    rule: str,
    node_names: list[str],
    sym_map: dict,
    name_to_sym: dict,
    p: int,
) -> sp.Expr:
    """
    Convert any rule string to a sympy expression representing a GF(p) polynomial.

    Strategy:
      1. Substitute node names - xi variables
      2. Normalize all operator variants (!, ~, &, |, AND, OR, NOT) - a
         canonical intermediate form where:
           NOT x  -  (x+1)          [GF(2) negation as polynomial]
           A OR B -  (A*B + A + B)  [GF(2) OR]
           A AND B - (A*B)          [GF(2) AND = multiplication]
      3. Parse the resulting expression with sympy
    """
    rule = rule.strip()

    # Handle trivial constants first
    if rule in ('1', 'TRUE', 'true'):
        return sp.Integer(1)
    if rule in ('0', 'FALSE', 'false'):
        return sp.Integer(0)

    # Substitute node names - xi
    rule = _substitute_names(rule, node_names)

    # Normalize to a sympy-parseable polynomial expression
    rule = _to_sympy_poly(rule, p)

    # Parse with sympy
    try:
        expr = sp.sympify(rule, locals={**sym_map, **name_to_sym})
    except Exception as e:
        raise ValueError(f"Could not parse rule '{rule}': {e}")

    return expr


def _to_sympy_poly(rule: str, p: int = 2) -> str:
    """
    Convert any Boolean/polynomial/mixed rule string to a pure sympy
    polynomial string by recursively processing operators.

    This handles all combinations:
      - Pure polynomial:  x1*x2+x1+x2
      - Pure Boolean:     x1 AND x2, x1 OR x2, NOT x1
      - Symbol ops:       x1 & x2, x1 | x2, !x1, ~x1
      - Mixed:            (x1+1) | x2, (!x1) | (!x2) & x3
      - Nested:           (x1 | x2) & (!x3)
    """
    rule = rule.strip()

    # Step 1: Convert ! and ~ to NOT word form
    rule = re.sub(r'[!~]\s*(x\d+)', r' NOT \1 ', rule)
    rule = re.sub(r'[!~]\s*\(', r' NOT (', rule)
    rule = re.sub(r'[!~]\s*', r' NOT ', rule)

    # Step 2: Convert & to AND, | to OR
    rule = re.sub(r'\s*&\s*', ' AND ', rule)
    rule = re.sub(r'\s*\|\s*', ' OR ', rule)

    # Step 3: Normalize whitespace
    rule = re.sub(r'\s+', ' ', rule).strip()

    # Step 4: Parse the expression tree and convert to polynomial
    # We use a recursive descent parser to handle arbitrary nesting
    expr_str, end = _parse_expr_str(rule, 0)
    # The whole expression must be consumed. Anything left over is syntax the
    # parser does not support (e.g. XOR) or a stray trailing token; fail loudly
    # rather than silently building from only the part that parsed.
    while end < len(rule) and rule[end] == ' ':
        end += 1
    if end < len(rule):
        raise ValueError(
            f"Unsupported or leftover syntax {rule[end:]!r} in rule {rule!r}. "
            f"Supported operators: AND/&, OR/|, NOT/!/~, and polynomial + and *."
        )
    return expr_str


def _parse_expr_str(s: str, pos: int) -> tuple[str, int]:
    """
    Recursive descent parser that converts a Boolean expression string
    to a GF(2) polynomial string.

    Handles OR (lowest precedence), then AND, then NOT, then atoms.
    Returns (polynomial_string, new_position).
    """
    s = s.strip()
    # Parse at OR level (lowest precedence)
    return _parse_or(s, pos)


def _parse_not(s: str, pos: int) -> tuple[str, int]:
    while pos < len(s) and s[pos] == ' ':
        pos += 1
    if s[pos:pos+3].upper() == 'NOT' and (pos+3 >= len(s) or not s[pos+3].isalnum()):
        pos += 3
        while pos < len(s) and s[pos] == ' ':
            pos += 1
        operand, pos = _parse_not(s, pos)  # right-associative
        # GF(2) NOT: NOT A = A + 1
        return f"({operand}+1)", pos
    return _parse_atom(s, pos)


def _parse_atom(s: str, pos: int) -> tuple[str, int]:
    """Parse a leaf: variable (xi), number (0/1), or parenthesized expression."""
    while pos < len(s) and s[pos] == ' ':
        pos += 1

    if pos >= len(s):
        raise ValueError(f"Unexpected end of expression: '{s}'")

    # Parenthesized expression
    if s[pos] == '(':
        pos += 1  # consume '('
        inner, pos = _parse_or(s, pos)
        # skip whitespace before ')'
        while pos < len(s) and s[pos] == ' ':
            pos += 1
        if pos < len(s) and s[pos] == ')':
            pos += 1  # consume ')'
        else:
            raise ValueError(f"Unmatched '(' in rule: '{s}'")
        return inner, pos

    # Variable: xi or xN
    m = re.match(r'x(\d+)', s[pos:])
    if m:
        var = m.group(0)
        pos += len(var)
        return var, pos

    # Number: 0 or 1 (or multi-digit for completeness)
    m = re.match(r'\d+', s[pos:])
    if m:
        num = m.group(0)
        pos += len(num)
        return num, pos

    # Polynomial addition/subtraction - pass through the + sign
    if s[pos] == '+':
        pos += 1
        right, pos = _parse_atom(s, pos)
        return f"+{right}", pos

    raise ValueError(
        f"Cannot parse character '{s[pos]}' at position {pos} in: '{s}'"
    )


def _parse_or(s: str, pos: int) -> tuple[str, int]:
    """Parse at OR precedence: Boolean OR plus polynomial '+' pass-through."""
    left, pos = _parse_and(s, pos)
    while pos < len(s):
        while pos < len(s) and s[pos] == ' ':
            pos += 1
        if pos >= len(s):
            break
        if s[pos:pos+2].upper() == 'OR' and (pos+2 >= len(s) or not s[pos+2].isalnum()):
            pos += 2
            while pos < len(s) and s[pos] == ' ':
                pos += 1
            right, pos = _parse_and(s, pos)
            left = f"({left})*({right})+({left})+({right})"
        elif s[pos] == '+':
            # Polynomial addition - pass through
            pos += 1
            while pos < len(s) and s[pos] == ' ':
                pos += 1
            right, pos = _parse_and(s, pos)
            left = f"({left})+({right})"
        else:
            break
    return left, pos


def _parse_and(s: str, pos: int) -> tuple[str, int]:
    """Parse at AND precedence: Boolean AND plus polynomial '*' pass-through."""
    left, pos = _parse_not(s, pos)
    while pos < len(s):
        while pos < len(s) and s[pos] == ' ':
            pos += 1
        if pos >= len(s):
            break
        if s[pos:pos+3].upper() == 'AND' and (pos+3 >= len(s) or not s[pos+3].isalnum()):
            pos += 3
            while pos < len(s) and s[pos] == ' ':
                pos += 1
            right, pos = _parse_not(s, pos)
            left = f"({left})*({right})"
        elif s[pos] == '*':
            pos += 1
            while pos < len(s) and s[pos] == ' ':
                pos += 1
            right, pos = _parse_not(s, pos)
            left = f"({left})*({right})"
        else:
            break
    return left, pos


# ---------------------------------------------------------------------------
# Shared helpers
# ---------------------------------------------------------------------------

def _substitute_names(rule: str, node_names: list[str]) -> str:
    """Replace node name strings with xi variables (longest names first)."""
    sorted_names = sorted(
        enumerate(node_names), key=lambda t: len(t[1]), reverse=True
    )
    for i, name in sorted_names:
        rule = re.sub(
            r'\b' + re.escape(name) + r'\b',
            f'x{i+1}', rule,
            flags=re.IGNORECASE
        )
    return rule
