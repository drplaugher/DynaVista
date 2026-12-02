"""
tests/test_sdds_api.py
======================
Coverage for the SDDS model object and the fix_node / fix_edge verbs added in
0.7.0. These lock in the public API's behavior so later refactors can't silently
break it: the new calls must stay byte-for-byte equal to the legacy array
functions, name resolution must work, and the model must stay immutable.

Run with:
    pytest tests/ -v
"""

import os
import sys

import numpy as np
import pytest

# Allow running from repo root without install
sys.path.insert(0, os.path.dirname(os.path.dirname(__file__)))

from dynavista import SDDS, sdds_build, fix_node, fix_edge
from dynavista.truth_table_mutations import fix_nodes, delete_edge

# Tiny 3-node network:  A -> B,  A|B -> C   (names let us test resolution)
NODE_NAMES = ["A", "B", "C"]
RULES = ["x3", "x1", "x1 | x2"]   # A*=C, B*=A, C*=A|B
P = 2


@pytest.fixture
def tables():
    varF, nv, F = sdds_build(RULES, NODE_NAMES, p=P)
    return F, nv, varF


@pytest.fixture
def model(tables):
    F, nv, varF = tables
    return SDDS(F, nv, varF, p=P, node_names=tuple(NODE_NAMES))


def test_build_classmethod_matches_manual(tables):
    F, nv, varF = tables
    m = SDDS.build(RULES, NODE_NAMES, p=P)
    assert np.array_equal(m.F, F)
    assert np.array_equal(m.nv, nv)
    assert np.array_equal(m.varF, varF)
    assert m.p == P
    assert tuple(m.node_names) == tuple(NODE_NAMES)


def test_fix_node_int_matches_legacy(model, tables):
    F, nv, varF = tables
    assert np.array_equal(fix_node(model, 3, 1).F, fix_node(F, nv, P, 3, 1))


def test_fix_node_name_matches_int(model):
    assert np.array_equal(fix_node(model, "C", 1).F, fix_node(model, 3, 1).F)
    assert np.array_equal(fix_node(model, "A", 0).F, fix_node(model, 1, 0).F)


def test_fix_node_batch_matches_fix_nodes(model, tables):
    F, nv, varF = tables
    new_api = fix_node(model, [("C", 1), ("A", 0)]).F
    legacy = fix_nodes(F, nv, P, [(3, 1), (1, 0)])
    assert np.array_equal(new_api, legacy)


def test_fix_edge_matches_delete_edge(model, tables):
    F, nv, varF = tables
    # edge A -> C (A=x1 is an input of C=x3)
    assert np.array_equal(fix_edge(model, "A", "C", 0).F,
                          delete_edge(F, nv, varF, P, 1, 3, 0))
    # single and list forms agree
    assert np.array_equal(fix_edge(model, 1, 3, 0).F,
                          fix_edge(model, [(1, 3, 0)]).F)


def test_model_is_immutable(model):
    before = model.F.copy()
    out = fix_node(model, "C", 1)
    assert isinstance(out, SDDS)
    assert out is not model
    assert np.array_equal(model.F, before)  # original untouched


def test_unknown_node_name_raises(model):
    with pytest.raises(ValueError):
        fix_node(model, "NOPE", 1)
    with pytest.raises(ValueError):
        fix_edge(model, "A", "NOPE", 0)


def test_legacy_array_form_still_returns_array(tables):
    F, nv, varF = tables
    out = fix_node(F, nv, P, 3, 1)
    assert isinstance(out, np.ndarray)
    assert out[0, 2] == 1  # column C overwritten to 1
