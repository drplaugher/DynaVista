"""
tests/test_run_from_config.py
=============================
Smoke test for the config-driven pipeline entry point `run_from_config`.

The rest of the suite exercises the low-level engine (build, simulate, mutate,
Markov). This file covers the headline user-facing entry point end-to-end: it
loads a real example config (TLGL6), runs the full pipeline with figures
disabled, and asserts the returned results dict has the expected structure.

It does not re-check numerical correctness (that is covered by
test_markov_validation.py); it guards against the pipeline wiring breaking —
e.g. a rename or refactor silently breaking run_from_config.

Run with:
    python -m pytest tests/test_run_from_config.py -v
"""

import os
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")  # headless: no display needed for the smoke test

import pytest

# Allow running from repo root without install
sys.path.insert(0, os.path.dirname(os.path.dirname(__file__)))

from dynavista import run_from_config

_TLGL6_CONFIG = (
    Path(__file__).resolve().parent.parent
    / "examples" / "TLGL6" / "dynavista_config_TLGL6.py"
)


@pytest.mark.skipif(
    not _TLGL6_CONFIG.exists(),
    reason="TLGL6 example config not found",
)
def test_run_from_config_tlgl6_smoke(tmp_path, monkeypatch):
    """run_from_config on TLGL6 completes and returns a structured dict.

    Runs in a temp working directory so the pipeline's OUTPUT_DIR is created
    under tmp_path rather than polluting the repo tree, and with figures
    neither saved nor shown.
    """
    monkeypatch.chdir(tmp_path)

    results = run_from_config(
        _TLGL6_CONFIG,
        verbose=False,
        save_figures=False,
        show_figures=False,
    )

    # Structure: a dict with at least the wildtype condition present.
    assert isinstance(results, dict)
    assert "wildtype" in results, (
        f"expected a 'wildtype' condition in results; got keys {list(results)}"
    )

    # The TLGL6 config enables the sweep and stationary stages; confirm the
    # pipeline actually populated those sections rather than silently skipping.
    assert "_sweep" in results, "sweep stage did not populate results['_sweep']"
    assert "_stationary" in results, (
        "stationary stage did not populate results['_stationary']"
    )

    # The stationary section should carry a per-condition entry for wildtype
    # with a non-empty top-states ranking.
    wt_stationary = results["_stationary"].get("wildtype")
    assert wt_stationary is not None, "no wildtype entry under results['_stationary']"
    assert wt_stationary["top_states"], "wildtype stationary ranking is empty"
