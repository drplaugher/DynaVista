"""
getting_started_spyder.py
=========================
A Spyder-friendly walkthrough of the core dynavista workflow: load a network,
run a simulation, compute its exact stationary distribution, and plot both.

This mirrors tutorials/getting_started.ipynb (the full teaching notebook --
read that first if you're brand new to dynavista). This script is for users who
prefer an IDE to a browser notebook.

How to use in Spyder
--------------------
Each "# %%" marker starts a new *cell*. Put your cursor in a cell and press
Ctrl+Enter (Windows/Linux) or Cmd+Return (Mac) to run just that cell, or
Shift+Enter to run it and advance. Run the cells top to bottom on your first
pass.

Before running: install dynavista from the repo root with
    pip install -e .
which pulls in everything needed (numpy, scipy, sympy, matplotlib, pandas,
joblib, openpyxl) -- no extra setup.

Windows note: to run the test suite, use
    python -m pytest
rather than plain `pytest` (avoids a common Windows PATH issue).
"""

# %% 1. Imports and sanity check
# ---------------------------------------------------------------------------
import importlib.util
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt

from dynavista import sdds_build, simulate, multistate_A, google_matrix, stationary_distribution
from dynavista.plotting import plot_simulation, plot_stationary_distribution

import dynavista
print("dynavista version:", dynavista.__version__)


# %% 2. Load a real network (TLGL6)
# ---------------------------------------------------------------------------
# TLGL6 is a 6-node published model of T-cell large granular lymphocyte
# leukemia (apoptosis vs. survival). Its rules live in examples/TLGL6/. We
# load that config file, then build the internal truth-table structures the
# simulator needs.

for candidate in (Path.cwd(), Path.cwd().parent):
    tlgl6_dir = candidate / "examples" / "TLGL6"
    if tlgl6_dir.exists():
        break
else:
    raise FileNotFoundError(
        "Could not find examples/TLGL6 -- run from the repo root or tutorials/."
    )

spec = importlib.util.spec_from_file_location("cfg_tlgl6", tlgl6_dir / "dynavista_config_TLGL6.py")
cfg = importlib.util.module_from_spec(spec)
spec.loader.exec_module(cfg)

print(f"Network: {cfg.NETWORK_NAME}")
print(f"Nodes:   {cfg.NODE_NAMES}")
print(f"Rules:   {len(cfg.RULES)} update rules, p={cfg.P}")

varF, nv, F = sdds_build(cfg.RULES, cfg.NODE_NAMES, p=cfg.P)
n = len(cfg.NODE_NAMES)


# %% 3. Run a stochastic simulation
# ---------------------------------------------------------------------------
# `simulate` runs `nins` independent random trajectories forward `nsteps`
# steps and reports, at each step, the fraction of trajectories with each
# node ON. `c` is the propensity matrix: how likely each node's rule fires at
# a given step (what makes SDDS stochastic rather than deterministic Boolean).

c = cfg.PROPENSITY * np.ones((2, n))

Y, My = simulate(
    F, varF, nv, p=cfg.P, c=c,
    nsteps=cfg.NSTEPS,
    nins=cfg.NINS,
    seed=0,   # fixed seed -> reproducible
)

print(f"Endpoint (fraction ON per node after {cfg.NSTEPS} steps):")
for name, val in zip(cfg.NODE_NAMES, Y[:, -1]):
    print(f"  {name:<12} {val:.3f}")


# %% 4. Plot the simulation trajectory
# ---------------------------------------------------------------------------
# Each line is one node; flat lines by the end mean the network has settled
# into an attractor.

fig1 = plot_simulation(
    Y, cfg.NODE_NAMES,
    title=f"{cfg.NETWORK_NAME} -- Wild-Type Simulation",
    show=False,
)
plt.show()


# %% 5. Compute the exact stationary distribution
# ---------------------------------------------------------------------------
# For small networks (TLGL6: 2^6 = 64 states) dynavista can compute the exact
# long-run probability of every state -- not just simulate and sample. This
# uses a PageRank-style "Google matrix": the stochastic SDDS transition matrix
# is damped with a little uniform noise (g=0.9), guaranteeing a unique
# stationary distribution.

A = multistate_A(F, varF, nv, c, p=cfg.P)
G = google_matrix(A, g=0.9)
pi = stationary_distribution(G)

print(f"pi has {len(pi)} entries and sums to {pi.sum():.6f}")


# %% 6. Plot the stationary distribution
# ---------------------------------------------------------------------------
# The tallest bars are the states the network spends the most long-run time
# in. For TLGL6 these correspond to the two known biological outcomes --
# apoptosis and survival.

fig2 = plot_stationary_distribution(
    pi, n, p=cfg.P, top_k=10, node_names=cfg.NODE_NAMES,
    title=f"{cfg.NETWORK_NAME} -- Exact Stationary Distribution (top 10 states)",
    show=False,
)
plt.show()


# %% 7. Build your own network (template -- edit and re-run)
# ---------------------------------------------------------------------------
# Minimum ingredients: one rule per node (RULES), a matching list of names,
# and P (2 for Boolean). Rule syntax accepts symbolic (&, |, !), word form
# (AND, OR, NOT), or GF(2) polynomial (MATLAB/SMATA) form, mixed freely.
# Once you have RULES/NODE_NAMES/P, everything above works the same way; just
# swap these three in for cfg.RULES / cfg.NODE_NAMES / cfg.P.

MY_RULES = [
    "!x3",       # x1 ON when x3 is OFF
    "x1",        # x2 follows x1
    "x2",        # x3 follows x2 -> the loop delays and oscillates
]
MY_NODE_NAMES = ["x1", "x2", "x3"]
MY_P = 2

my_varF, my_nv, my_F = sdds_build(MY_RULES, MY_NODE_NAMES, p=MY_P)
my_n = len(MY_NODE_NAMES)
my_c = 0.9 * np.ones((2, my_n))

my_Y, my_My = simulate(my_F, my_varF, my_nv, p=MY_P, c=my_c, nsteps=20, nins=1000, seed=0)

fig3 = plot_simulation(my_Y, MY_NODE_NAMES, title="My Network -- Wild-Type Simulation", show=False)
plt.show()


# %% Where to go next
# ---------------------------------------------------------------------------
# - README.md (repo root): full module reference, config-file guide,
#   mutation/control-analysis guide.
# - examples/: four more validated networks (PCC_small, KLK, TLGL_large,
#   PCC_large) with their own configs and MATLAB-reference notebooks.
