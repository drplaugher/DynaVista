"""
getting_started_spyder.py
=========================
A Spyder-friendly walkthrough of the core dynavista workflow: define a network,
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
import numpy as np
import matplotlib.pyplot as plt

from dynavista import SDDS, simulate, multistate_A, google_matrix, stationary_distribution
from dynavista.plotting import plot_simulation, plot_stationary_distribution

import dynavista
print("dynavista version:", dynavista.__version__)


# %% 2. Define a network (TLGL6)
# ---------------------------------------------------------------------------
# TLGL6 is a 6-node published Boolean model of T-cell large granular lymphocyte
# (T-LGL) leukemia describing how a cell commits to apoptosis (programmed cell
# death) versus survival. It's one of the validated example networks that ship
# with dynavista under examples/.
#
# A network is just three things: one Boolean update rule per node, a matching
# list of names, and P (states per node; 2 = Boolean). We define all three
# inline here so this script is fully self-contained -- nothing is read from an
# external file. (dynavista CAN load these from a dynavista_config_*.py file
# instead, which is handy for real projects; we show that in cell 6b and
# confirm it gives the same result.)
#
# The rules are written as GF(2) polynomials (the MATLAB/SMATA form, where '+'
# is XOR and '*' is AND, mod 2). That notation is compact but hard to read, so
# we also list an equivalent readable Boolean form (!, &, | for NOT, AND, OR)
# and print them side by side. Both forms describe identical logic.

NETWORK_NAME = "TLGL6 Network"

NODE_NAMES = [
    "S1P",        # x1  pro-survival signal
    "FLIP",       # x2  anti-apoptotic brake
    "FAS",        # x3  death receptor (input)
    "Ceramide",   # x4  pro-apoptotic lipid
    "DISC",       # x5  death-inducing complex
    "Apoptosis",  # x6  phenotype output
]

# One update rule per node, in the same order as NODE_NAMES.
# GF(2) polynomial form: '+' is XOR, '*' is AND, arithmetic is mod 2.
RULES = [
    "x4*x6+x4+x6+1",                          # x1  S1P
    "x5*x6+x5+x6+1",                          # x2  FLIP
    "x1*x6+x1+x6+1",                          # x3  FAS
    "x1*x3*x6+x1*x3+x3*x6+x3",               # x4  Ceramide
    "x2*x3*x4*x6+x2*x3*x4+x2*x3*x6+x3*x4*x6+x2*x3+x3*x4+x3*x6+x4*x6+x3+x4",  # x5  DISC
    "x5*x6+x5+x6",                            # x6  Apoptosis
]

# Simulation parameters (defined here so nothing depends on an external file).
P          = 2      # states per node (2 = Boolean)
PROPENSITY = 0.9    # per-node update probability
NSTEPS     = 20     # SDDS time steps
NINS       = 3000   # independent random trajectories to average over

# The same six rules written in readable Boolean form (!, &, | = NOT, AND, OR),
# easier for novice readers than the polynomials above. Logic is identical.
RULES_BOOLEAN = [
    "(!x4) & (!x6)",                 # x1  S1P
    "(!x5) & (!x6)",                 # x2  FLIP
    "(!x1) & (!x6)",                 # x3  FAS
    "x3 & (!x1) & (!x6)",            # x4  Ceramide
    "(x4 | (x3 & (!x2))) & (!x6)",   # x5  DISC
    "x5 | x6",                       # x6  Apoptosis
]

print(f"Network: {NETWORK_NAME}")
print(f"Nodes:   {NODE_NAMES}")
print(f"Rules:   {len(RULES)} update rules, p={P}")

print("\nUpdate rules (GF(2) polynomial  |  readable Boolean):")
_w  = max(len(name) for name in NODE_NAMES)
_pw = max(len(r) for r in RULES)
for _i, (_name, _poly, _bool) in enumerate(zip(NODE_NAMES, RULES, RULES_BOOLEAN), start=1):
    print(f"  x{_i}  {_name:<{_w}} = {_poly:<{_pw}}   =  {_bool}")

# Build the SDDS model once. `SDDS.build` runs sdds_build internally and bundles
# the truth-table structures (F, varF, nv, p) plus the node names into one object
# you pass straight to simulate / multistate_A / sweep.
model = SDDS.build(RULES, NODE_NAMES, p=P)
n = len(NODE_NAMES)
print(f"\nBuilt SDDS model for {n} nodes.")


# %% 3. Run a stochastic simulation
# ---------------------------------------------------------------------------
# `simulate` runs `nins` independent random trajectories forward `nsteps`
# steps and reports, at each step, the fraction of trajectories with each
# node ON. `c` is the propensity matrix: how likely each node's rule fires at
# a given step (what makes SDDS stochastic rather than deterministic Boolean).

c = PROPENSITY * np.ones((2, n))

Y, My = simulate(
    model, c=c,
    nsteps=NSTEPS,
    nins=NINS,
    seed=0,   # fixed seed -> reproducible
)

print(f"Endpoint (fraction ON per node after {NSTEPS} steps):")
for name, val in zip(NODE_NAMES, Y[:, -1]):
    print(f"  {name:<12} {val:.3f}")


# %% 4. Plot the simulation trajectory
# ---------------------------------------------------------------------------
# Each line is one node; flat lines by the end mean the network has settled
# into an attractor.

fig1 = plot_simulation(
    Y, NODE_NAMES,
    title=f"{NETWORK_NAME} -- Wild-Type Simulation",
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

A = multistate_A(model, c=c)
G = google_matrix(A, g=0.9)
pi = stationary_distribution(G)

print(f"pi has {len(pi)} entries and sums to {pi.sum():.6f}")


# %% 6. Plot the stationary distribution
# ---------------------------------------------------------------------------
# The tallest bars are the states the network spends the most long-run time
# in. For TLGL6 these correspond to the two known biological outcomes --
# apoptosis and survival.

fig2 = plot_stationary_distribution(
    pi, n, p=P, top_k=10, node_names=NODE_NAMES,
    title=f"{NETWORK_NAME} -- Exact Stationary Distribution (top 10 states)",
    show=False,
)
plt.show()


# %% 6b. The shortcut: load the same network from a config file
# ---------------------------------------------------------------------------
# Everything above defined the network inline so you could see every piece.
# For real projects that gets repetitive, so dynavista lets you keep the same
# RULES / NODE_NAMES / P (plus simulation settings) in a dynavista_config_*.py
# file and load them in one step. The example networks ship with such a file.
#
# This cell loads examples/TLGL6/dynavista_config_TLGL6.py and asserts it
# matches the values we typed by hand -- i.e. the inline script and the config
# file describe the SAME network. The config route and the inline route are
# interchangeable; everything above works unchanged with either.

import importlib.util
from pathlib import Path

# Find the TLGL6 example folder whether we're run from the repo root or tutorials/.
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

print(f"Loaded config: {cfg.NETWORK_NAME}")
print(f"  RULES match inline definition:      {cfg.RULES == RULES}")
print(f"  NODE_NAMES match inline definition: {cfg.NODE_NAMES == NODE_NAMES}")
print(f"  P matches inline definition:        {cfg.P == P}")

assert cfg.RULES == RULES
assert cfg.NODE_NAMES == NODE_NAMES
assert cfg.P == P
print("\nConfig network matches the inline tutorial network.")


# %% 7. Build your own network (template -- edit and re-run)
# ---------------------------------------------------------------------------
# Minimum ingredients: one rule per node (RULES), a matching list of names,
# and P (2 for Boolean). Rule syntax accepts symbolic (&, |, !), word form
# (AND, OR, NOT), or GF(2) polynomial (MATLAB/SMATA) form, mixed freely.
# Once you have RULES/NODE_NAMES/P, everything above works the same way; just
# swap these three in.

MY_RULES = [
    "!x3",       # x1 ON when x3 is OFF
    "x1",        # x2 follows x1
    "x2",        # x3 follows x2 -> the loop delays and oscillates
]
MY_NODE_NAMES = ["x1", "x2", "x3"]
MY_P = 2

my_model = SDDS.build(MY_RULES, MY_NODE_NAMES, p=MY_P)
my_n = len(MY_NODE_NAMES)
my_c = 0.9 * np.ones((2, my_n))

my_Y, my_My = simulate(my_model, c=my_c, nsteps=20, nins=1000, seed=0)

fig3 = plot_simulation(my_Y, MY_NODE_NAMES, title="My Network -- Wild-Type Simulation", show=False)
plt.show()


# %% Where to go next
# ---------------------------------------------------------------------------
# - README.md (repo root): full module reference, config-file guide,
#   mutation/control-analysis guide.
# - examples/: four more validated networks (PCC_small, KLK, TLGL_large,
#   PCC_large) with their own configs and MATLAB-reference notebooks.
