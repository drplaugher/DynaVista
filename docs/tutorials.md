# Tutorials

This page is task-oriented: it shows how to run dynavista on your own network,
then points to fully worked example notebooks you can open and execute.

If you just want the shortest possible script, see the
[Quick start](index.md#quick-start) on the home page.

---

## Three ways to run a network

Pick the level of control you need — they all use the same simulator underneath.

### 1. The config file (no Python required beyond one line)

This is the easiest path and the one most users want. Each folder under
`examples/` contains a `dynavista_config_*.py` file. Copy one, open it, and edit the
network rules, node names, phenotype outputs, mutations, and analysis settings —
the file is heavily commented and is *the only file you need to edit*. Then run
the whole pipeline (simulation, plots, attractor summary, spreadsheet output) with:

```python
from dynavista import run_from_config

run_from_config("path/to/dynavista_config.py")
```

Accepted rule syntax is flexible — Boolean (`x1 | x2`, `x1 & x2`, `!x1`), the word
forms (`x1 OR x2`, `NOT x1`), GF(2) polynomial form from MATLAB/SMATA
(`x1*x2 + x1 + x2`), and constants (`0`, `1`, `TRUE`, `FALSE`) can be mixed freely.

### 2. Load a network from a file

If your network already lives in a standard format, `parse_network` auto-detects
it (`.bnet` BoolNet files, BooleanNet / pystablemotifs text, plain rules text, or
adjacency / truth-table CSV) and returns the rules and node names:

```python
from dynavista import parse_network, sdds_build, simulate
import numpy as np

rules, node_names = parse_network("my_network.bnet")
varF, nv, F = sdds_build(rules, node_names, p=2)

c = 0.9 * np.ones((2, len(node_names)))       # 90% update propensity
Y, My = simulate(F, varF, nv, p=2, c=c, nsteps=20, nins=1000, noise=0.01)
```

### 3. Build a network inline

Define the rules directly in Python when you want full control — this is what the
[Quick start](index.md#quick-start) does with the 6-node TLGL6 model.

---

## Computing attractors

dynavista's `attr_search` checks whether simulation endpoints match a set of
attractors *you already supply* (see `load_attractors_csv` / `attr_search`) — it
does not discover them from the rules. To **compute** attractors/fixed points
directly from a network's update rules, use
[`pystablemotifs`](https://github.com/jcrozum/pystablemotifs) (Rozum, Deritei,
Park, Gómez Tejeda Zañudo, Albert, *pystablemotifs*, *Bioinformatics*, 2021;
algorithm: Rozum et al., *Sci. Adv.* 7, eabf8124, 2021), which uses trap-space
percolation to compute exact attractors efficiently on real biological networks.

---

## Worked example notebooks

Each notebook is runnable end-to-end (`jupyter notebook`, or run headless with
`jupyter nbconvert --execute`).

### TLGL6 — T-LGL leukemia apoptosis model (6 nodes)

`examples/TLGL6/TLGL6_notebook.ipynb`

A full walkthrough on the smallest network: build, simulate, plot trajectories,
identify attractors, run a single-node knockout sweep, and visualize the pairwise
perturbation heatmap. The best place to start.

### TLGL6 — Markov validation (6 nodes)

`examples/TLGL6/markov_validation_TLGL6.ipynb`

Validates dynavista's exact Markov machinery against the MATLAB reference: the
transition matrix and stationary distribution match to machine precision, the
state ranking is identical, and any numbered state is decoded back to its node
vector (`dec2multistate` / `multistate2dec`).

### KLK — lung cancer signaling network (38 nodes)

`examples/KLK/KLK_spotcheck.ipynb`

Validates the Python port against MATLAB reference output on a mid-size network:
wildtype simulation, mutation sweeps (KRAS, LKB1, KEAP1), and stationary
distribution comparison on the KLK model.

### More example networks

Ready-to-run config files also ship for the larger validated models — PCC_small
(22 nodes), TLGL_large (60 nodes), and PCC_large (69 nodes) — under
`examples/<NETWORK>/dynavista_config_<NETWORK>.py`. Run any of them with
`run_from_config(...)` as in option 1 above.

---

## A note on controls

Throughout dynavista, "control" means **simulating node-fixing perturbations** —
knocking a node OFF or holding it ON (`fix_node`, `fix_nodes`, `delete_node`,
`delete_edge`, `apply_mutations`, and the sweep functions). This is a modeling
operation on the network itself.

It is *not* control **theory** (for example, feedback-vertex-set control that
computes a driver set to steer a network to a target state). Those methods are
outside the scope of the dynavista simulator and are not included here.
