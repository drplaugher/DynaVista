# DynaVista

**DynaVista** is a Python package for stochastic Boolean (or multi-state) network simulation using the
SDDS (Stochastic Discrete Dynamical Systems) framework, ported from the MATLAB
SMATA pipeline for reproducible, pip-installable biological network analysis.

## Installation

```bash
pip install DynaVista
```

## Quick start

```python
import numpy as np
from dynavista import sdds_build, simulate, plot_simulation, plot_stationary_distribution
from dynavista import multistate_A, google_matrix, stationary_distribution

# Load the TLGL6 leukemia apoptosis network (6 nodes)
node_names = ["S1P", "FLIP", "FAS", "Ceramide", "DISC", "Apoptosis"]
rules = [
    "!(Ceramide | Apoptosis)",      # S1P
    "!(DISC | Apoptosis)",           # FLIP
    "!(S1P | Apoptosis)",            # FAS
    "FAS & !(S1P | Apoptosis)",      # Ceramide
    "(Ceramide | (FAS & !FLIP)) & !Apoptosis",  # DISC
    "DISC | Apoptosis",              # Apoptosis
]

# Build SDDS structures
varF, nv, F = sdds_build(rules, node_names, p=2)

# Propensity matrix: nodes update 90% of the time when a change is warranted
c = 0.9 * np.ones((2, len(node_names)))

# Simulate 1 000 trajectories, 20 time steps, 1% global noise
Y, My = simulate(F, varF, nv, p=2, c=c, nsteps=20, nins=1000, noise=0.01)

# Trajectory plot
plot_simulation(Y, node_names)

# Exact stationary distribution (TLGL6 is small: 2^6 = 64 states)
A  = multistate_A(F, varF, nv, c, p=2)
G  = google_matrix(A, g=0.9)
pi = stationary_distribution(G)

plot_stationary_distribution(pi, n=len(node_names), p=2, top_k=5,
                             node_names=node_names,
                             title="TLGL6 stationary distribution")
```

## Customising figures

```python
from dynavista import PlotConfig

cfg = PlotConfig(
    palette="coolwarm",   # any matplotlib colormap, or a list of hex colours
    fontsize=14,
    dpi=300,
    save_path="tlgl6_trajectory.pdf",
    save_format="pdf",
)

plot_simulation(Y, node_names, plot_cfg=cfg)
```

## Next steps

See the [Tutorials](tutorials.md) page for worked examples on the KLK lung
cancer network and the TLGL6 leukemia model, or the [API reference](api.md)
for a full list of exported functions.
