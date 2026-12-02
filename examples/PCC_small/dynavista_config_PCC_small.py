"""
dynavista_config.py
================
THIS IS THE ONLY FILE YOU NEED TO EDIT.

Define your Boolean (or discrete) network, node name map, phenotype outputs, mutations,
controls, and analysis settings here. Then run ``examples/run_dynavista.py`` to
execute all models, or call ``run_from_config`` on this file directly.

Rule syntax accepted (any of these, mixed freely):
    x1 | x2        OR
    x1 & x2        AND
    !x1            NOT
    x1 OR x2       word form OR
    x1 AND x2      word form AND
    NOT x1         word form NOT
    x1*x2+x1+x2   GF(2) polynomial form (from MATLAB/SMATA)
    1 / 0          constant ON / OFF
    TRUE / FALSE   constant ON / OFF
"""


# %% Network
# =============================================================================
# NETWORK NAME
# Used for plot titles and output file naming.
# =============================================================================

NETWORK_NAME = "PCC Small Network"


# %% Rules
# =============================================================================
# BOOLEAN RULES
# One rule per node, in the same order as NODE_NAMES below.
# Use any of the rule syntaxes shown at the top of this file.
# =============================================================================

RULES = [
    "x1",  # f 1 TNFalpha
    "x2",  # f 2 Thiazolidinedione
    "x3",  # f 3 TGFb1
    "x4",  # f 4 INFgamma
    "x14+x15+x16+x6+x9+x14*x15+x14*x16+x6*x14+x9*x14+x15*x16+x6*x15+x9*x15+x6*x16+x9*x16+x6*x9+x14*x15*x16+x6*x14*x15+x9*x14*x15+x6*x14*x16+x9*x14*x16+x6*x9*x14+x6*x15*x16+x9*x15*x16+x6*x9*x15+x6*x9*x16+x6*x14*x15*x16+x9*x14*x15*x16+x6*x9*x14*x15+x6*x9*x14*x16+x6*x9*x15*x16+x6*x9*x14*x15*x16",  # f 5 RASs
    "x1+x7+x1*x7",  # f 6 NFkappaBs
    "x3+x5+x3*x8+x5*x8+x3*x5+x3*x5*x8",  # f 7 PIP3s
    "x5+x5*x7+x5*x8+x5*x7*x8",  # f 8 P53s
    "x3+x5+x3*x5",  # f 9 ERKs
    "x9+x8*x9",  # f10 Pros
    "x7*x9*x12",  # f11 Migs
    "x3*x6+x3*x9+x3*x6*x9+x2*x3*x4*x6+x2*x3*x4*x9+x2*x3*x4*x6*x9",  # f12 Acts
    "x13",  # f13 HER2p
    "x13+x14+x9+x13*x14+x9*x13+x9*x14+x9*x13*x14",  # f14 RASp
    "x13",  # f15 STATp
    "x13+x14+x13*x19+x14*x19+x13*x14+x13*x14*x19",  # f16 PIP3p
    "x19+x3+x15*x19+x3*x15+x3*x19+x3*x15*x19",  # f17 P21p
    "x14+x15+x16+x14*x19+x15*x19+x16*x19+x14*x15+x14*x16+x15*x16+x14*x15*x19+x14*x16*x19+x15*x16*x19+x14*x15*x16+x14*x15*x16*x19",  # f18 BCLXLp
    "1+x19+x16*x17+x16*x19",  # f19 P53p
    "1+x16+x18+x16*x18+x18*x19+x16*x18*x19",  # f20 CASPp
    "1+x16+x18+x20+x16*x18+x16*x20+x18*x20+x14*x16+x16*x18*x20",  # f21 Autp
    "x14*x16+x14*x16*x17",  # f22 Prop
]


# %% Map
# =============================================================================
# NODE NAME MAP
# Maps numbered node IDs to biological names.
# Used for plot labels and output tables — all computation uses x1, x2, ...
# Order must match RULES above: first name = x1, second = x2, etc.
# If you want raw numbered output, set NODE_NAMES = []
# =============================================================================

NODE_NAMES = [
    "TNFalpha",          # x1
    "Thiazolidinedione", # x2
    "TGFb1",             # x3
    "INFgamma",          # x4
    "RASs",              # x5
    "NFkappaBs",         # x6
    "PIP3s",             # x7
    "P53s",              # x8
    "ERKs",              # x9
    "Pros",              # x10
    "Migs",              # x11
    "Acts",              # x12
    "HER2p",             # x13
    "RASp",              # x14
    "STATp",             # x15
    "PIP3p",             # x16
    "P21p",              # x17
    "BCLXLp",            # x18
    "P53p",              # x19
    "CASPp",             # x20
    "Autp",              # x21
    "Prop",              # x22
]


# %% Phenotypes
# =============================================================================
# PHENOTYPE NODES
# The biological readouts you want to track and plot.
# Format: list of (node_id, display_label) tuples.
# node_id is the 1-indexed position in NODE_NAMES (x1=1, x2=2, ...).
#
# Note: P53s (x8) serves as the stellate apoptosis proxy in this model;
# the large PCC model has a dedicated Apos (x33) node not present here.
# CASPp (x20) serves as the pancreatic apoptosis proxy (Apop in large model).
#
# PHENOTYPE_NODES_FILTER: node IDs to exclude from sweep results as trivial
# (directly fixing a phenotype readout as a mutation is circular).
# =============================================================================

PHENOTYPE_NODES = [
    (8,  "P53s"),   # x8  — stellate apoptosis proxy (Apos in large model)
    (10, "Pros"),   # x10 — stellate proliferation
    (11, "Migs"),   # x11 — stellate migration
    (12, "Acts"),   # x12 — stellate activation
    (20, "CASPp"),  # x20 — pancreatic apoptosis proxy (Apop in large model)
    (21, "Autp"),   # x21 — pancreatic autophagy
    (22, "Prop"),   # x22 — pancreatic proliferation
]

# Nodes to exclude from sweep results as trivial hits (direct phenotype fixes)
PHENOTYPE_NODES_FILTER = [8, 10, 11, 12, 20, 21, 22]

# Which nodes to show in trajectory plots (1-indexed)
PLOT_NODES = [8, 10, 11, 12, 20, 21, 22]


# %% Simulation
# =============================================================================
# SIMULATION PARAMETERS
# =============================================================================

P           = 2       # number of states (2 = Boolean)
NINS        = 3000    # number of random initializations
NSTEPS      = 20      # number of SDDS time steps
NOISE       = 0.01    # global noise probability per step (0.0 = clean)
PROPENSITY  = 0.9     # update probability for all nodes (c value)
N_JOBS      = 1       # parallel workers (-1 = use all CPU cores)
SEED        = None    # set an integer for reproducible results (e.g. 42)


# %% Mutations
# =============================================================================
# MUTATION BLOCK
#
# MUTATION_MODE options:
#   'exhaustive' — auto-generates ALL combinations of MUTATION_CANDIDATES
#                  plus wildtype.
#   'manual'     — runs only the exact backgrounds listed in MUTATION_MANUAL.
#   'off'        — run wildtype only (no mutations).
# =============================================================================

MUTATION_MODE = 'off'   # 'exhaustive', 'manual', or 'off'

MUTATION_CANDIDATES = []

MUTATION_MANUAL = [
    {},   # wildtype (no mutations)
]


# %% Controls
# =============================================================================
# CONTROL BLOCK
# =============================================================================

CONTROL_MODE = 'off'   # 'exhaustive', 'manual', or 'off'

CONTROL_CANDIDATES = []

CONTROL_MANUAL = [
    {},   # no control (baseline)
]

CONTROL_ON_MUTATIONS = False


# %% Attractors
# =============================================================================
# ATTRACTOR SEARCH (AttrSearch)
# dynavista checks whether simulation trajectories terminate in a set of
# attractors that you *supply* — it does not compute attractors from the rules.
#
# ATTRACTOR_CSV: path to a pre-computed attractor CSV file for AttrSearch.
#   Set to None to skip AttrSearch.
#   CSV format: columns = attractors, rows = nodes, -1 = oscillating node.
#
# To *compute* attractors/fixed points directly from a network's rules, use
# pystablemotifs (Rozum et al., Bioinformatics 2021) — see the Attractor
# Search section of the README.
# =============================================================================

ATTRACTOR_CSV      = "attractors_PCC_small.csv"   # pre-computed WT attractors




# %% Stationary Distribution
# =============================================================================
# STATIONARY DISTRIBUTION (scalable, sampling-based)
#
# IF network is large, Estimates the long-run probability of each network state 
# using randomtrajectory sampling + Google-damped power iteration. Works for 
# any network size — does not enumerate 2^n states.
#
# RUN_STATIONARY: set to True to compute the stationary distribution.
# SD_N_SAMPLES:   number of random trajectories (more = better estimates
#                 for rare attractors; 10000 is a good default).
# SD_NSTEPS:      deterministic steps per trajectory. Should be long enough
#                 for transients to decay — rule of thumb: 5-10x network size.
# SD_G:           Google damping factor (0.85 recommended). Higher = truer to
#                 dynamics; lower = more uniform sampling of rare states.
# SD_TOP_K:       number of top attractors/fixed points to report.
# =============================================================================

RUN_STATIONARY      = True    # True to run stationary distribution analysis
SD_EXACT_MAX_STATES = 2**16   # use exact method when p**n <= this; else sampled
SD_N_SAMPLES        = 10000   # (sampled only) random trajectories
SD_NSTEPS           = 30      # (sampled only) deterministic steps per trajectory
SD_G                = 0.9     # Google damping factor (both methods)
SD_TOP_K            = 10      # top-k states to report



# %% Sweep
# =============================================================================
# MUTATION SWEEP (phenotype perturbation screen)
# =============================================================================

RUN_SWEEP     = True       # True to run single-node sweep
SWEEP_VALUES  = [0, 1]     # values to test (0 = KO, 1 = overexpression)
SWEEP_NINS    = 500        # nins for sweep conditions (lower = faster)
SWEEP_NODES   = None       # None = screen all nodes
SWEEP_BACKGROUND = {}

# %% Plotting
# =============================================================================
# PLOT CONFIGURATION (optional)
# =============================================================================

PLOT_CONFIG = None  # active default — uses dynavista built-in style


# %% Output
# =============================================================================
# OUTPUT SETTINGS
# =============================================================================

OUTPUT_DIR     = "dynavista_output"   # folder for saved figures and results
SAVE_FIGURES   = True              # save PNG figures to OUTPUT_DIR
SHOW_FIGURES   = True              # display figures inline (set False for batch)
RESULTS_FILE   = "results.pkl"     # save full results dict to this file
                                   # set to None to skip saving

#%% Running the code:
    
## run the following in your console (NOT HERE) 

# import dynavista
# print(dynavista.__version__)  # expect 0.X.0

# from dynavista.config import run_from_config
# results = run_from_config("dynavista_config_PCC_small.py")