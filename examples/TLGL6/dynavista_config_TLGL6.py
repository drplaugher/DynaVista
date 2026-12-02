"""
dynavista_config.py
================
THIS IS THE ONLY FILE YOU NEED TO EDIT.

Define your Boolean(or discrete) network, node name map, phenotype outputs, mutations,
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

NETWORK_NAME = "TLGL6 Network"


# %% Rules
# =============================================================================
# BOOLEAN RULES
# One rule per node, in the same order as NODE_NAMES below.
# Use any of the rule syntaxes shown at the top of this file.
#
# To fix a node as a constant (mutation or input signal), write:
#   "1"   (always ON)
#   "0"   (always OFF)
#
# Mutations defined in the MUTATION BLOCK below will override these
# rules automatically — you do not need to edit the rules for mutations.
# =============================================================================

# f1 = (x4+1) & (x6+1)       -> S1P
# f2 = (x5+1) & (x6+1)       -> FLIP
# f3 = (x1+1) & (x6+1)       -> FAS
# f4 = x3 & (x1+1) & (x6+1)  -> Ceramide
# f5 = (x4 | (x3&(x2+1))) & (x6+1)  -> DISC
# f6 = x5 | x6                -> Apoptosis

RULES = [
    "x4*x6+x4+x6+1",                          # x1  S1P
    "x5*x6+x5+x6+1",                          # x2  FLIP
    "x1*x6+x1+x6+1",                          # x3  FAS
    "x1*x3*x6+x1*x3+x3*x6+x3",               # x4  Ceramide
    "x2*x3*x4*x6+x2*x3*x4+x2*x3*x6+x3*x4*x6+x2*x3+x3*x4+x3*x6+x4*x6+x3+x4",  # x5  DISC
    "x5*x6+x5+x6",                             # x6  Apoptosis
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
    "S1P",        # x1
    "FLIP",       # x2
    "FAS",        # x3
    "Ceramide",   # x4
    "DISC",       # x5
    "Apoptosis",  # x6
]


# %% Phenotypes
# =============================================================================
# PHENOTYPE NODES
# The biological readouts you want to track and plot.
# Format: list of (node_id, display_label) tuples.
# node_id is the 1-indexed position in NODE_NAMES (x1=1, x2=2, ...).
#
# PHENOTYPE_NODES_FILTER: node IDs to exclude from sweep results as trivial
# (directly fixing a phenotype readout as a mutation is circular).
# =============================================================================

PHENOTYPE_NODES = [
    (4, "Ceramide"),
    (5, "DISC"),
    (6, "Apoptosis"),
]

# Nodes to exclude from sweep results as trivial hits (direct phenotype fixes)
PHENOTYPE_NODES_FILTER = [4, 5, 6]

# Which nodes to show in trajectory plots (1-indexed)
# Set to None to default to PHENOTYPE_NODES
PLOT_NODES = [1, 2, 3, 4, 5, 6]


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
#                  plus wildtype. For 4 candidates = 16 combos + WT = 17 runs.
#   'manual'     — runs only the exact backgrounds listed in MUTATION_MANUAL.
#                  Include {} in that list to include wildtype.
#   'off'        — run wildtype only (no mutations).
#
# MUTATION_CANDIDATES (exhaustive mode):
#   List of (node_id, value) tuples. node_id is 1-indexed.
#   These are the mutations to combinatorially vary.
#   Each combination will be simulated as a separate condition.
#
# MUTATION_MANUAL (manual mode):
#   List of dicts. Each dict is one complete mutation background.
#   Keys are node IDs (1-indexed integers), values are 0 or 1.
# =============================================================================

MUTATION_MODE = 'off'   # 'exhaustive', 'manual', or 'off'

MUTATION_CANDIDATES = [
    (1, 1),    # S1P = ON  (survival signal active)
    (3, 1),    # FAS = ON  (death receptor active)
    (2, 0),    # FLIP = OFF (loss of anti-apoptotic brake)
]

MUTATION_MANUAL = [
    {},                   # wildtype (no mutations)
    {1: 1},               # S1P GOF only
    {3: 1},               # FAS GOF only
    {1: 1, 3: 1},         # S1P + FAS double
    {2: 0, 3: 1},         # FLIP LOF + FAS GOF
]


# %% Controls
# =============================================================================
# CONTROL BLOCK
# Therapeutic interventions (node knockdowns/activations) applied on top
# of each mutation background. Tested separately from mutations.
#
# CONTROL_MODE options:
#   'exhaustive' — all combinations of CONTROL_CANDIDATES + no-control baseline
#   'manual'     — only the exact control sets in CONTROL_MANUAL
#   'off'        — no controls (default)
#
# CONTROL_CANDIDATES (exhaustive mode):
#   List of (node_id, value) tuples. Same format as MUTATION_CANDIDATES.
#
# CONTROL_MANUAL (manual mode):
#   List of dicts. {} = no control (baseline).
#
# CONTROL_ON_MUTATIONS: if True, apply controls on top of EVERY mutation
#   background. If False, apply controls on wildtype only.
# =============================================================================

CONTROL_MODE = 'manual'   # 'exhaustive', 'manual', or 'off'

CONTROL_CANDIDATES = [
    (4, 0),   # Ceramide inhibition (Ceramide = OFF)
    (5, 0),   # DISC inhibition     (DISC     = OFF)
    (1, 1),   # S1P activation      (S1P      = ON)
]

CONTROL_MANUAL = [
    {},           # no control (baseline)
    {1: 0},       # S1P inhibition only
    {2: 0, 3: 1}, # FLIP + FAS 
]

CONTROL_ON_MUTATIONS = False   # True = apply controls on all mutation backgrounds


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

ATTRACTOR_CSV      = "attractors_TLGL6.csv"   # pre-computed WT attractors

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
#
# Tests every node at fixed values (knockout=0, overexpression=1) and
# compares phenotype endpoint frequencies to wildtype. This is a
# simulation-based screen — results reflect SDDS stochastic dynamics,
# not attractor probabilities. See STATIONARY DISTRIBUTION above for
# attractor/fixed-point analysis.
#
# RUN_SWEEP: set to True to run the sweep after simulation.
# SWEEP_VALUES: which values to test each node at (default [0, 1] = KO + OE)
# SWEEP_NINS: initializations per condition (can be lower than NINS for speed)
# SWEEP_NODES: list of 1-indexed node IDs to include. None = all nodes.
# =============================================================================

RUN_SWEEP     = True       # True to run single-node sweep
SWEEP_VALUES  = [0, 1]     # values to test (0 = KO, 1 = overexpression)
SWEEP_NINS    = 500        # nins for sweep conditions (lower = faster)
SWEEP_NODES   = None       # None = screen all nodes
SWEEP_BACKGROUND = {}      # {} = wildtype sweep; e.g. {3: 1} for XXX-ON

# %% Plotting
# =============================================================================
# PLOT CONFIGURATION (optional)
# Controls figure style for all plots produced by this run.
# Uncomment and edit any field. None = use dynavista defaults.
#
# from dynavista import PlotConfig
# PLOT_CONFIG = PlotConfig(
#     figsize     = (12, 7),
#     dpi         = 300,
#     palette     = "tab10",    # or a list: ["#E24B4A", "#1D9E75", ...]
#     fontsize    = 14,
#     linewidth   = 2.0,
#     save_format = "pdf",      # "png", "pdf", or "svg"
# )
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


# %% Rule Format Validation
# =============================================================================
# OPTIONAL: ALTERNATIVE RULE FORMATS
# All formats below are accepted by sdds_build() and produce identical results.
# Uncomment any block to use it instead of RULES above.
# Use this section to verify that your preferred syntax works correctly.
# =============================================================================

# ── Polynomial form (MATLAB/SMATA style) ─────────────────────────────────────
# Identical to RULES above. All arithmetic is GF(2) (mod 2).
RULES_POLY = [
    "x4*x6+x4+x6+1",                          # x1  S1P
    "x5*x6+x5+x6+1",                          # x2  FLIP
    "x1*x6+x1+x6+1",                          # x3  FAS
    "x1*x3*x6+x1*x3+x3*x6+x3",               # x4  Ceramide
    "x2*x3*x4*x6+x2*x3*x4+x2*x3*x6+x3*x4*x6+x2*x3+x3*x4+x3*x6+x4*x6+x3+x4",  # x5  DISC
    "x5*x6+x5+x6",                             # x6  Apoptosis
]

# ── Boolean symbol form ───────────────────────────────────────────────────────
# Uses !, &, | operators and the *= separator.
RULES_2 = '''
x1  *=  (!x4) & (!x6)
x2  *=  (!x5) & (!x6)
x3  *=  (!x1) & (!x6)
x4  *=  x3 & (!x1) & (!x6)
x5  *=  (x4 | (x3 & (!x2))) & (!x6)
x6  *=  x5 | x6
'''

# ── Mixed format ──────────────────────────────────────────────────────────────
# Uses a mix of | symbols and +1 polynomial NOT notation.
RULES_MIXED = [
    "(x4+1) & (x6+1)",                                  # x1  S1P
    "(x5+1) & (x6+1)",                                  # x2  FLIP
    "(x1+1) & (x6+1)",                                  # x3  FAS
    "x3 & (x1+1) & (x6+1)",                             # x4  Ceramide
    "(x4 | (x3 & (x2+1))) & (x6+1)",                    # x5  DISC
    "x5 | x6",                                           # x6  Apoptosis
]


#%% Running the code:
    
## run the following in your console (NOT HERE) 

# import dynavista
# print(dynavista.__version__)  # expect 0.X.0

# from dynavista.config import run_from_config
# results = run_from_config("dynavista_config_TLGL6.py")