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

NETWORK_NAME = "KLK Network"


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

RULES = [
    "1",                                                           # x1  KEAP1  (fixed ON in WT)
    "1",                                                           # x2  LKB1   (fixed ON in WT)
    "0",                                                           # x3  KRAS   (fixed OFF in WT)
    "x5*x12+x5+x12",                                              # x4  Methionine
    "x7+1",                                                        # x5  Lat1
    "x2",                                                          # x6  AMPK
    "x34+1",                                                       # x7  RXRa
    "x3",                                                          # x8  PI3K
    "x3",                                                          # x9  RAF
    "x1+1",                                                        # x10 NRF2
    "x12*x33+x12+x33",                                            # x11 CBS
    "x11*x17+x11+1",                                              # x12 Homocysteine
    "x2*x4+x2+x4",                                                # x13 SAM
    "x8",                                                          # x14 AKT
    "x9",                                                          # x15 MEK
    "x11",                                                         # x16 Cystathionine
    "x13",                                                         # x17 SAH
    "x38",                                                         # x18 JAK
    "x15",                                                         # x19 ERK
    "x10",                                                         # x20 GCL_Complex
    "x16*x20",                                                     # x21 Cysteine
    "x6*x14+x6+1",                                                # x22 mTOR
    "x18*x22*x34+x18*x22+x18*x34+x22*x34+x18+x22+x34",          # x23 STAT
    "x19",                                                         # x24 MYC
    "x21",                                                         # x25 g_Glu_Cys
    "x2*x15*x27+x2*x15+x2*x27+x15*x27+x2+x15+x27",              # x26 p38
    "x26*x28+1",                                                   # x27 p53
    "x14*x27*x32+x14*x27+x14*x32+x27*x32+x14+x27+x32",          # x28 MDM2
    "x19+1",                                                       # x29 TTP
    "x25",                                                         # x30 GSH
    "x30",                                                         # x31 GSSG
    "x19*x22+x19+x22",                                            # x32 HIF1a
    "x26*x31+1",                                                   # x33 OxyStress
    "x7*x13*x14*x38+x7*x13*x14+x13",                             # x34 PRC2
    "x22*x24*x27+x22*x24",                                        # x35 CC_Survival
    "x27*x33*x37+x27*x33+x33*x37+x27+x33",                       # x36 Cell_Death
    "x23*x29*x34*x38+x23*x29*x34+x29*x34*x38+x23*x38+x23+x38",  # x37 PDL1
    "x23*x24+x23",                                                 # x38 IFNg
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
    "KEAP1",          # x1
    "LKB1",           # x2
    "KRAS",           # x3
    "Methionine",     # x4
    "Lat1",           # x5
    "AMPK",           # x6
    "RXRa",           # x7
    "PI3K",           # x8
    "RAF",            # x9
    "NRF2",           # x10
    "CBS",            # x11
    "Homocysteine",   # x12
    "SAM",            # x13
    "AKT",            # x14
    "MEK",            # x15
    "Cystathionine",  # x16
    "SAH",            # x17
    "JAK",            # x18
    "ERK",            # x19
    "GCL_Complex",    # x20
    "Cysteine",       # x21
    "mTOR",           # x22
    "STAT",           # x23
    "MYC",            # x24
    "g_Glu_Cys",      # x25
    "p38",            # x26
    "p53",            # x27
    "MDM2",           # x28
    "TTP",            # x29
    "GSH",            # x30
    "GSSG",           # x31
    "HIF1a",          # x32
    "OxyStress",      # x33
    "PRC2",           # x34
    "CC_Survival",    # x35
    "Cell_Death",     # x36
    "PDL1",           # x37
    "IFNg",           # x38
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
    (4,  "Methionine"),
    (11, "CBS"),
    (13, "SAM"),
    (33, "OxyStress"),
    (34, "PRC2"),
    (35, "CC_Survival"),
    (36, "Cell_Death"),
    (37, "PDL1"),
    (38, "IFNg"),
]

# Nodes to exclude from sweep results as trivial hits (direct phenotype fixes)
PHENOTYPE_NODES_FILTER = [4, 11, 13, 33, 34, 35, 36, 37, 38]

# Which nodes to show in trajectory plots (1-indexed)
# Set to None to default to PHENOTYPE_NODES
PLOT_NODES = [33, 34, 35, 36, 37, 38]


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

MUTATION_MODE = 'manual'   # 'exhaustive', 'manual', or 'off'

MUTATION_CANDIDATES = [
    (3, 1),    # KRAS = ON  (gain-of-function)
    (2, 0),    # LKB1 = OFF (loss of function)
    (1, 0),    # KEAP1 = OFF (loss of function)
]

MUTATION_MANUAL = [
    {},                          # wildtype (no mutations)
    {3: 1},                      # KRAS GOF only
    {3: 1, 2: 0},               # KRAS + LKB1 double mutant
    {3: 1, 1: 0},               # KRAS + KEAP1 double mutant
    {3: 1, 2: 0, 1: 0},        # triple mutant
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
    (9,  0),   # RAFi  (RAF  = OFF)
    (15, 0),   # MEKi  (MEK  = OFF)
    (22, 0),   # mTORi (mTOR = OFF)
]

CONTROL_MANUAL = [
    {},           # no control (baseline)
    {15: 0},      # MEKi only
    {11: 0, 15: 0}, # CBSi + MEKi combo
]

CONTROL_ON_MUTATIONS = True   # True = apply controls on all mutation backgrounds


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

ATTRACTOR_CSV      = "attractors_KLK.csv"   # pre-computed WT attractors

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
SWEEP_NINS    = 500         # nins for sweep conditions (lower = faster)
SWEEP_NODES   = None        # None = screen all nodes
SWEEP_BACKGROUND = {}      # {} = wildtype sweep; e.g. {3: 1} for KRAS-ON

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
# This is the format produced by MATLAB SDDS_Build.
RULES_POLY = [
    "1",                                                           # x1  KEAP1
    "1",                                                           # x2  LKB1
    "0",                                                           # x3  KRAS
    "x5*x12+x5+x12",                                              # x4  Methionine
    "x7+1",                                                        # x5  Lat1
    "x2",                                                          # x6  AMPK
    "x34+1",                                                       # x7  RXRa
    "x3",                                                          # x8  PI3K
    "x3",                                                          # x9  RAF
    "x1+1",                                                        # x10 NRF2
    "x12*x33+x12+x33",                                            # x11 CBS
    "x11*x17+x11+1",                                              # x12 Homocysteine
    "x2*x4+x2+x4",                                                # x13 SAM
    "x8",                                                          # x14 AKT
    "x9",                                                          # x15 MEK
    "x11",                                                         # x16 Cystathionine
    "x13",                                                         # x17 SAH
    "x38",                                                         # x18 JAK
    "x15",                                                         # x19 ERK
    "x10",                                                         # x20 GCL_Complex
    "x16*x20",                                                     # x21 Cysteine
    "x6*x14+x6+1",                                                # x22 mTOR
    "x18*x22*x34+x18*x22+x18*x34+x22*x34+x18+x22+x34",          # x23 STAT
    "x19",                                                         # x24 MYC
    "x21",                                                         # x25 g_Glu_Cys
    "x2*x15*x27+x2*x15+x2*x27+x15*x27+x2+x15+x27",              # x26 p38
    "x26*x28+1",                                                   # x27 p53
    "x14*x27*x32+x14*x27+x14*x32+x27*x32+x14+x27+x32",          # x28 MDM2
    "x19+1",                                                       # x29 TTP
    "x25",                                                         # x30 GSH
    "x30",                                                         # x31 GSSG
    "x19*x22+x19+x22",                                            # x32 HIF1a
    "x26*x31+1",                                                   # x33 OxyStress
    "x7*x13*x14*x38+x7*x13*x14+x13",                             # x34 PRC2
    "x22*x24*x27+x22*x24",                                        # x35 CC_Survival
    "x27*x33*x37+x27*x33+x33*x37+x27+x33",                       # x36 Cell_Death
    "x23*x29*x34*x38+x23*x29*x34+x29*x34*x38+x23*x38+x23+x38",  # x37 PDL1
    "x23*x24+x23",                                                 # x38 IFNg
]

# ── pystablemotifs / symbol form (*= block) ───────────────────────────────────
# Uses !, &, | operators and the *= separator.
# Parsed via parse_rules_block() — see validation notebook Cell 3.
RULES_2 = '''
x3  *=  0
x2  *=  1
x1  *=  1
x4  *=  (x5 | x12)
x5  *=  !x7
x6  *=  x2
x7  *=  !x34
x8  *=  x3
x9  *=  x3
x10 *=  !x1
x11 *=  x12 | x33
x12 *=  (!x11) | x17
x13 *=  x2 | x4
x14 *=  x8
x15 *=  x9
x16 *=  x11
x17 *=  x13
x18 *=  x38
x19 *=  x15
x20 *=  x10
x21 *=  x16 & x20
x22 *=  (!x6) | x14
x23 *=  x18 | x22 | x34
x24 *=  x19
x25 *=  x21
x26 *=  x2 | x15 | x27
x27 *=  (!x26) | (!x28)
x28 *=  x14 | x27 | x32
x29 *=  (!x19)
x30 *=  x25
x31 *=  x30
x32 *=  x19 | x22
x33 *=  (!x26) | (!x31)
x34 *=  ((!x7) | (!x14) | x38) & (x13)
x35 *=  (x22 & x24) & (!x27)
x36 *=  x27 | (x33 & (!x37))
x37 *=  ((x23 | x38)) & ((!x29) | (!x34))
x38 *=  x23 & (!x24)
'''

# ── Mixed format (CSV Boolean Rules column) ───────────────────────────────────
# Uses a mix of | symbols and +1 polynomial NOT notation.
# This is the format from the KLK_rules_.csv file.
RULES_MIXED = [
    "x1| (x33+1)",                             # x1  KEAP1
    "x2",                                       # x2  LKB1
    "x3",                                       # x3  KRAS
    "(x5|x12)",                                 # x4  Methionine
    "x7+1",                                     # x5  Lat1
    "x2",                                       # x6  AMPK
    "x34+1",                                    # x7  RXRa
    "x3",                                       # x8  PI3K
    "x3",                                       # x9  RAF
    "x1+1",                                     # x10 NRF2
    "x12 | x33",                               # x11 CBS
    "(x11+1)|x17",                             # x12 Homocysteine
    "x2 | x4",                                 # x13 SAM
    "x8",                                       # x14 AKT
    "x9",                                       # x15 MEK
    "x11",                                      # x16 Cystathionine
    "x13",                                      # x17 SAH
    "x38",                                      # x18 JAK
    "x15",                                      # x19 ERK
    "x10",                                      # x20 GCL_Complex
    "x16 & x20",                               # x21 Cysteine
    "(x6+1) | x14",                            # x22 mTOR
    "x18 | x22 | x34",                         # x23 STAT
    "x19",                                      # x24 MYC
    "x21",                                      # x25 g_Glu_Cys
    "x2 |x15|x27",                             # x26 p38
    "(x26+1) | (x28+1)",                       # x27 p53
    "x14 | x27|x32",                           # x28 MDM2
    "(x19+1)",                                  # x29 TTP
    "x25 ",                                     # x30 GSH
    "x30",                                      # x31 GSSG
    "x19 | x22",                               # x32 HIF1a
    "(x26+1) | (x31+1)",                       # x33 OxyStress
    "((x7+1)|(x14+1)|x38) & x13",             # x34 PRC2
    "(x22 & x24) &( (x27+1))",                # x35 CC_Survival
    "x27 |(x33  & (x37+1))",                  # x36 Cell_Death
    "((x23 | x38)) & ((x29+1) |(x34+1))",    # x37 PDL1
    "x23 & (x24+1)",                           # x38 IFNg
]


#%% Running the code:
    
## run the following in your console (NOT HERE) 

# import dynavista
# print(dynavista.__version__)  # expect 0.X.0

# from dynavista.config import run_from_config
# results = run_from_config("dynavista_config_KLK.py")