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

NETWORK_NAME = "PCC Large Network"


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
    "x22*x45*x50+x22*x45+x22*x50+x22+x45*x50+x45+x50",      # f1  VEGF
    "x55",                                                      # f2  EGF
    "x29*x53+x29+x53",                                         # f3  bFGF
    "x4",                                                       # f4  TNFalpha
    "x19*x44+x19+x44",                                         # f5  PDGFBB
    "x6",                                                       # f6  Thiazolidinedione
    "x19*x44+x19+x44",                                         # f7  TGFb1
    "x8",                                                       # f8  INFgamma
    "x1",                                                       # f9  VEGFRs
    "x2",                                                       # f10 EGFRs
    "x3",                                                       # f11 FGFRs
    "x4",                                                       # f12 TNFRs
    "x5",                                                       # f13 PDGFBBRs
    "x6",                                                       # f14 PPARgammas
    "x7",                                                       # f15 TGFRs
    "x8",                                                       # f16 IFNGRs
    "x9*x10*x11+x9*x10+x9*x11+x9+x10*x11+x10+x11",           # f17 RASs
    "x13*x17+x13+x17",                                         # f18 PI3Ks
    "x15",                                                      # f19 SMADs
    "x16",                                                      # f20 STATs
    "x17",                                                      # f21 RAFs
    "x12*x28+x12+x28",                                         # f22 NFkappaBs
    "x24*x26+x24+x26",                                         # f23 P38s
    "x21",                                                      # f24 MEKs
    "x18*x27+x18",                                             # f25 PIP3s
    "x23*x32+x23",                                             # f26 P53s
    "x26",                                                      # f27 PTENs
    "x25",                                                      # f28 AKTs
    "x13*x24+x13+x24",                                         # f29 ERKs
    "x29",                                                      # f30 AP1s
    "x26",                                                      # f31 P21s
    "x26*x28+x26+x28",                                         # f32 MDM2s
    "x26",                                                      # f33 Apos
    "x30*x31+x30",                                             # f34 Pros
    "x28*x30*x36",                                             # f35 Migs
    "x14*x19*x20*x22*x30+x14*x19*x20*x22+x14*x19*x20*x30+x19*x22*x30+x19*x22+x19*x30",  # f36 Acts
    "x2*x40+x2+x40",                                           # f37 EGFRp
    "x3",                                                       # f38 FGFRp
    "x7",                                                       # f39 TGFRp
    "x40",                                                      # f40 HER2p
    "x40",                                                      # f41 JAK1p
    "x37*x43+x37+x43",                                         # f42 PI3Kp
    "x37*x38+x37+x38",                                         # f43 RASp
    "x39",                                                      # f44 SMADp
    "x41",                                                      # f45 STATp
    "x42*x52+x42",                                             # f46 PIP3p
    "x43",                                                      # f47 RAFp
    "x44*x45*x64+x44*x45+x44*x64+x44+x45*x64+x64",           # f48 P21p
    "x47",                                                      # f49 MEKp
    "x51",                                                      # f50 NFkappaBp
    "x46",                                                      # f51 AKTp
    "x64",                                                      # f52 PTENp
    "x49",                                                      # f53 ERKp
    "x57+1",                                                    # f54 E2Fp
    "x53*x59+x53+x59",                                         # f55 cJUNp
    "x48*x50+x50",                                             # f56 CyclinDp
    "x56+1",                                                    # f57 RBp
    "x45*x50*x51*x59*x64+x45*x50*x51*x59+x45*x50*x51*x64+x45*x50*x51+x45*x50*x59*x64+x45*x50*x59+x45*x50*x64+x45*x50+x45*x51*x59*x64+x45*x51*x59+x45*x51*x64+x45*x51+x45*x59*x64+x45*x59+x45*x64+x45+x50*x51*x59*x64+x50*x51*x59+x50*x51*x64+x50*x51+x50*x59*x64+x50*x59+x50*x64+x50+x51*x59*x64+x51*x59+x51*x64+x51+x59*x64+x59",  # f58 BCLXLp
    "x49",                                                      # f59 JNKp
    "x51*x55+x51",                                             # f60 mTORp
    "x58+1",                                                    # f61 BAXp
    "x58*x66+x58+x66+1",                                       # f62 Beclin1p
    "x51*x54*x64+x51*x54+x51*x64+x51+x54*x64+x64",           # f63 MDM2p
    "x63+1",                                                    # f64 P53p
    "x48*x54+x54",                                             # f65 CyclinEp
    "x50*x61*x62*x64+x50*x61*x62+x50*x61*x64+x50*x61+x50*x62*x64+x50*x62+x50*x64+x61*x62*x64+x61*x62+x61*x64+x61+x62*x64+x62+x64",  # f66 CASPp
    "x50*x60*x62+x50*x60+x50*x62+x50+x60*x62+x62",           # f67 Autp
    "x66",                                                      # f68 Apop
    "x55*x59*x65+x55*x65+x59*x65",                            # f69 Prop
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
    "VEGF",              # x1
    "EGF",               # x2
    "bFGF",              # x3
    "TNFalpha",          # x4
    "PDGFBB",            # x5
    "Thiazolidinedione", # x6
    "TGFb1",             # x7
    "INFgamma",          # x8
    "VEGFRs",            # x9
    "EGFRs",             # x10
    "FGFRs",             # x11
    "TNFRs",             # x12
    "PDGFBBRs",          # x13
    "PPARgammas",        # x14
    "TGFRs",             # x15
    "IFNGRs",            # x16
    "RASs",              # x17
    "PI3Ks",             # x18
    "SMADs",             # x19
    "STATs",             # x20
    "RAFs",              # x21
    "NFkappaBs",         # x22
    "P38s",              # x23
    "MEKs",              # x24
    "PIP3s",             # x25
    "P53s",              # x26
    "PTENs",             # x27
    "AKTs",              # x28
    "ERKs",              # x29
    "AP1s",              # x30
    "P21s",              # x31
    "MDM2s",             # x32
    "Apos",              # x33
    "Pros",              # x34
    "Migs",              # x35
    "Acts",              # x36
    "EGFRp",             # x37
    "FGFRp",             # x38
    "TGFRp",             # x39
    "HER2p",             # x40
    "JAK1p",             # x41
    "PI3Kp",             # x42
    "RASp",              # x43
    "SMADp",             # x44
    "STATp",             # x45
    "PIP3p",             # x46
    "RAFp",              # x47
    "P21p",              # x48
    "MEKp",              # x49
    "NFkappaBp",         # x50
    "AKTp",              # x51
    "PTENp",             # x52
    "ERKp",              # x53
    "E2Fp",              # x54
    "cJUNp",             # x55
    "CyclinDp",          # x56
    "RBp",               # x57
    "BCLXLp",            # x58
    "JNKp",              # x59
    "mTORp",             # x60
    "BAXp",              # x61
    "Beclin1p",          # x62
    "MDM2p",             # x63
    "P53p",              # x64
    "CyclinEp",          # x65
    "CASPp",             # x66
    "Autp",              # x67
    "Apop",              # x68
    "Prop",              # x69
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
    (33, "Apos"),   # x33 — Stellate apoptosis
    (34, "Pros"),   # x34 — Stellate proliferation
    (35, "Migs"),   # x35 — Stellate migration
    (36, "Acts"),   # x36 — Stellate activation
    (67, "Autp"),   # x67 — Pancreatic autophagy
    (68, "Apop"),   # x68 — Pancreatic apoptosis
    (69, "Prop"),   # x69 — Pancreatic proliferation
]

# Nodes to exclude from sweep results as trivial hits (direct phenotype fixes)
PHENOTYPE_NODES_FILTER = [33, 34, 35, 36, 67, 68, 69]

# Which nodes to show in trajectory plots (1-indexed)
# Set to None to default to PHENOTYPE_NODES
PLOT_NODES = [33, 34, 35, 36, 67, 68, 69]


# %% Simulation
# =============================================================================
# SIMULATION PARAMETERS
# =============================================================================

P           = 2       # number of states (2 = Boolean)
NINS        = 3000    # number of random initializations
NSTEPS      = 100      # number of SDDS time steps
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

MUTATION_CANDIDATES = []

MUTATION_MANUAL = [
    {},   # wildtype (no mutations)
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

CONTROL_MODE = 'off'   # 'exhaustive', 'manual', or 'off'

CONTROL_CANDIDATES = []

CONTROL_MANUAL = [
    {},   # no control (baseline)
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

ATTRACTOR_CSV      = "attractors_PCC_large.csv"   # pre-computed WT attractors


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
#
# SWEEP_BACKGROUND: run the sweep on top of a fixed mutant background instead
#   of wildtype. Dict of {node_id: value} (1-indexed, same format as a
#   MUTATION_MANUAL entry). The background nodes are held fixed in every run,
#   every other node is perturbed one at a time, and all deltas are measured
#   against the unperturbed *background* baseline (not true wildtype). This
#   isolates modifiers/dependencies specific to the mutant context. Background
#   nodes are automatically excluded from the swept set. Outputs are named by
#   the background, e.g. sweep_delta_KRAS_ON.csv.
#     {}            -> wildtype sweep (default; unchanged behavior)
#     {43: 1}       -> KRAS-ON background (if node 12 is KRAS)
#     {43: 1, 64: 0} -> KRAS-ON + TP53-OFF background
# =============================================================================

RUN_SWEEP        = True    # True to run single-node sweep
SWEEP_VALUES     = [0, 1]  # values to test (0 = KO, 1 = overexpression)
SWEEP_NINS       = 500     # nins for sweep conditions (lower = faster)
SWEEP_NODES      = None    # None = screen all nodes
SWEEP_BACKGROUND = {}      # {} = wildtype sweep; e.g. {43: 1} for KRAS-ON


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

#%% Running the code:
    
## run the following in your console (NOT HERE) 

# import dynavista
# print(dynavista.__version__)  # expect 0.X.0

# from dynavista.config import run_from_config
# results = run_from_config("dynavista_config_PCC_large.py")
