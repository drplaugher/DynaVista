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

NETWORK_NAME = "TLGL Large Network"


# %% Rules
# =============================================================================
# BOOLEAN RULES
# One rule per node, in the same order as NODE_NAMES below.
# =============================================================================

RULES = [
    "x2",  # f1 CTLA4
    "x57+x1*x57",  # f2 TCR
    "x54+x55+x54*x55",  # f3 PDGFR
    "x2+x20+x2*x20",  # f4 FYN
    "x4",  # f5 Cytoskeleton_signaling
    "x2+x20+x59+x2*x7+x7*x20+x2*x20+x2*x59+x20*x59+x2*x7*x20+x2*x7*x59+x7*x20*x59+x2*x20*x59+x2*x7*x20*x59",  # f6 LCK
    "x6+x4*x6",  # f7 ZAP70
    "x20+x7+x7*x20",  # f8 GRB2
    "x3+x8+x3*x8",  # f9 PLCG1
    "x8+x9+x8*x11+x9*x11+x8*x9+x8*x9*x11",  # f10 RAS
    "x10+x10*x18+x10*x56+x3*x11+x10*x18*x56+x3*x11*x18+x3*x11*x56+x3*x10*x11+x3*x11*x18*x56+x3*x10*x11*x18+x3*x10*x11*x56+x3*x10*x11*x18*x56",  # f11 GAP
    "x10",  # f12 MEK
    "x12*x14",  # f13 ERK
    "x10+x3+x3*x10",  # f14 PI3K
    "x14+x34+x14*x34+x36*x44*x47+x14*x36*x44*x47+x34*x36*x44*x47+x14*x34*x36*x44*x47",  # f15 NFKB
    "x14",  # f16 NFAT
    "x15",  # f17 RANTES
    "x15+x16+x25+x15*x28+x16*x28+x25*x28+x15*x16+x15*x25+x16*x25+x15*x16*x28+x15*x25*x28+x16*x25*x28+x15*x16*x25+x15*x16*x25*x28",  # f18 IL2
    "x13*x28",  # f19 IL2RBT
    "x18*x19+x19*x56+x18*x19*x56",  # f20 IL2RB
    "x15*x18+x18*x25+x15*x18*x25",  # f21 IL2RAT
    "x18*x21+x18*x21*x22",  # f22 IL2RA
    "x17+x20+x22+x31+x17*x24+x17*x59+x20*x24+x20*x59+x22*x24+x22*x59+x24*x31+x31*x59+x17*x20+x17*x22+x17*x31+x20*x22+x20*x31+x22*x31+x17*x24*x59+x20*x24*x59+x22*x24*x59+x24*x31*x59+x17*x20*x24+x17*x20*x59+x17*x22*x24+x17*x22*x59+x17*x24*x31+x17*x31*x59+x20*x22*x24+x20*x22*x59+x20*x24*x31+x20*x31*x59+x22*x24*x31+x22*x31*x59+x17*x20*x22+x17*x20*x31+x17*x22*x31+x20*x22*x31+x17*x20*x24*x59+x17*x22*x24*x59+x17*x24*x31*x59+x20*x22*x24*x59+x20*x24*x31*x59+x22*x24*x31*x59+x17*x20*x22*x24+x17*x20*x22*x59+x17*x20*x24*x31+x17*x20*x31*x59+x17*x22*x24*x31+x17*x22*x31*x59+x20*x22*x24*x31+x20*x22*x31*x59+x17*x20*x22*x31+x17*x20*x22*x24*x59+x17*x20*x24*x31*x59+x17*x22*x24*x31*x59+x20*x22*x24*x31*x59+x17*x20*x22*x24*x31+x17*x20*x22*x31*x59+x17*x20*x22*x24*x31*x59",  # f23 JAK
    "x23+x18*x23+x23*x56+x18*x23*x56",  # f24 SOCS
    "x23",  # f25 STAT3
    "x25",  # f26 P27
    "x25+x25*x26",  # f27 Proliferation
    "x23+x28+x23*x28",  # f28 TBET
    "x13*x31",  # f29 CREB
    "x16+x25+x28+x16*x25+x16*x28+x25*x28+x16*x25*x28",  # f30 IFNGT
    "x18*x30+x30*x56+x30*x57+x18*x30*x32+x18*x30*x52+x30*x32*x56+x30*x32*x57+x30*x52*x56+x30*x52*x57+x18*x30*x56+x18*x30*x57+x30*x56*x57+x18*x30*x32*x52+x30*x32*x52*x56+x30*x32*x52*x57+x18*x30*x32*x56+x18*x30*x32*x57+x18*x30*x52*x56+x18*x30*x52*x57+x30*x32*x56*x57+x30*x52*x56*x57+x18*x30*x56*x57+x18*x30*x32*x52*x56+x18*x30*x32*x52*x57+x30*x32*x52*x56*x57+x18*x30*x32*x56*x57+x18*x30*x52*x56*x57+x18*x30*x32*x52*x56*x57",  # f31 IFNG
    "x31+x32+x31*x58+x32*x58+x31*x32+x31*x32*x58",  # f32 P2
    "x28+x29*x31+x28*x29*x31",  # f33 GZMB
    "x60+x14*x35+x14*x35*x60",  # f34 TPL2
    "x15",  # f35 TNF
    "x35+x35*x45+x35*x47+x35*x45*x47",  # f36 TRADD
    "x13+x15+x16+x25+x13*x15+x13*x16+x13*x25+x15*x16+x15*x25+x16*x25+x13*x15*x16+x13*x15*x25+x13*x16*x25+x15*x16*x25+x13*x15*x16*x25",  # f37 FasL
    "x15",  # f38 FasT
    "x37*x38+x37*x38*x40",  # f39 Fas
    "x38*x54",  # f40 sFas
    "x39+x39*x54",  # f41 Ceramide
    "x38*x39+x38*x41+x38*x39*x44+x38*x39*x41+x18*x38*x39*x44+x38*x39*x41*x44+x18*x38*x39*x41*x44",  # f42 DISC
    "x42+x33*x46+x36*x46+x33*x46*x47+x36*x46*x47+x33*x36*x46+x33*x42*x46+x36*x42*x46+x33*x36*x46*x47+x33*x42*x46*x47+x36*x42*x46*x47+x33*x36*x42*x46+x33*x36*x42*x46*x47",  # f43 Caspase
    "x15+x15*x42+x29*x31+x29*x31*x42+x15*x29*x31+x15*x29*x31*x42",  # f44 FLIP
    "x15",  # f45 A20
    "x33+x43+x33*x48+x33*x49+x43*x48+x43*x49+x33*x43+x33*x48*x49+x43*x48*x49+x33*x43*x48+x33*x43*x49+x33*x43*x48*x49",  # f46 BID
    "x15+x15*x46",  # f47 IAP
    "x15+x25+x15*x33+x15*x42+x15*x46+x25*x33+x25*x42+x25*x46+x15*x25+x15*x33*x42+x15*x33*x46+x15*x42*x46+x25*x33*x42+x25*x33*x46+x25*x42*x46+x15*x25*x33+x15*x25*x42+x15*x25*x46+x15*x33*x42*x46+x25*x33*x42*x46+x15*x25*x33*x42+x15*x25*x33*x46+x15*x25*x42*x46+x15*x25*x33*x42*x46",  # f48 BclxL
    "x14*x15*x20*x25+x14*x15*x20*x25*x42",  # f49 MCL1
    "x43",  # f50 Apoptosis
    "x54",  # f51 GPCR
    "x51",  # f52 SMAD
    "x3",  # f53 SPHK1
    "x53+x41*x53",  # f54 S1P
    "0",  # f55 PDGF
    "1",  # f56 IL15
    "1",  # f57 Stimuli
    "0",  # f58 Stimuli2
    "0",  # f59 CD45
    "0",  # f60 TAX
]


# %% Map
# =============================================================================
# NODE NAME MAP
# =============================================================================

NODE_NAMES = [
    "CTLA4",                  # x1
    "TCR",                    # x2
    "PDGFR",                  # x3
    "FYN",                    # x4
    "Cytoskeleton_signaling", # x5
    "LCK",                    # x6
    "ZAP70",                  # x7
    "GRB2",                   # x8
    "PLCG1",                  # x9
    "RAS",                    # x10
    "GAP",                    # x11
    "MEK",                    # x12
    "ERK",                    # x13
    "PI3K",                   # x14
    "NFKB",                   # x15
    "NFAT",                   # x16
    "RANTES",                 # x17
    "IL2",                    # x18
    "IL2RBT",                 # x19
    "IL2RB",                  # x20
    "IL2RAT",                 # x21
    "IL2RA",                  # x22
    "JAK",                    # x23
    "SOCS",                   # x24
    "STAT3",                  # x25
    "P27",                    # x26
    "Proliferation",          # x27
    "TBET",                   # x28
    "CREB",                   # x29
    "IFNGT",                  # x30
    "IFNG",                   # x31
    "P2",                     # x32
    "GZMB",                   # x33
    "TPL2",                   # x34
    "TNF",                    # x35
    "TRADD",                  # x36
    "FasL",                   # x37
    "FasT",                   # x38
    "Fas",                    # x39
    "sFas",                   # x40
    "Ceramide",               # x41
    "DISC",                   # x42
    "Caspase",                # x43
    "FLIP",                   # x44
    "A20",                    # x45
    "BID",                    # x46
    "IAP",                    # x47
    "BclxL",                  # x48
    "MCL1",                   # x49
    "Apoptosis",              # x50
    "GPCR",                   # x51
    "SMAD",                   # x52
    "SPHK1",                  # x53
    "S1P",                    # x54
    "PDGF",                   # x55
    "IL15",                   # x56
    "Stimuli",                # x57
    "Stimuli2",               # x58
    "CD45",                   # x59
    "TAX",                    # x60
]


# %% Phenotypes
# =============================================================================
# PHENOTYPE NODES
# =============================================================================

PHENOTYPE_NODES = [
    (1,  "CTLA4"),
    (2,  "TCR"),
    (6,  "LCK"),
    (27, "Proliferation"),
    (31, "IFNG"),
    (39, "Fas"),
    (50, "Apoptosis"),
]

PHENOTYPE_NODES_FILTER = [1, 2, 6, 27, 31, 39, 50]

PLOT_NODES = [1, 2, 6, 27, 31, 39, 50]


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

ATTRACTOR_CSV      = "attractors_TLGL_large.csv"   # pre-computed WT attractors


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
# MUTATION SWEEP
# =============================================================================

RUN_SWEEP     = True       # True to run single-node sweep
SWEEP_VALUES  = [0, 1]
SWEEP_NINS    = 500
SWEEP_NODES   = None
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

OUTPUT_DIR     = "dynavista_output"
SAVE_FIGURES   = True
SHOW_FIGURES   = True
RESULTS_FILE   = "results.pkl"

#%% Running the code:
    
## run the following in your console (NOT HERE) 

# import dynavista
# print(dynavista.__version__)  # expect 0.X.0

# from dynavista.config import run_from_config
# results = run_from_config("dynavista_config_TLGL_large.py")