# Changelog

This project follows [Semantic Versioning](https://semver.org): `MAJOR.MINOR.PATCH`.

- **MAJOR** — backward-incompatible API changes (removing/renaming public functions).
- **MINOR** — backward-compatible functionality added.
- **PATCH** — backward-compatible bug fixes and documentation corrections.

The version is single-sourced in `pyproject.toml`; `dynavista.__version__` reads
it at runtime, and `CITATION.cff` mirrors it. When cutting a release, bump the
version in `pyproject.toml`, update `CITATION.cff` (`version` + `date-released`),
and add a section here.

---

## v0.7.0 (2026-12-15)

- **New mutation/control API.** Added the `SDDS` model object plus `fix_node` and
  `fix_edge`, which address nodes and edges by **name or 1-indexed number**, singly
  or in a list, and return a new `SDDS` — no more threading `F`, `nv`, `varF`, `p`
  through every call. The legacy array functions (`fix_node(F, nv, p, …)`,
  `fix_nodes`, `delete_node`, `delete_edge`, `apply_mutations`) are retained unchanged.
- **Model-aware simulation/analysis.** `simulate`, `multistate_A`,
  `stationary_distribution_sampled`, and `sweep_single_nodes` now accept an `SDDS`
  model as their first argument (`simulate(model, c=c, nsteps=20, …)`), so a model
  flows through build → perturb → simulate without unpacking `.F`. `c` defaults to
  0.9 and node names come from the model; the raw-array signatures are unchanged.
  All shipped tutorials and example notebooks use this model-based workflow.
- Stationary-state labels now read `non_fixed_point` instead of `cycle_member`
  (matching the self-map check), and the stationary workbook names its method
  (`exact` vs `sampled heuristic`).
- The exact Markov method is documented and gated at **n ≤ 12** (threshold `2**12`);
  shipped method selection is unchanged.
- `sdds_build` now raises a clear error on unconsumed syntax or unmatched
  parentheses in a rule instead of silently accepting it; the truth-table CSV
  importer (`parse_truth_table_csv`) infers headers and wires node inputs correctly.
- Plotting: attractor-basin percentages/labels corrected; figures work on
  matplotlib ≥ 3.9 (`cm.get_cmap` → `plt.get_cmap`); `plot_sweep_heatmap` no longer
  crashes when the sweep baseline row is not literally named "wildtype".
- Examples: a one-click `examples/run_dynavista.py` runs every model end to end plus
  worked mutation/control examples (single fix, multiple fix, and a control screen
  that reports the best option); configs tidied (single `NOISE`, corrected header);
  the PCC_small attractor-CSV name is fixed.
- README: added `pip install DynaVista`, the SDDS/`fix_node`/`fix_edge` reference, and
  methodological citations (Murrugarra et al. 2012; Murrugarra, Miller & Mueller 2016).

- **Removed** the native attractor-*computation* layer (`find_attractors`,
  `attractor_table`, `basin_sizes_sampled`, and the internal `_trace_cycle`
  helper), keeping dynavista within SDDS-simulator scope. To compute attractors
  or fixed points from a network's rules, use
  [pystablemotifs](https://github.com/jcrozum/pystablemotifs) (Rozum et al.,
  *Bioinformatics* 2021); the docs and README now point there. The
  MATLAB-parity attractor path (`bn_asparse` + `bn_attractor` +
  `get_attractor_states` + `basin_sizes`) and the sampled stationary
  distribution (`stationary_distribution_sampled`) are unchanged.
- The config-pipeline `ATTRACTOR_METHOD` setting (and its `N_SAMPLES` /
  `NSTEPS_SAMPLING` companions) is removed; supplying attractors for
  `attr_search` via `ATTRACTOR_CSV` is unaffected.
- Added a real KLK (n=38) attractor-recovery validation test against the
  shipped MATLAB reference; removed the test that exercised the deleted
  `find_attractors`. Added an end-to-end smoke test for the `run_from_config`
  pipeline entry point. Suite: 37 tests.
- Removed the unused `input_format` parameter from `sdds_build` (rule format
  is auto-detected; callers never needed to declare it).
- `sdds_build` now raises a clear `ValueError` when Boolean-word or symbol
  operators (`AND`, `OR`, `NOT`, `&`, `|`, `!`, `~`) are used with `p > 2`,
  instead of silently mis-translating them with GF(2) identities. Multi-state
  networks must use explicit GF(p) polynomial rules.
- `run_from_config` now resolves a relative `ATTRACTOR_CSV` against the config
  file's directory rather than the current working directory, so the attractor
  CSV is found regardless of where the pipeline is launched.
- Documentation corrections: fixed the README version strings, dependency
  table (`pyyaml` was never a dependency; `openpyxl` was missing), and
  replaced the description of a nonexistent YAML/`DynaVistaConfig` config API with
  the actual `.py`-file + `run_from_config()` mechanism.

---

## v0.4.0 (2026-07-04)

- CSV export layer (`save_csv` / `csv_path` parameters on sweep and markov functions)
- `PlotConfig` dataclass for unified figure styling across all plot functions
- `benchmarks.py` module: wall-clock comparison vs MATLAB, scaling vs network size, throughput vs ensemble size
- MkDocs documentation site
- Repository foundation: MIT `LICENSE`, `.gitignore`, `CITATION.cff`, and a `data/` directory for in-repo MATLAB benchmark reference artifacts
- `figures/generate_figures.py` now reads the MATLAB benchmark CSV from `data/` inside the repo (was an absolute path outside the tree)

---

## v0.3.0

- TLGL6 (6-node T-LGL leukemia apoptosis) network validated against MATLAB reference
- `openpyxl` dependency added; Excel export confirmed on all platforms
- Pytest suite added (14 tests covering build, simulate, mutate, Markov, and parsers)
- Version metadata consolidated to single source of truth in `pyproject.toml`

---

## v0.2.0

- Vectorised state update via precomputed lookup tables
- Performance fix: `build_lookup()` called once before trajectory loop (~29× speedup on KLK)
- NumPy-based ensemble runner replaces per-node Python for-loops

---

## v0.1.0

- Initial Python port of the MATLAB SMATA SDDS simulator
- KLK (38-node prostate cancer) network validated against MATLAB reference
- Modules: `sdds_build`, `sdds_run`, `sdds_sim`, `truth_table_mutations`, `attr_search`, `markov`, `sweep`, `parsers`, `plotting`, `config`, `utils`
