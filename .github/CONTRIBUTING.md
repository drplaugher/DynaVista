# Contributing to DynaVista

Thanks for your interest in improving DynaVista. This is a small, research-driven
project, so contributions of all sizes are welcome - bug reports, documentation
fixes, new example networks, or code.

## Ways to contribute

- **Report a bug** - open an issue using the bug report template. A minimal
  example (the smallest `RULES`/config that reproduces the problem) helps a lot.
- **Request a feature** - open an issue using the feature request template.
- **Improve the docs** - the guides live in `README.md` and `docs/`; the API
  reference is generated from the source docstrings.
- **Add an example network** - see "Adding a network" below.
- **Fix or add code** - open a pull request (see below).

## Development setup

Install from a clone in editable mode with the dev extras:

```bash
git clone https://github.com/drplaugher/DynaVista.git
cd DynaVista
pip install -e ".[dev]"
```

This pulls in the runtime dependencies plus `pytest` and Jupyter.

## Running the tests

```bash
python -m pytest
```

All tests should pass before you open a pull request. On Windows use
`python -m pytest` rather than bare `pytest`.

DynaVista's numerical core is validated against the original MATLAB SDDS
pipeline. One regression check pins the TLGL6 dominant stationary weight to
**0.744041** - if a change moves that value it is almost certainly a bug in the
math, so please don't edit the expected value just to make the test pass.

## Code style

- Match the style of the surrounding code; keep functions small and readable.
- Use NumPy-style docstrings - the API reference is generated from them.
- Prefer clear names over cleverness. New public functions should document their
  Parameters and Returns.
- Both APIs are supported: the low-level array form (`F`, `varF`, `nv`) and the
  `SDDS` model object. Keep both working - new entry points should accept an
  `SDDS` model as their first argument.

## Adding a network

Each example lives in `examples/<NAME>/` with a `dynavista_config_<NAME>.py`
(rules, node names, phenotypes, analysis settings) and, where available, an
`attractors_<NAME>.csv`. Copy an existing config, edit the constants, and run it
with `run_from_config(...)` or via `examples/run_dynavista.py`.

## Pull requests

1. Create a branch, make your change, and add or adjust tests.
2. Run `python -m pytest` and confirm it is green.
3. Open a pull request and fill in the template - describe what changed and why,
   and link any related issue.


