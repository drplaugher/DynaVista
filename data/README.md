# Validation data & benchmark reference

This directory holds the **validation inputs and evidence** for dynavista's
benchmarks: the MATLAB reference timings, the script that produces them, and the
same-machine validation notebook with its recorded outputs. Everything needed to
reproduce the comparison lives here, with nothing outside the repository.

The **rendered figures and the script that draws them** live in `../figures/`,
not here. This folder is the *evidence*; `figures/` is the *output*.

## Contents

| File | What it is | Produced by | Consumed by |
|---|---|---|---|
| `sdds_benchmark.m` | MATLAB timing script for the SMATA/BNPBN reference implementation | authored for the toolbox | run in MATLAB to (re)generate `dynavista_matlab_benchmarks.csv` |
| `dynavista_matlab_benchmarks.csv` | MATLAB-side reference timings | `sdds_benchmark.m` | `figures/generate_figures.py` → Figure 1 |
| `benchmark_validation.ipynb` | same-machine timing check of dynavista against the MATLAB numbers | authored | run to validate/refresh the comparison on your hardware |
| `benchmark_validation_raw.csv` | raw per-repeat timings from the validation notebook | `benchmark_validation.ipynb` | inspection / the results CSV |
| `benchmark_validation_results.csv` | summarized dynavista-vs-MATLAB comparison | `benchmark_validation.ipynb` | inspection / manuscript |

## Column contract for `dynavista_matlab_benchmarks.csv`

`network_name, condition, operation, n_nodes, nins, nsteps, noise, mean_s, std_s, rep_1..rep_5`

- `network_name` (not `network`) — required exact column name.
- `condition` — `standard` (nins=3000, nsteps=20) and, for PCC_large, `original` (nins=1000, nsteps=300).
- `operation` — one of `build`, `sim`, `sim_noise`, `markov`.
- Missing operations (e.g. `markov` for n>20) are recorded as `NaN`.
- 24 rows total across all networks and conditions.

## Reproducing the benchmarks

**MATLAB reference (Figure 1 comparison):**
```matlab
>> sdds_benchmark        % prints timings, writes dynavista_matlab_benchmarks.csv
```
Copy the resulting CSV into this directory.

**dynavista side (same-machine validation):**
Open `benchmark_validation.ipynb` and run it **on the same machine** where you
timed the MATLAB code, so the comparison is apples-to-apples. It writes
`benchmark_validation_raw.csv` and `benchmark_validation_results.csv`.

**Figures:** see `../figures/generate_figures.py`, which reads
`dynavista_matlab_benchmarks.csv` from this directory for Figure 1 and generates
Figures 2–3 from fresh timing runs.

> **Note — same-machine timing.** Speedups are only meaningful when dynavista and
> MATLAB are timed on identical hardware. Any comparison numbers reported in the
> manuscript must come from runs on a single machine.
