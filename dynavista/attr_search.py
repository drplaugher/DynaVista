"""
attr_search.py - Attractor identification from simulation endpoints.

Direct Python port of AttrSearch.m (Daniel Plaugher).

Compares simulation endpoints to a set of known attractors using Hamming
distance on non-oscillating nodes. Accepts attractors as a NumPy array
or from a CSV file (columns = attractors, rows = nodes, -1 = oscillating).
"""

import numpy as np
import pandas as pd
from pathlib import Path


def attr_search(
    nins: int,
    n: int,
    Natt: int,
    My: list,
    Attrs: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Match simulation endpoints to known attractors via Hamming distance.

    Equivalent to MATLAB AttrSearch(nins, n, Natt, My, Attrs).

    For each simulation run, the final state is compared against each
    known attractor. Comparison is restricted to non-oscillating nodes
    (where Attrs[node, attr] != -1). A match requires Hamming distance = 0
    on all non-oscillating positions.

    Parameters
    ----------
    nins : int
        Number of simulation runs (length of My).
    n : int
        Number of nodes.
    Natt : int
        Number of known attractors.
    My : list of np.ndarray
        Per-run state matrices from sdds_sim or sdds_sim_noise.
        My[k] has shape (nsteps+1, n). Last row = endpoint state.
    Attrs : np.ndarray, shape (n, Natt), dtype int
        Known attractor matrix. Each column is one attractor.
        -1 indicates an oscillating (don't-care) node position.

    Returns
    -------
    FndAttr : np.ndarray, shape (nins, Natt), dtype int
        Binary matrix. FndAttr[k, i] = 1 if run k converged to attractor i.
    AttrFreq : np.ndarray, shape (Natt,), dtype int
        Number of runs converging to each attractor.

    Examples
    --------
    >>> Attrs = load_attractors_csv("attractors_WT.csv")
    >>> FndAttr, AttrFreq = attr_search(nins, n, Attrs.shape[1], My, Attrs)
    >>> print(AttrFreq)
    """
    # Extract endpoint state for each run: last row of each My[k]
    Pattr = np.zeros((nins, n), dtype=int)
    for k in range(nins):
        Pattr[k, :] = My[k][-1, :]

    # Transpose attractors to row format for indexing: AttrsT[i, j] = Attrs[j, i]
    AttrsT = Attrs.T  # shape (Natt, n)

    # Identify non-oscillating node positions for each attractor
    non_osc = []
    for i in range(Natt):
        non_osc.append(np.where(Attrs[:, i] != -1)[0])

    # Compute Hamming distance between each endpoint and each attractor
    FndAttr = np.zeros((nins, Natt), dtype=int)
    for k in range(nins):
        for i in range(Natt):
            idx = non_osc[i]
            if len(idx) == 0:
                # All nodes oscillating - trivially matches everything; flag as match
                FndAttr[k, i] = 1
            else:
                hamming = np.sum(np.abs(Pattr[k, idx] - AttrsT[i, idx]))
                FndAttr[k, i] = 1 if hamming == 0 else 0

    AttrFreq = FndAttr.sum(axis=0)

    return FndAttr, AttrFreq


def load_attractors_csv(path: str | Path) -> np.ndarray:
    """
    Load an attractor matrix from a CSV file.

    CSV format:
        - Columns = attractors (one per attractor state)
        - Rows = nodes in order (x1, x2, ..., xn)
        - Values: 0, 1 (or 0..p-1 for multistate), or -1 for oscillating nodes
        - Optional header row (column names = attractor labels)
        - Optional first column with node names (auto-detected)

    Parameters
    ----------
    path : str or Path
        Path to the CSV file.

    Returns
    -------
    Attrs : np.ndarray, shape (n, Natt), dtype int
        Attractor matrix ready for attr_search.

    Examples
    --------
    >>> Attrs = load_attractors_csv("attractors_WT.csv")
    >>> Natt = Attrs.shape[1]
    """
    path = Path(path)
    df = pd.read_csv(path, index_col=None, header=None)

    # Auto-detect if first row is a header (non-numeric)
    first_row = df.iloc[0]
    has_header = not all(_is_numeric(v) for v in first_row)
    if has_header:
        df = pd.read_csv(path, header=0, index_col=None)

    # Auto-detect if first column is node names (non-numeric)
    first_col = df.iloc[:, 0]
    has_index = not all(_is_numeric(v) for v in first_col)
    if has_index:
        df = df.iloc[:, 1:]

    return df.values.astype(int)


def summarize_attractors(
    AttrFreq: np.ndarray,
    nins: int,
    attr_labels: list[str] | None = None,
    save_csv: bool = False,
    csv_path: "str | Path | None" = None,
) -> pd.DataFrame:
    """
    Summarize attractor convergence frequencies as a DataFrame.

    Parameters
    ----------
    AttrFreq : np.ndarray, shape (Natt,)
        Number of runs converging to each attractor.
    nins : int
        Total number of simulation runs.
    attr_labels : list of str, optional
        Names for each attractor. Defaults to "Attr_1", "Attr_2", ...
    save_csv : bool
        If True, write the DataFrame to a CSV file (default False).
    csv_path : str or Path or None
        Destination path for the CSV. If None, writes attractor_summary.csv
        to the current working directory.

    Returns
    -------
    pd.DataFrame with columns: Attractor, Count, Frequency (%)
    """
    Natt = len(AttrFreq)
    if attr_labels is None:
        attr_labels = [f"Attr_{i+1}" for i in range(Natt)]

    df = pd.DataFrame({
        "Attractor": attr_labels,
        "Count": AttrFreq,
        "Frequency (%)": 100.0 * AttrFreq / nins,
    })
    df = df.sort_values("Count", ascending=False).reset_index(drop=True)

    if save_csv:
        from pathlib import Path as _Path
        out = _Path(csv_path) if csv_path is not None else _Path.cwd() / "attractor_summary.csv"
        df.to_csv(out, index=False)

    return df


def _is_numeric(val) -> bool:
    try:
        float(val)
        return True
    except (ValueError, TypeError):
        return False
