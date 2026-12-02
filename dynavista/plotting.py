"""
plotting.py - Publication-ready simulation visualization.

Replaces inline MATLAB plotting in thesis_examples.m and DP_KLK.m.
All figures use matplotlib with settings suitable for journal submission:
    - Publication-scale fonts (14pt trajectory plots, 13pt elsewhere; all configurable)
    - High-DPI output (300 dpi default)
    - Clear, colorblind-accessible color cycles
    - Tight layouts with labeled axes
"""

import numpy as np
import matplotlib.pyplot as plt
import matplotlib.cm as cm
from matplotlib.colors import to_hex
from pathlib import Path
from typing import Optional, Union
from dataclasses import dataclass


def _in_notebook() -> bool:
    """Return True if running inside a Jupyter notebook (figures display inline)."""
    try:
        from IPython import get_ipython
        return get_ipython() is not None
    except ImportError:
        return False


# ---------------------------------------------------------------------------
# PlotConfig dataclass
# ---------------------------------------------------------------------------

@dataclass
class PlotConfig:
    """
    Figure styling and output options shared across all dynavista plots.

    Pass a ``PlotConfig`` via the ``plot_cfg`` argument of any plotting
    function to set styling once and reuse it. Any per-call keyword argument
    (for example ``fontsize=16``) overrides the matching field here, and any
    field left as ``None`` keeps that function's built-in default.

    Attributes
    ----------
    figsize : tuple, optional
        Figure size in inches, ``(width, height)``. ``None`` uses the
        function default.
    dpi : int
        Resolution in dots per inch for saved figures (default 300).
    palette : str or list, optional
        Colors for the plotted series. A string is treated as a matplotlib
        colormap name (e.g. ``"viridis"``, ``"tab10"``, ``"coolwarm"``); a
        list is treated as explicit hex/named colors and cycled if shorter
        than the number of series. ``None`` keeps the default Tableau-10 set.
    linewidth : float, optional
        Line width for line plots. ``None`` keeps the function default.
    fontsize : int, optional
        Base font size. ``None`` keeps the function default.
    title : str, optional
        Figure title. ``None`` auto-generates or keeps the default.
    xlabel, ylabel : str, optional
        Axis labels. ``None`` keeps the function default.
    save_path : str or pathlib.Path, optional
        If set, the figure is written here. The extension is normalized to
        ``save_format``.
    save_format : str
        Output format when saving: ``"png"`` (default), ``"pdf"``, or
        ``"svg"``.
    show : bool
        Whether to call ``plt.show()`` after drawing (default True).

    Examples
    --------
    >>> from dynavista import PlotConfig, plot_simulation
    >>> cfg = PlotConfig(palette="coolwarm", fontsize=14, dpi=300,
    ...                  save_path="trajectory.pdf", save_format="pdf")
    >>> plot_simulation(Y, node_names, plot_cfg=cfg)
    """

    figsize: tuple = None
    dpi: int = 300
    palette: Union[str, list, None] = None
    # str  - matplotlib colormap name ("viridis", "tab10", "coolwarm")
    # list - explicit hex/named colors, cycled if shorter than n
    # None - keep each function's existing Tableau-10 default
    linewidth: float = None       # None = keep function default
    fontsize: int = None          # None = keep function default
    title: str = None             # None = auto-generate
    xlabel: str = None            # None = keep function default
    ylabel: str = None            # None = keep function default
    save_path: Union[str, Path, None] = None
    save_format: str = "png"      # "png", "pdf", "svg"
    show: bool = True


def _resolve_cfg(cfg: "PlotConfig | None", **kwargs) -> PlotConfig:
    """
    Merge per-call kwargs into a PlotConfig.
    Per-call kwargs win over cfg fields.
    Allows both calling styles:
        plot_simulation(Y, names, plot_cfg=PlotConfig(dpi=150))
        plot_simulation(Y, names, dpi=150)
    """
    base = cfg or PlotConfig()
    for k, v in kwargs.items():
        if v is not None and hasattr(base, k):
            setattr(base, k, v)
    return base


def _resolve_palette(palette, n: int) -> list:
    """
    Return a list of n colors from a PlotConfig.palette value.
    str  - if it starts with '#' or is not a matplotlib colormap name,
            treat as a single color (all bars same color, cycled).
            Otherwise treat as a matplotlib colormap name.
    list - use directly, cycling if needed
    None - return Tableau-10 default via _get_colors(n)
    """
    if palette is None:
        return _get_colors(n)
    if isinstance(palette, str):
        # Detect hex colors (#RGB, #RRGGBB) or CSS named colors
        # that are not matplotlib colormap names - treat as single solid color.
        import matplotlib.colors as mcolors
        try:
            _cmap_names = set(cm.colormaps)
        except AttributeError:
            import matplotlib.pyplot as _plt
            _cmap_names = set(_plt.colormaps())
        is_colormap = palette in _cmap_names
        if not is_colormap:
            # Validate it is at least a parseable color; raises ValueError if not
            mcolors.to_rgba(palette)
            return [palette] * n
        cmap = plt.get_cmap(palette, n)
        return [to_hex(cmap(i / max(n - 1, 1))) for i in range(n)]
    # list - cycle
    return [palette[i % len(palette)] for i in range(n)]


# ---------------------------------------------------------------------------
# Default style settings (apply globally or per-figure)
# ---------------------------------------------------------------------------

PUBLICATION_RC = {
    "font.size": 14,
    "axes.titlesize": 16,
    "axes.labelsize": 14,
    "xtick.labelsize": 12,
    "ytick.labelsize": 12,
    "legend.fontsize": 12,
    "figure.dpi": 150,
    "savefig.dpi": 300,
    "lines.linewidth": 3.0,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.figsize": (10, 6),
}


def set_publication_style():
    """Apply publication-ready matplotlib rcParams globally."""
    plt.rcParams.update(PUBLICATION_RC)


# ---------------------------------------------------------------------------
# Core simulation trajectory plot
# ---------------------------------------------------------------------------

def plot_simulation(
    Y: np.ndarray,
    node_names: list,
    nodes_to_plot: Optional[list] = None,
    title: str = "SDDS Simulation",
    xlabel: str = "Time Steps",
    ylabel: str = "Average Expression Frequency",
    colors: Optional[list] = None,
    figsize: tuple = None,
    font_size: int = None,
    linewidth: float = None,
    save_path: Optional[Union[str, Path]] = None,
    dpi: int = None,
    show: bool = None,
    plot_cfg: PlotConfig = None,
    **kwargs,
) -> plt.Figure:
    """
    Plot SDDS simulation trajectories for selected nodes.

    Equivalent to the inline MATLAB plotting in DP_KLK.m and thesis_examples.m,
    with publication-quality defaults.

    Parameters
    ----------
    Y : np.ndarray, shape (n, nsteps+1)
        Simulation output from sdds_sim or sdds_sim_noise.
    node_names : list of str
        Names for all n nodes. Used for legend labels.
    nodes_to_plot : list of int, optional
        1-indexed node indices to include in the plot.
        If None, plots all nodes (not recommended for large n).
    title : str
        Figure title.
    xlabel, ylabel : str
        Axis labels.
    colors : list, optional
        Color list for each plotted node. If None, uses PlotConfig.palette.
    figsize : tuple
        Figure dimensions in inches (width, height).
    font_size : int
        Base font size (default 14).
    linewidth : float
        Line width (default 2.0).
    save_path : str or Path, optional
        If provided, saves the figure to this path.
    dpi : int
        Resolution for saved figure (default 300).
    show : bool
        Whether to call plt.show() (default True).
    plot_cfg : PlotConfig, optional
        PlotConfig instance; per-call kwargs override cfg fields.

    Returns
    -------
    fig : matplotlib.figure.Figure
    """
    # Merge legacy per-call args into cfg (non-None values only)
    _kw = {}
    if figsize is not None:   _kw["figsize"] = figsize
    if font_size is not None: _kw["fontsize"] = font_size
    if linewidth is not None: _kw["linewidth"] = linewidth
    if save_path is not None: _kw["save_path"] = save_path
    if dpi is not None:       _kw["dpi"] = dpi
    if show is not None:      _kw["show"] = show
    if title != "SDDS Simulation": _kw["title"] = title
    if xlabel != "Time Steps":     _kw["xlabel"] = xlabel
    if ylabel != "Average Expression Frequency": _kw["ylabel"] = ylabel
    _kw.update(kwargs)
    cfg = _resolve_cfg(plot_cfg, **_kw)

    # Apply resolved defaults
    _figsize   = cfg.figsize   or (12, 7)
    _font_size = cfg.fontsize  or 14
    _linewidth = cfg.linewidth or 2.0
    _title     = cfg.title     or title
    _xlabel    = cfg.xlabel    or xlabel
    _ylabel    = cfg.ylabel    or ylabel
    _show      = cfg.show

    n, nsteps_plus1 = Y.shape
    nsteps = nsteps_plus1 - 1
    X = np.arange(nsteps + 1)

    if nodes_to_plot is None:
        nodes_to_plot = list(range(1, n + 1))

    invalid = [i for i in nodes_to_plot if i < 1 or i > n]
    if invalid:
        raise ValueError(f"nodes_to_plot contains invalid indices (must be 1..{n}): {invalid}")

    # Colors: explicit arg wins, then PlotConfig palette
    if colors is not None:
        _colors = colors
    else:
        _colors = _resolve_palette(cfg.palette, len(nodes_to_plot))

    with plt.rc_context({
        "font.size": _font_size,
        "axes.titlesize": _font_size + 2,
        "axes.labelsize": _font_size,
        "xtick.labelsize": _font_size - 2,
        "ytick.labelsize": _font_size - 2,
        "legend.fontsize": _font_size - 2,
        "lines.linewidth": _linewidth,
        "axes.spines.top": False,
        "axes.spines.right": False,
    }):
        fig, ax = plt.subplots(figsize=_figsize)

        for idx, node_i in enumerate(nodes_to_plot):
            label = node_names[node_i - 1]
            color = _colors[idx % len(_colors)]
            ax.plot(X, Y[node_i - 1, :], color=color, label=label,
                    linewidth=_linewidth)

        ax.set_xlabel(_xlabel)
        ax.set_ylabel(_ylabel)
        ax.set_title(_title)
        ax.set_xlim(0, nsteps)
        ax.set_ylim(-0.02, 1.02)
        ax.legend(loc="best", framealpha=0.9,
                  ncol=max(1, len(nodes_to_plot) // 10))

        plt.tight_layout()

        if cfg.save_path is not None:
            fig.savefig(
                Path(cfg.save_path).with_suffix("." + cfg.save_format),
                dpi=cfg.dpi, bbox_inches="tight",
            )

        if _show and not _in_notebook():
            plt.show()

    return fig


def plot_endpoint_bar(
    Ylast: np.ndarray,
    node_names: list,
    nodes_to_plot: Optional[list] = None,
    title: str = "Endpoint Expression",
    figsize: tuple = None,
    font_size: int = None,
    color=None,
    save_path: Optional[Union[str, Path]] = None,
    dpi: int = None,
    show: bool = None,
    plot_cfg: PlotConfig = None,
    **kwargs,
) -> plt.Figure:
    """
    Bar plot of end-state expression frequencies.

    Equivalent to the MATLAB 'Ylast' end-read table in DP_KLK.m,
    presented as a horizontal bar chart for easy reading.

    Parameters
    ----------
    Ylast : np.ndarray, shape (n,)
        Final time-step values from Y[:, -1].
    node_names : list of str
        Names for all n nodes.
    nodes_to_plot : list of int, optional
        1-indexed subset of nodes to display. If None, shows all nodes.
    title : str
        Figure title.
    figsize : tuple
        Figure dimensions.
    font_size : int
        Base font size.
    color : str or list, optional
        str  - all bars that color (existing behavior).
        list - per-bar coloring via PlotConfig.palette cycling.
        None - uses PlotConfig.palette.
    save_path : str or Path, optional
        Save path.
    dpi : int
        Output resolution.
    show : bool
        Call plt.show() if True.
    plot_cfg : PlotConfig, optional
        PlotConfig instance; per-call kwargs override cfg fields.

    Returns
    -------
    fig : matplotlib.figure.Figure
    """
    _kw = {}
    if figsize is not None:   _kw["figsize"] = figsize
    if font_size is not None: _kw["fontsize"] = font_size
    if save_path is not None: _kw["save_path"] = save_path
    if dpi is not None:       _kw["dpi"] = dpi
    if show is not None:      _kw["show"] = show
    if title != "Endpoint Expression": _kw["title"] = title
    _kw.update(kwargs)
    cfg = _resolve_cfg(plot_cfg, **_kw)

    _figsize   = cfg.figsize   or (12, 5)
    _font_size = cfg.fontsize  or 13
    _title     = cfg.title     or title
    _show      = cfg.show

    if nodes_to_plot is None:
        nodes_to_plot = list(range(1, len(node_names) + 1))

    labels = [node_names[i - 1] for i in nodes_to_plot]
    values = [float(Ylast[i - 1]) for i in nodes_to_plot]
    n_bars = len(nodes_to_plot)

    # Resolve bar colors
    if color is not None:
        if isinstance(color, list):
            _colors = [color[i % len(color)] for i in range(n_bars)]
        else:
            # single string - all bars same color (legacy behavior)
            _colors = [color] * n_bars
    else:
        _colors = _resolve_palette(cfg.palette, n_bars)

    with plt.rc_context({
        "font.size": _font_size,
        "axes.titlesize": _font_size + 2,
        "axes.labelsize": _font_size,
        "xtick.labelsize": _font_size - 2,
        "ytick.labelsize": _font_size - 2,
        "axes.spines.top": False,
        "axes.spines.right": False,
    }):
        fig, ax = plt.subplots(figsize=_figsize)
        bars = ax.barh(labels, values, color=_colors, edgecolor="white", height=0.6)

        for bar, val in zip(bars, values):
            ax.text(min(val + 0.02, 0.98), bar.get_y() + bar.get_height() / 2,
                    f"{val:.2f}", va="center", ha="left", fontsize=_font_size - 3)

        ax.set_xlabel("Expression Frequency")
        ax.set_xlim(0, 1.1)
        ax.set_title(_title)
        ax.invert_yaxis()

        plt.tight_layout()

        if cfg.save_path is not None:
            fig.savefig(
                Path(cfg.save_path).with_suffix("." + cfg.save_format),
                dpi=cfg.dpi, bbox_inches="tight",
            )
        if _show and not _in_notebook():
            plt.show()

    return fig


def plot_attractor_basins(
    AttrFreq: np.ndarray,
    nins: int,
    n_matched: Optional[int] = None,
    attr_labels: Optional[list] = None,
    title: str = "Attractor Basin Sizes",
    figsize: tuple = None,
    font_size: int = None,
    save_path: Optional[Union[str, Path]] = None,
    dpi: int = None,
    show: bool = None,
    plot_cfg: PlotConfig = None,
    **kwargs,
) -> plt.Figure:
    """
    Pie + bar chart of attractor basin frequencies.

    Parameters
    ----------
    AttrFreq : np.ndarray, shape (Natt,)
        Number of runs converging to each attractor (from attr_search).
    nins : int
        Total number of simulation runs.
    n_matched : int, optional
        Number of runs that matched at least one supplied attractor, computed
        from the per-run match matrix (FndAttr). Used only for the "matched N
        of total runs" coverage label. If None, falls back to AttrFreq.sum(),
        which is exact unless a single run matches more than one attractor mask.
    attr_labels : list of str, optional
        Attractor names. Defaults to "Attr_1", "Attr_2", ...
    """
    _kw = {}
    if figsize is not None:   _kw["figsize"] = figsize
    if font_size is not None: _kw["fontsize"] = font_size
    if save_path is not None: _kw["save_path"] = save_path
    if dpi is not None:       _kw["dpi"] = dpi
    if show is not None:      _kw["show"] = show
    if title != "Attractor Basin Sizes": _kw["title"] = title
    _kw.update(kwargs)
    cfg = _resolve_cfg(plot_cfg, **_kw)

    _figsize   = cfg.figsize   or (8, 5)
    _font_size = cfg.fontsize  or 13
    _title     = cfg.title     or title
    _show      = cfg.show

    AttrFreq = np.asarray(AttrFreq)
    Natt = len(AttrFreq)
    if attr_labels is None:
        attr_labels = [f"Attr_{i+1}" for i in range(Natt)]

    total_reached = int(AttrFreq.sum())

    # Runs that matched at least one supplied attractor. When the caller passes
    # it (computed from per-run matches), use it directly: a single run may
    # match two attractor masks, so this is not always AttrFreq.sum(). Fall back
    # to AttrFreq.sum() for standalone callers that have no per-run matrix.
    n_matched_runs = int(n_matched) if n_matched is not None else total_reached

    # No run landed in any supplied attractor (e.g. a control that drives the
    # system to a state outside the known attractor set). freqs would be all
    # zeros, which makes matplotlib's pie produce NaN wedge angles and crash.
    # Draw an explanatory placeholder instead — this is a real result, not an
    # error, and the CSV summary still records the full breakdown.
    if total_reached == 0:
        _figsize   = cfg.figsize   or (8, 5)
        _font_size = cfg.fontsize  or 13
        _title     = cfg.title     or title
        fig, ax = plt.subplots(figsize=_figsize)
        ax.axis("off")
        ax.text(
            0.5, 0.5,
            "No supplied attractor reached\n"
            f"(0 of {Natt} attractors; {nins} runs)\n"
            "endpoints fall outside the known attractor set",
            ha="center", va="center", fontsize=_font_size,
            transform=ax.transAxes,
        )
        fig.suptitle(_title, fontsize=_font_size + 2, y=1.02)
        if cfg.save_path is not None:
            fig.savefig(
                Path(cfg.save_path).with_suffix("." + cfg.save_format),
                dpi=cfg.dpi, bbox_inches="tight",
            )
        if cfg.show and not _in_notebook():
            plt.show()
        return fig

    # Only plot attractors that were actually reached; a network with many
    # never-reached attractors otherwise produces an unreadable pile of 0%
    # labels. Reached attractors are shown individually; the rest (if any) are
    # collapsed into a single "Other (n=…)" slice.
    reached = np.where(AttrFreq > 0)[0]
    if 0 < len(reached) < Natt:
        plot_freq = list(AttrFreq[reached])
        plot_labels = [attr_labels[i] for i in reached]
        remainder = int(AttrFreq.sum() - AttrFreq[reached].sum())
        if remainder > 0:
            plot_freq.append(remainder)
            plot_labels.append(f"Other (n={Natt - len(reached)})")
        AttrFreq = np.asarray(plot_freq)
        attr_labels = plot_labels
        Natt = len(AttrFreq)

    # Cap how many attractors are shown individually so the pie/bar stay legible
    # for networks with many *reached* attractors (e.g. 36). Keep the largest few
    # and collapse the smallest into one "Other (n=…)" slice.
    _MAX_SHOWN = 12
    if Natt > _MAX_SHOWN:
        order = np.argsort(AttrFreq)[::-1]
        keep, rest = order[:_MAX_SHOWN - 1], order[_MAX_SHOWN - 1:]
        plot_freq = list(AttrFreq[keep]) + [int(AttrFreq[rest].sum())]
        plot_labels = [attr_labels[i] for i in keep] + [f"Other (n={len(rest)})"]
        AttrFreq = np.asarray(plot_freq)
        attr_labels = plot_labels
        Natt = len(AttrFreq)

    freqs = AttrFreq / nins
    colors = _resolve_palette(cfg.palette, Natt)

    with plt.rc_context({
        "font.size": _font_size,
        "axes.titlesize": _font_size + 2,
        "axes.labelsize": _font_size,
        "axes.spines.top": False,
        "axes.spines.right": False,
    }):
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=_figsize)

        wedge_props = {"edgecolor": "white", "linewidth": 1.5}
        ax1.pie(freqs, labels=attr_labels, autopct="%1.1f%%",
                colors=colors, wedgeprops=wedge_props,
                textprops={"fontsize": _font_size - 2})
        # The pie wedges are each attractor's share AMONG matched endpoints
        # (matplotlib renormalizes the inputs to sum to 1), not a fraction of
        # all runs. State the denominator so low coverage is not hidden.
        ax1.set_title("Share among matched endpoints")
        ax1.set_xlabel(f"matched {n_matched_runs} of {nins} runs",
                       fontsize=_font_size - 2)

        ax2.bar(attr_labels, freqs, color=colors, edgecolor="white")
        ax2.set_ylabel("Fraction of all runs")
        ax2.set_ylim(0, 1)
        ax2.set_title("Endpoint-match frequency")
        plt.setp(ax2.xaxis.get_majorticklabels(), rotation=30, ha="right")

        fig.suptitle(_title, fontsize=_font_size + 2, y=1.02)
        plt.tight_layout()

        if cfg.save_path is not None:
            fig.savefig(
                Path(cfg.save_path).with_suffix("." + cfg.save_format),
                dpi=cfg.dpi, bbox_inches="tight",
            )
        if _show and not _in_notebook():
            plt.show()

    return fig


def plot_stationary_distribution(
    pi: np.ndarray,
    n: int,
    p: int = 2,
    top_k: int = 20,
    title: str = "Stationary Distribution (Top States)",
    figsize: tuple = None,
    font_size: int = None,
    node_names: Optional[list] = None,
    save_path: Optional[Union[str, Path]] = None,
    dpi: int = None,
    show: bool = None,
    plot_cfg: PlotConfig = None,
    **kwargs,
) -> plt.Figure:
    """
    Bar chart of the top-k states by stationary distribution weight.

    Parameters
    ----------
    pi : np.ndarray, shape (p^n,)
        Stationary distribution from stationary_distribution().
    n : int
        Number of nodes.
    p : int
        Number of states.
    top_k : int
        Number of top states to display.
    node_names : list of str, optional
        Used to label the state binary strings in tick marks.
    """
    from .utils import dec2multistate

    _kw = {}
    if figsize is not None:   _kw["figsize"] = figsize
    if font_size is not None: _kw["fontsize"] = font_size
    if save_path is not None: _kw["save_path"] = save_path
    if dpi is not None:       _kw["dpi"] = dpi
    if show is not None:      _kw["show"] = show
    if title != "Stationary Distribution (Top States)": _kw["title"] = title
    _kw.update(kwargs)
    cfg = _resolve_cfg(plot_cfg, **_kw)

    _figsize   = cfg.figsize   or (12, 5)
    _font_size = cfg.fontsize  or 13
    _title     = cfg.title     or title
    _show      = cfg.show

    top_k = int(top_k)
    sorted_idx = np.argsort(pi)[::-1][:top_k]
    sorted_pi = pi[sorted_idx]

    state_labels = []
    for idx in sorted_idx:
        vec = dec2multistate(int(idx), p, n)
        state_labels.append("".join(map(str, vec)))

    colors = _resolve_palette(cfg.palette, top_k)

    with plt.rc_context({
        "font.size": _font_size,
        "axes.titlesize": _font_size + 2,
        "axes.labelsize": _font_size,
        "xtick.labelsize": max(6, _font_size - 4),
        "axes.spines.top": False,
        "axes.spines.right": False,
    }):
        fig, ax = plt.subplots(figsize=_figsize)
        ax.bar(range(top_k), sorted_pi, color=colors, edgecolor="white")
        ax.set_xticks(range(top_k))
        ax.set_xticklabels(state_labels, rotation=90, ha="center")
        ax.set_ylabel("Stationary Probability")
        ax.set_title(_title)
        plt.tight_layout()

        if cfg.save_path is not None:
            fig.savefig(
                Path(cfg.save_path).with_suffix("." + cfg.save_format),
                dpi=cfg.dpi, bbox_inches="tight",
            )
        if _show and not _in_notebook():
            plt.show()

    return fig


# ---------------------------------------------------------------------------
# Color utilities
# ---------------------------------------------------------------------------

def _get_colors(n: int) -> list:
    """
    Return n visually distinct, colorblind-accessible colors.
    Uses Tableau 10 for n<=10, then falls back to a continuous colormap.
    """
    tableau10 = [
        "#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd",
        "#8c564b", "#e377c2", "#7f7f7f", "#bcbd22", "#17becf",
    ]
    if n <= 10:
        return tableau10[:n]
    cmap = plt.get_cmap("tab20", n)
    return [to_hex(cmap(i)) for i in range(n)]
