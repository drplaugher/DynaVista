"""
build_results_report.py  —  collate every model's run into one browsable HTML page.

Reads the outputs that ``run_dynavista.py`` wrote under each
``examples/<MODEL>/dynavista_output/`` (the mutation/control example CSVs, the
stationary-distribution workbook, and the key figures) and writes a single,
self-contained ``examples/results_report.html`` — no server, no external files,
images embedded. Open it in any browser to scan results and pick paper examples.

Run after ``run_dynavista.py`` (it reads that run's outputs):

    python build_results_report.py

Everything it shows is read straight from the generated files, so the page always
reflects the latest run.
"""

import base64
import datetime as _dt
import html
from pathlib import Path

import pandas as pd

EXAMPLES_DIR = Path(__file__).resolve().parent
MODELS = ["TLGL6", "PCC_small", "KLK", "TLGL_large", "PCC_large"]

# Figures embedded in the "Figures" grid (basins is handled separately, in the
# Attractor-basins block). First match wins per pattern; the rest are catalogued.
FIGURE_PATTERNS = ["wildtype_trajectory.png", "sweep_heatmap.png",
                   "sweep_heatmap_*.png", "wildtype_endpoint.png"]


# ---- small helpers ----------------------------------------------------------
def _read_csv(path):
    try:
        return pd.read_csv(path)
    except Exception:
        return None


def _df_to_html(df, highlight_col=None):
    """Compact HTML table; optionally bold the row flagged by an is_best column."""
    if df is None or df.empty:
        return "<p class='muted'>not available</p>"
    cols = [c for c in df.columns if c != "is_best"]
    out = ["<table><thead><tr>"] + [f"<th>{html.escape(str(c))}</th>" for c in cols] + ["</tr></thead><tbody>"]
    for _, row in df.iterrows():
        best = bool(row.get("is_best", False)) if "is_best" in df.columns else False
        out.append("<tr class='best'>" if best else "<tr>")
        for c in cols:
            v = row[c]
            v = f"{v:.4f}" if isinstance(v, float) else html.escape(str(v))
            out.append(f"<td>{v}</td>")
        out.append("</tr>")
    out.append("</tbody></table>")
    return "".join(out)


def _img_tag(path):
    """Embed a PNG full-size (CSS constrains display width); keeps figures crisp."""
    data = base64.b64encode(path.read_bytes()).decode("ascii")
    return (f"<figure><img src='data:image/png;base64,{data}' alt='{html.escape(path.name)}'>"
            f"<figcaption>{html.escape(path.name)}</figcaption></figure>")


def _stationary_top(out_dir, k=5):
    xls = out_dir / "stationary_distribution.xlsx"
    if not xls.exists():
        return None
    try:
        df = pd.read_excel(xls, sheet_name=0)
    except Exception:
        return None
    keep = [c for c in ["Rank", "Probability", "Type", "Method"] if c in df.columns]
    return (df[keep] if keep else df.iloc[:, :4]).head(k)


def _attractor_summary(out_dir, k=12):
    """(reached-attractor DataFrame sorted desc, total Natt) from the wildtype summary.

    The attractor rows (Attr_1, Attr_2, …) are the columns of the model's
    attractors_<MODEL>.csv, in file order — so this table ties directly to that file.
    """
    df = _read_csv(out_dir / "wildtype_attractor_summary.csv")
    if df is None or df.empty:
        return None, None
    natt = len(df)
    cnt = next((c for c in df.columns if "count" in c.lower()), df.columns[1])
    reached = df[df[cnt] > 0].sort_values(cnt, ascending=False).head(k)
    return reached, natt


def _best_control(df):
    """(target_label, best_control, best_value) from an example3 control-screen frame."""
    if df is None or df.empty or "is_best" not in df.columns:
        return None
    target = next((c for c in df.columns if c not in ("control", "is_best")), None)
    best = df[df["is_best"] == True]  # noqa: E712
    if target is None or best.empty:
        return None
    r = best.iloc[0]
    return target, str(r["control"]), float(r[target])


# ---- page assembly ----------------------------------------------------------
def build(models=None):
    models = models or MODELS
    today = _dt.date.today().isoformat()
    sections, nav, best_rows = [], [], []

    for key in models:
        out_dir = EXAMPLES_DIR / key / "dynavista_output"
        ex_dir = out_dir / "mutation_control_examples"
        if not out_dir.exists():
            continue
        nav.append(f"<a href='#{key}'>{key}</a>")

        e1 = _read_csv(ex_dir / "example1_single_fixed_node.csv")
        e2 = _read_csv(ex_dir / "example2_multiple_fixed_nodes.csv")
        e3 = _read_csv(ex_dir / "example3_control_screen.csv")
        stat = _stationary_top(out_dir)
        attr_tbl, natt = _attractor_summary(out_dir)

        bc = _best_control(e3)
        if bc:
            tgt, ctrl, val = bc
            best_rows.append(f"<tr><td>{key}</td><td>{html.escape(ctrl)}</td>"
                             f"<td>{html.escape(tgt)}</td><td>{val:.4f}</td></tr>")

        # basins figure handled on its own (next to the attractor table)
        basins = out_dir / "wildtype_basins.png"
        basins_html = _img_tag(basins) if basins.exists() else \
            "<p class='muted'>no wildtype basins figure (no supplied attractor reached)</p>"
        attr_note = (f"matched against <code>attractors_{key}.csv</code> "
                     f"({natt} attractors)") if natt else ""
        attr_block = f"""
          <h3>Attractor basins <span class="muted">— {attr_note}</span></h3>
          <div class="grid2">
            <div>{_df_to_html(attr_tbl) if attr_tbl is not None else "<p class='muted'>not available</p>"}</div>
            <div class="figs">{basins_html}</div>
          </div>"""

        # other figures: embed curated matches, catalogue the rest
        embedded, embedded_names = [], {"wildtype_basins.png"}
        for pat in FIGURE_PATTERNS:
            for p in sorted(out_dir.glob(pat)):
                if p.name not in embedded_names:
                    embedded.append(_img_tag(p)); embedded_names.add(p.name)
                    break
        other = sorted(p.name for p in out_dir.glob("*.png") if p.name not in embedded_names)
        catalog = (f"<p class='muted'>Other figures in <code>{key}/dynavista_output/</code>: "
                   + ", ".join(html.escape(n) for n in other) + "</p>") if other else ""

        sections.append(f"""
        <section id="{key}">
          <h2>{key} <span class="muted">— {natt or '?'} supplied attractors</span></h2>
          <h3>Mutations — fixed-node examples</h3>
          <div class="grid2">
            <div><h4>Single fixed node</h4>{_df_to_html(e1)}</div>
            <div><h4>Multiple fixed nodes</h4>{_df_to_html(e2)}</div>
          </div>
          <h3>Control screen <span class="muted">(best option highlighted)</span></h3>
          {_df_to_html(e3)}
          {attr_block}
          <h3>Stationary distribution — top states</h3>
          {_df_to_html(stat)}
          <h3>Figures</h3>
          <div class="figs">{''.join(embedded) or "<p class='muted'>none</p>"}</div>
          {catalog}
        </section>""")

    best_table = ("<table><thead><tr><th>Model</th><th>Best control</th>"
                  "<th>Target phenotype</th><th>Value</th></tr></thead><tbody>"
                  + "".join(best_rows) + "</tbody></table>") if best_rows else \
                 "<p class='muted'>no control screens found</p>"

    page = f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>DynaVista — results report</title>
<style>
  :root {{
    --bg:#ffffff; --fg:#1a1d21; --muted:#6b7280; --line:#e5e7eb;
    --card:#f7f8fa; --accent:#2563eb; --best:#fff7cc; --best-line:#e6c200; --code:#eef1f5;
  }}
  @media (prefers-color-scheme: dark) {{
    :root:not([data-theme="light"]) {{
      --bg:#0f1115; --fg:#e7e9ee; --muted:#9aa3b2; --line:#272c34;
      --card:#161a20; --accent:#6ea8fe; --best:#3a3410; --best-line:#b89400; --code:#1b2027;
    }}
  }}
  :root[data-theme="dark"] {{
    --bg:#0f1115; --fg:#e7e9ee; --muted:#9aa3b2; --line:#272c34;
    --card:#161a20; --accent:#6ea8fe; --best:#3a3410; --best-line:#b89400; --code:#1b2027;
  }}
  * {{ box-sizing:border-box; }}
  body {{ margin:0; background:var(--bg); color:var(--fg);
    font:15px/1.5 -apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,Helvetica,Arial,sans-serif; }}
  header {{ padding:28px 24px 16px; border-bottom:1px solid var(--line); }}
  header h1 {{ margin:0 0 4px; font-size:24px; letter-spacing:-0.01em; }}
  header .sub {{ color:var(--muted); font-size:13px; }}
  nav {{ position:sticky; top:0; background:var(--bg); border-bottom:1px solid var(--line);
    padding:10px 24px; display:flex; gap:14px; flex-wrap:wrap; z-index:5; }}
  nav a {{ color:var(--accent); text-decoration:none; font-weight:600; font-size:13px; }}
  main {{ max-width:1100px; margin:0 auto; padding:16px 24px 64px; }}
  h2 {{ margin:34px 0 6px; font-size:20px; padding-bottom:6px; border-bottom:2px solid var(--line); }}
  h3 {{ margin:20px 0 8px; font-size:15px; }}
  h4 {{ margin:8px 0 4px; font-size:13px; color:var(--muted); font-weight:600; }}
  .muted {{ color:var(--muted); font-weight:400; font-size:13px; }}
  table {{ border-collapse:collapse; width:100%; margin:4px 0 8px; font-size:13px; }}
  th,td {{ text-align:left; padding:6px 10px; border-bottom:1px solid var(--line); }}
  th {{ color:var(--muted); font-weight:600; white-space:nowrap; }}
  td {{ font-variant-numeric:tabular-nums; }}
  tr.best {{ background:var(--best); outline:1px solid var(--best-line); }}
  tr.best td:first-child::after {{ content:" ★"; color:var(--best-line); }}
  .grid2 {{ display:grid; grid-template-columns:1fr 1fr; gap:18px; }}
  .figs {{ display:grid; grid-template-columns:repeat(auto-fill,minmax(300px,1fr)); gap:14px; }}
  figure {{ margin:0; background:var(--card); border:1px solid var(--line); border-radius:8px; padding:8px; }}
  figure img {{ width:100%; height:auto; border-radius:4px; display:block; }}
  figcaption {{ color:var(--muted); font-size:12px; margin-top:6px; word-break:break-all; }}
  code {{ background:var(--code); padding:1px 5px; border-radius:4px; font-size:12px; }}
  .summary {{ background:var(--card); border:1px solid var(--line); border-radius:10px; padding:16px 18px; }}
  @media (max-width:720px) {{ .grid2 {{ grid-template-columns:1fr; }} }}
</style></head>
<body>
<header>
  <h1>DynaVista — results report</h1>
  <div class="sub">Authoritative output of <code>run_dynavista.py</code> — all example models, generated {today}.
  Phenotype simulations use each model's configured noise; attractor basins are computed on a
  noise-free ensemble and matched to that model's <code>attractors_&lt;MODEL&gt;.csv</code>.
  Every table and figure is read from <code>examples/&lt;MODEL&gt;/dynavista_output/</code>.</div>
</header>
<nav>{' '.join(nav)}</nav>
<main>
  <h2 style="border:none;margin-top:18px">Best control per model</h2>
  <div class="summary">{best_table}
    <p class="muted" style="margin:10px 0 0">Best = the control option that most increases the target phenotype
    on each model's disease background (see each model's control-screen table for the full ranking and background).</p>
  </div>
  {''.join(sections)}
</main>
</body></html>"""

    dest = EXAMPLES_DIR / "results_report.html"
    dest.write_text(page, encoding="utf-8")
    print(f"Wrote {dest}  ({dest.stat().st_size/1024:.0f} KB, {len(nav)} models)")
    return dest


if __name__ == "__main__":
    build()
