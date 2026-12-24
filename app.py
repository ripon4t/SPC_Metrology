"""Vercel entrypoint for spc-metrology.

Fixes: "No python entrypoint found" — Vercel needs app.py (or index.py /
main.py / wsgi.py ...) at the repo root. A notebook (.ipynb) or a script
named spc_analysis.py is not an entrypoint, and Vercel cannot run a notebook.

Pure standard library (no pandas/matplotlib), so no requirements.txt needed.
Reads blazed_grating_etch_data.csv from the repo root if present and renders
mean/std/Cp/Cpk per parameter plus an etch-depth individuals chart (SVG).
If the CSV is missing, the page says so instead of crashing.
"""
import csv
import html
import statistics
from pathlib import Path

HERE = Path(__file__).resolve().parent
CSV = HERE / "data" / "blazed_grating_etch_data.csv"
if not CSV.exists():
    CSV = HERE / "blazed_grating_etch_data.csv"

SPECS = {
    "etch_depth_nm": (220.0, 205.0, 235.0, "nm"),
    "period_nm": (1000.0, 995.0, 1005.0, "nm"),
    "blaze_angle_deg": (12.5, 12.0, 13.0, "deg"),
    "duty_cycle_pct": (50.0, 47.0, 53.0, "%"),
}


def capability(values, lsl, usl):
    mu, sigma = statistics.mean(values), statistics.stdev(values)
    cp = (usl - lsl) / (6 * sigma)
    cpk = min((usl - mu) / (3 * sigma), (mu - lsl) / (3 * sigma))
    return mu, sigma, cp, cpk


def ichart_svg(values, lsl, usl, width=900, height=260):
    mu = statistics.mean(values)
    mr = statistics.mean(abs(b - a) for a, b in zip(values, values[1:]))
    sigma = mr / 1.128  # d2 for subgroup size 2
    ucl, lcl = mu + 3 * sigma, mu - 3 * sigma
    lo, hi = min(min(values), lcl, lsl), max(max(values), ucl, usl)
    pad = (hi - lo) * 0.08 or 1
    lo, hi = lo - pad, hi + pad
    x = lambda i: 40 + i * (width - 60) / max(len(values) - 1, 1)
    y = lambda v: height - 30 - (v - lo) * (height - 60) / (hi - lo)
    pts = " ".join(f"{x(i):.1f},{y(v):.1f}" for i, v in enumerate(values))
    lines = ""
    for val, colour, label in [(ucl, "#c0392b", "UCL"), (mu, "#2471a3", "mean"),
                               (lcl, "#c0392b", "LCL"), (usl, "#888", "USL"),
                               (lsl, "#888", "LSL")]:
        dash = ' stroke-dasharray="5,4"' if label in ("USL", "LSL") else ""
        lines += (f'<line x1="40" x2="{width-20}" y1="{y(val):.1f}" y2="{y(val):.1f}" '
                  f'stroke="{colour}"{dash}/><text x="2" y="{y(val)+4:.1f}" '
                  f'font-size="11" fill="{colour}">{label}</text>')
    dots = "".join(
        f'<circle cx="{x(i):.1f}" cy="{y(v):.1f}" r="2.5" '
        f'fill="{"#c0392b" if v > ucl or v < lcl else "#2471a3"}"/>'
        for i, v in enumerate(values))
    return (f'<svg viewBox="0 0 {width} {height}" style="width:100%;height:auto">'
            f'{lines}<polyline points="{pts}" fill="none" stroke="#2471a3"/>{dots}</svg>')


def render():
    if not CSV.exists():
        body = ("<p><b>blazed_grating_etch_data.csv not found in the repo root.</b> "
                "Upload it next to app.py and redeploy.</p>")
        return page(body)
    with CSV.open(newline="") as f:
        rows = list(csv.DictReader(f))
    table = ("<table><tr><th>Parameter</th><th>Mean</th><th>Std</th>"
             "<th>Spec</th><th>Cp</th><th>Cpk</th><th>Verdict</th></tr>")
    for col, (target, lsl, usl, unit) in SPECS.items():
        vals = [float(r[col]) for r in rows if r.get(col)]
        mu, sigma, cp, cpk = capability(vals, lsl, usl)
        verdict = "capable" if cpk >= 1.33 else ("marginal" if cpk >= 1.0 else "NOT capable")
        table += (f"<tr><td>{html.escape(col)}</td><td>{mu:.2f} {unit}</td>"
                  f"<td>{sigma:.2f}</td><td>{lsl}–{usl}</td><td>{cp:.2f}</td>"
                  f"<td>{cpk:.2f}</td><td>{verdict}</td></tr>")
    table += "</table>"
    etch = [float(r["etch_depth_nm"]) for r in rows]
    body = (f"<p>{len(rows)} measurements. Synthetic blazed-grating etch data "
            f"(typical values, not real fab measurements).</p>{table}"
            f"<h2>Etch depth — individuals chart</h2>"
            f"{ichart_svg(etch, *SPECS['etch_depth_nm'][1:3])}")
    return page(body)


def page(body):
    return ("<!doctype html><html><head><meta charset='utf-8'>"
            "<meta name='viewport' content='width=device-width,initial-scale=1'>"
            "<title>SPC Metrology</title><style>body{font-family:system-ui;"
            "margin:2rem auto;max-width:960px;padding:0 1rem}table{border-collapse:"
            "collapse}td,th{border:1px solid #ccc;padding:.4rem .7rem;text-align:left}"
            "</style></head><body><h1>SPC Analysis — Blazed-Grating Etch Metrology</h1>"
            f"{body}</body></html>")


def app(environ, start_response):
    data = render().encode()
    start_response("200 OK", [("Content-Type", "text/html; charset=utf-8"),
                              ("Content-Length", str(len(data)))])
    return [data]


if __name__ == "__main__":
    from wsgiref.simple_server import make_server
    make_server("", 8000, app).serve_forever()
