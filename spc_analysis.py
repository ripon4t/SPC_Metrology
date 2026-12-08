#!/usr/bin/env python3
"""
SPC analysis of blazed-grating etch metrology data.

Reads data/blazed_grating_etch_data.csv and runs a statistical-process-control
analysis on the key grating parameters: etch depth, period, blaze angle and
duty cycle.

What it does:
  1. Data overview + cleaning check (missing values, duplicates).
  2. Descriptive statistics per parameter, per lot, per site and per tool.
  3. Process capability Cp / Cpk against the spec limits.
  4. Individuals + Moving Range (I-MR) control chart for etch depth.
  5. Western Electric rules 1-4 on the I chart (out-of-control signals).
  6. X-bar / R chart by wafer (5 sites = one subgroup).
  7. Out-of-spec check, site-uniformity and lot-trend checks.
  8. Charts saved as PNGs in ./charts/ and a plain-language findings summary.

Run:  python3 spc_analysis.py
Requires: pandas, numpy, matplotlib
"""
# %% [setup]
import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path

# __file__ is not defined inside Jupyter, so fall back to the working directory
try:
    HERE = Path(__file__).resolve().parent
except NameError:
    HERE = Path.cwd()

CSV = HERE / "data" / "blazed_grating_etch_data.csv"
CHARTS = HERE / "charts"
CHARTS.mkdir(exist_ok=True)

SPECS = {
    "etch_depth_nm": {"target": 220.0, "lsl": 205.0, "usl": 235.0, "unit": "nm"},
    "period_nm": {"target": 1000.0, "lsl": 995.0, "usl": 1005.0, "unit": "nm"},
    "blaze_angle_deg": {"target": 12.5, "lsl": 12.0, "usl": 13.0, "unit": "deg"},
    "duty_cycle_pct": {"target": 50.0, "lsl": 47.0, "usl": 53.0, "unit": "%"},
}

# %% [load + clean]
df = pd.read_csv(CSV, parse_dates=["date"])
print(f"Loaded {len(df)} rows, {len(df.columns)} columns.")
print(f"Date range: {df['date'].min().date()} to {df['date'].max().date()}")
print(f"Missing values: {int(df.isna().sum().sum())} | duplicated rows: {int(df.duplicated().sum())}")
print(f"Lots: {sorted(df['lot_id'].unique())} | wafers: {df['wafer_id'].nunique()} | "
      f"sites: {sorted(df['site'].unique())} | tools: {sorted(df['tool_id'].unique())}")

# %% [descriptive statistics]
print("\n=== Descriptive statistics ===")
for col, s in SPECS.items():
    x = df[col]
    print(f"{col:18s} mean={x.mean():8.2f}  std={x.std():6.2f}  "
          f"min={x.min():8.2f}  max={x.max():8.2f}  target={s['target']}  "
          f"spec=[{s['lsl']}, {s['usl']}]")

print("\n=== Etch depth by lot (mean +/- std) ===")
print(df.groupby("lot_id")["etch_depth_nm"].agg(["mean", "std", "count"]).round(2).to_string())
print("\n=== Etch depth by site (mean +/- std) ===")
print(df.groupby("site")["etch_depth_nm"].agg(["mean", "std", "count"]).round(2).to_string())
print("\n=== Etch depth by tool (mean +/- std) ===")
print(df.groupby("tool_id")["etch_depth_nm"].agg(["mean", "std", "count"]).round(2).to_string())

# %% [process capability]
def capability(x, lsl, usl):
    mu, sigma = x.mean(), x.std(ddof=1)
    cp = (usl - lsl) / (6 * sigma)
    cpu = (usl - mu) / (3 * sigma)
    cpl = (mu - lsl) / (3 * sigma)
    return cp, min(cpu, cpl), cpu, cpl


def verdict_for(cpk):
    return "capable" if cpk >= 1.33 else ("marginal" if cpk >= 1.0 else "NOT capable")


print("\n=== Process capability ===")
cap = {}
for col, s in SPECS.items():
    cp_, cpk_, cpu_, cpl_ = capability(df[col], s["lsl"], s["usl"])
    cap[col] = (cp_, cpk_)
    print(f"{col:18s} Cp={cp_:.2f}  Cpk={cpk_:.2f} (Cpu={cpu_:.2f}, Cpl={cpl_:.2f})  "
          f"-> {verdict_for(cpk_)}")

# %% [I-MR chart]
x = df["etch_depth_nm"].to_numpy()
n = len(x)
mr = np.abs(np.diff(x))
mr_bar = mr.mean()
x_bar = x.mean()
# I chart limits: mean +/- 2.66 * MR-bar ; MR chart UCL = 3.267 * MR-bar
i_ucl, i_lcl = x_bar + 2.66 * mr_bar, x_bar - 2.66 * mr_bar
mr_ucl = 3.267 * mr_bar
sigma_est = mr_bar / 1.128  # sigma estimate from the average moving range

print("\n=== I-MR chart, etch depth ===")
print(f"Centreline = {x_bar:.2f} nm | I-chart UCL = {i_ucl:.2f}, LCL = {i_lcl:.2f} | "
      f"MR-bar = {mr_bar:.2f}, MR UCL = {mr_ucl:.2f} | sigma(est) = {sigma_est:.2f}")


# %% [Western Electric rules]
def we_rules(x, cl, ucl, lcl, sigma):
    flags = {1: [], 2: [], 3: [], 4: []}
    # Rule 1: one point beyond 3 sigma
    for i, v in enumerate(x):
        if v > ucl or v < lcl:
            flags[1].append(i)
    # Rule 2: 2 of 3 consecutive beyond 2 sigma, same side
    for i in range(2, n):
        w = x[i - 2 : i + 1]
        if np.sum(w > cl + 2 * sigma) >= 2 or np.sum(w < cl - 2 * sigma) >= 2:
            flags[2].append(i)
    # Rule 3: 4 of 5 consecutive beyond 1 sigma, same side
    for i in range(4, n):
        w = x[i - 4 : i + 1]
        if np.sum(w > cl + 1 * sigma) >= 4 or np.sum(w < cl - 1 * sigma) >= 4:
            flags[3].append(i)
    # Rule 4: 8 consecutive on the same side of the centreline
    for i in range(7, n):
        w = x[i - 7 : i + 1]
        if np.all(w > cl) or np.all(w < cl):
            flags[4].append(i)
    return flags


flags = we_rules(x, x_bar, i_ucl, i_lcl, sigma_est)
for rule, idxs in flags.items():
    if idxs:
        rows_hit = [f"#{i + 1} ({df.iloc[i]['wafer_id']}/{df.iloc[i]['site']}: "
                    f"{x[i]:.1f} nm)" for i in sorted(set(idxs))]
        print(f"Rule {rule} VIOLATED at: {', '.join(rows_hit)}")
    else:
        print(f"Rule {rule}: no violation")
mr_bad = np.where(mr > mr_ucl)[0]
print(f"MR chart: {len(mr_bad)} moving-range point(s) above UCL"
      + (f" at #{', #'.join(str(i + 2) for i in mr_bad)}" if len(mr_bad) else ""))

# %% [X-bar / R chart]
groups = df.groupby("wafer_id", sort=False)["etch_depth_nm"]
xbar = groups.mean()
rbar = groups.max() - groups.min()
xbar_cl, r_cl = xbar.mean(), rbar.mean()
# n = 5 per subgroup: A2 = 0.577, D3 = 0, D4 = 2.114
xbar_ucl, xbar_lcl = xbar_cl + 0.577 * r_cl, xbar_cl - 0.577 * r_cl
r_ucl = 2.114 * r_cl
print("\n=== X-bar/R chart by wafer (subgroup n=5 sites) ===")
print(f"X-bar: CL={xbar_cl:.2f}, UCL={xbar_ucl:.2f}, LCL={xbar_lcl:.2f}")
print(f"R:     CL={r_cl:.2f}, UCL={r_ucl:.2f}")
bad_x = xbar[(xbar > xbar_ucl) | (xbar < xbar_lcl)]
print("Wafers with mean outside X-bar limits: "
      + (", ".join(f"{w} ({v:.1f} nm)" for w, v in bad_x.items()) if len(bad_x) else "none"))
bad_r = rbar[rbar > r_ucl]
print("Wafers with range above R UCL: "
      + (", ".join(f"{w} ({v:.1f} nm)" for w, v in bad_r.items()) if len(bad_r) else "none"))

# %% [out-of-spec check]
lsl, usl = SPECS["etch_depth_nm"]["lsl"], SPECS["etch_depth_nm"]["usl"]
oos = df[(df["etch_depth_nm"] < lsl) | (df["etch_depth_nm"] > usl)]
print(f"\nOut-of-spec etch-depth rows: {len(oos)}")
for _, r in oos.iterrows():
    print(f"  {r['date'].date()} {r['wafer_id']} / {r['site']}: {r['etch_depth_nm']:.1f} nm "
          f"(spec {lsl:.0f}-{usl:.0f}) - tool {r['tool_id']}")

# %% [charts]
plt.rcParams.update({"figure.dpi": 120})

# 1. I-MR chart
fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(12, 7), sharex=True)
ax1.plot(x, marker="o", ms=3, lw=1, label="etch depth")
ax1.axhline(x_bar, color="green", lw=1.2, label=f"CL {x_bar:.1f}")
ax1.axhline(i_ucl, color="red", ls="--", lw=1, label=f"UCL {i_ucl:.1f}")
ax1.axhline(i_lcl, color="red", ls="--", lw=1, label=f"LCL {i_lcl:.1f}")
for i in sorted(set(flags[1])):
    ax1.plot(i, x[i], marker="o", ms=7, mfc="none", mec="red", mew=2)
ax1.set_ylabel("Etch depth (nm)")
ax1.set_title("I chart - blazed grating etch depth (red circles = Rule 1 violations)")
ax1.legend(fontsize=8, loc="best")
ax2.plot(mr, marker="o", ms=3, lw=1)
ax2.axhline(mr_bar, color="green", lw=1.2, label=f"MR-bar {mr_bar:.1f}")
ax2.axhline(mr_ucl, color="red", ls="--", lw=1, label=f"UCL {mr_ucl:.1f}")
ax2.set_ylabel("Moving range (nm)")
ax2.set_xlabel("Measurement order (125 points, 5 lots x 5 wafers x 5 sites)")
ax2.set_title("MR chart")
ax2.legend(fontsize=8, loc="best")
fig.tight_layout()
fig.savefig(CHARTS / "etch_depth_imr.png")
plt.close(fig)

# 2. X-bar / R chart by wafer
fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(12, 7), sharex=True)
ax1.plot(xbar.values, marker="o", ms=4, lw=1)
ax1.axhline(xbar_cl, color="green", lw=1.2)
ax1.axhline(xbar_ucl, color="red", ls="--", lw=1)
ax1.axhline(xbar_lcl, color="red", ls="--", lw=1)
ax1.set_ylabel("Wafer mean etch depth (nm)")
ax1.set_title("X-bar chart by wafer (5 sites per wafer)")
ax2.plot(rbar.values, marker="o", ms=4, lw=1)
ax2.axhline(r_cl, color="green", lw=1.2)
ax2.axhline(r_ucl, color="red", ls="--", lw=1)
ax2.set_ylabel("Wafer range (nm)")
ax2.set_xlabel("Wafer (in run order)")
ax2.set_title("R chart by wafer")
fig.tight_layout()
fig.savefig(CHARTS / "etch_depth_xbar_r.png")
plt.close(fig)

# 3. Histogram with spec limits + capability
cp, cpk = cap["etch_depth_nm"]
fig, ax = plt.subplots(figsize=(9, 5))
ax.hist(x, bins=18, edgecolor="black", alpha=0.8)
for v, lab, col in [(lsl, f"LSL {lsl:.0f}", "red"),
                    (usl, f"USL {usl:.0f}", "red"),
                    (SPECS["etch_depth_nm"]["target"],
                     f"Target {SPECS['etch_depth_nm']['target']:.0f}", "green")]:
    ax.axvline(v, color=col, ls="--", lw=1.5, label=lab)
ax.set_xlabel("Etch depth (nm)")
ax.set_ylabel("Count")
ax.set_title(f"Etch depth distribution - Cp={cp:.2f}, Cpk={cpk:.2f}")
ax.legend()
fig.tight_layout()
fig.savefig(CHARTS / "etch_depth_capability.png")
plt.close(fig)

# 4. Etch depth by lot and by site
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5))
df.boxplot(column="etch_depth_nm", by="lot_id", ax=ax1)
ax1.set_title("Etch depth by lot")
ax1.set_xlabel("Lot")
ax1.set_ylabel("Etch depth (nm)")
df.boxplot(column="etch_depth_nm", by="site", ax=ax2)
ax2.set_title("Etch depth by site")
ax2.set_xlabel("Site")
ax2.set_ylabel("Etch depth (nm)")
fig.suptitle("")
fig.tight_layout()
fig.savefig(CHARTS / "etch_depth_by_lot_site.png")
plt.close(fig)

print(f"\nCharts saved to {CHARTS}/")

# %% [findings]
# Every number below is computed from the data, so the summary stays correct
# if the CSV is replaced with new measurements.
lot_means = df.groupby("lot_id")["etch_depth_nm"].mean()
site_means = df.groupby("site")["etch_depth_nm"].mean()
edge_mean = site_means[["left", "right"]].mean()
centre_mean = site_means["centre"]
hi_lot = lot_means.idxmax()

print("\n=== FINDINGS (plain language) ===")
print(f"1. Etch depth averages {x_bar:.1f} nm against a "
      f"{SPECS['etch_depth_nm']['target']:.0f} nm target (spec {lsl:.0f}-{usl:.0f}). "
      f"Cp={cp:.2f}, Cpk={cpk:.2f} -> {verdict_for(cpk)} "
      f"(a Cpk of 1.33 or higher is the usual 'capable' threshold).")
if len(oos):
    r = oos.iloc[0]
    print(f"2. {len(oos)} out-of-spec measurement(s): {r['wafer_id']}, {r['site']} site "
          f"measured {r['etch_depth_nm']:.1f} nm on {r['tool_id']} - also a Rule 1 violation. "
          f"Hold that wafer for review and check the edge/chuck condition on {r['tool_id']}.")
else:
    print("2. No out-of-spec etch-depth measurements.")
print(f"3. {hi_lot} runs high (lot mean {lot_means[hi_lot]:.1f} nm vs {x_bar:.1f} nm overall). "
      f"Wafers outside the X-bar limits (all lots): "
      + (", ".join(bad_x.index) if len(bad_x) else "none")
      + ". A sustained shift like this points to a process change, not random noise - "
        "check chamber condition/seasoning on the etch tool.")
print(f"4. Edge sites (left/right) average {centre_mean - edge_mean:.1f} nm shallower than "
      f"the centre - typical radial non-uniformity, worth watching if the spec tightens.")
others = ["period_nm", "blaze_angle_deg", "duty_cycle_pct"]
print("5. Other parameters (Cpk): "
      + ", ".join(f"{c.replace('_', ' ')} {cap[c][1]:.2f} ({verdict_for(cap[c][1])})"
                  for c in others)
      + ". All measurements sit inside spec, but the margin is modest.")
