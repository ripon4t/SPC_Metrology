# SPC Analysis of Blazed-Grating Etch Metrology (Python)

Statistical process control (SPC) of an etched **silicon blazed grating**, built in Python with pandas, NumPy and Matplotlib. The project takes raw metrology measurements (etch depth, period, blaze angle, duty cycle) and answers the questions a process engineer asks after every etch run: *Is the process in control? Is it capable of meeting spec? Which lot, wafer or site needs attention?*

![I-MR chart](charts/etch_depth_imr.png)

---

## Highlights

- **I-MR and X-bar/R control charts** for etch depth, with control limits computed from the data
- **Western Electric rules 1-4** implemented from scratch to flag out-of-control signals
- **Process capability (Cp / Cpk)** for all four grating parameters against spec limits
- **Lot, site and tool comparisons** to separate process shifts from within-wafer non-uniformity
- **Plain-language findings** generated directly from the data, so the summary stays correct when the CSV changes
- Available as a **standalone script** and as an **executed Jupyter notebook**

## The device and the specs

A blazed grating is a sawtooth-profile diffraction grating that concentrates light into a chosen diffraction order. Its performance depends on how tightly the etched profile is held to target.

| Parameter | Column | Target | LSL | USL |
|---|---|---|---|---|
| Etch depth | `etch_depth_nm` | 220 nm | 205 nm | 235 nm |
| Period | `period_nm` | 1000 nm | 995 nm | 1005 nm |
| Blaze angle | `blaze_angle_deg` | 12.5° | 12.0° | 13.0° |
| Duty cycle | `duty_cycle_pct` | 50 % | 47 % | 53 % |

## Dataset

`data/blazed_grating_etch_data.csv` is an example dataset of **125 measurements = 5 lots × 5 wafers × 5 sites**, run on two etch tools (`ETCH-01`, `ETCH-02`). Each wafer is measured at five sites (centre, top, bottom, left, right), and each wafer forms one rational subgroup of size 5.

| Column | Description |
|---|---|
| `date` | Measurement date |
| `lot_id`, `wafer_id` | Lot (`LOT-01`...`LOT-05`) and wafer (`LOT-01-W1`...) identifiers |
| `site` | Measurement site on the wafer |
| `tool_id` | Etch tool used |
| `etch_depth_nm`, `period_nm`, `blaze_angle_deg`, `duty_cycle_pct` | Measured grating parameters |

The data has no missing values and no duplicate rows.

## Methods

1. **Cleaning check:** missing values, duplicates, and the lot / wafer / site / tool structure.
2. **Descriptive statistics:** mean, standard deviation, min and max per parameter, plus etch depth by lot, site and tool.
3. **Process capability:** `Cp = (USL - LSL) / 6σ` and `Cpk = min(Cpu, Cpl)` using the sample standard deviation. Verdict: Cpk ≥ 1.33 capable, 1.00-1.33 marginal, < 1.00 not capable.
4. **I-MR chart (individuals and moving range):** limits `x̄ ± 2.66·MR̄` and MR UCL `3.267·MR̄`, with σ estimated as `MR̄ / 1.128`.
5. **Western Electric rules** on the I chart:
   - Rule 1: one point beyond 3σ
   - Rule 2: 2 of 3 consecutive points beyond 2σ (same side)
   - Rule 3: 4 of 5 consecutive points beyond 1σ (same side)
   - Rule 4: 8 consecutive points on the same side of the centreline
6. **X-bar / R chart by wafer:** subgroup size 5, constants `A2 = 0.577`, `D3 = 0`, `D4 = 2.114`.
7. **Out-of-spec, site-uniformity and lot-trend checks.**

## Results

### Etch depth: summary

| Metric | Value |
|---|---|
| Mean ± std | 220.26 ± 3.84 nm (target 220 nm) |
| Cp / Cpk | 1.30 / 1.28 (marginal) |
| I chart limits | LCL 211.63 nm, UCL 228.89 nm |
| MR chart | MR̄ = 3.24 nm, UCL = 10.60 nm |
| X-bar chart limits | LCL 216.39 nm, UCL 224.13 nm (CL 220.26 nm) |
| R chart | R̄ = 6.71 nm, UCL = 14.19 nm |
| Out-of-spec readings | 1 of 125 |

### Capability of all four parameters

| Parameter | Mean | Std | Cp | Cpk | Verdict |
|---|---|---|---|---|---|
| Etch depth (nm) | 220.26 | 3.84 | 1.30 | 1.28 | marginal |
| Period (nm) | 999.86 | 1.42 | 1.17 | 1.14 | marginal |
| Blaze angle (°) | 12.51 | 0.15 | 1.15 | 1.14 | marginal |
| Duty cycle (%) | 50.04 | 0.77 | 1.31 | 1.29 | marginal |

### Findings

1. **The process is centred but only marginally capable.** The mean sits on target, but Cpk is just below the 1.33 threshold for every parameter, so there is little margin for drift.
2. **One special cause: `LOT-02-W3`, right site, 198.0 nm.** This reading is below the 205 nm lower spec, violates Rule 1 and the MR chart, and gives that wafer the only R-chart violation (range 23.2 nm). It was measured on `ETCH-02`. Recommended action: hold the wafer for review and check the edge / chuck condition on that tool.
3. **`LOT-04` runs high.** Its mean is 224.2 nm versus 220.3 nm overall, and three of its wafers (`W1`, `W4`, `W5`) fall above the X-bar upper limit. Rules 2, 3 and 4 all fire in this lot, which indicates a sustained process shift rather than random noise. Recommended action: check chamber condition and seasoning after Lot 3.
4. **Edge sites etch shallower than the centre** by about 2.8 nm on average (left and right sites versus centre), which is typical radial non-uniformity. Worth watching if the spec tightens.
5. **Period, blaze angle and duty cycle** all stay inside spec, although their Cpk values (1.14-1.29) show modest margin.

| Control charts | Capability and distribution |
|---|---|
| ![X-bar / R chart](charts/etch_depth_xbar_r.png) | ![Capability histogram](charts/etch_depth_capability.png) |

![Etch depth by lot and by site](charts/etch_depth_by_lot_site.png)

## SEM of the etched grating

Representative scanning electron micrographs of the silicon blazed grating (period 1000 nm, blaze angle 12.5°, etch depth 220 nm, duty cycle 50 %).

| Top-down | Tilted (45°) | Cross-section |
|---|---|---|
| ![Top-down SEM](sem/sem_topdown.png) | ![Tilted SEM](sem/sem_tilted_45deg.png) | ![Cross-section SEM](sem/sem_cross_section.png) |

## Repository structure

```
SPC-Blazed-Grating-Etch/
├── README.md
├── spc_analysis.py                  # full analysis as a script
├── SPC.ipynb                        # same analysis, executed notebook
├── requirements.txt
├── data/
│   └── blazed_grating_etch_data.csv # 125 measurements
├── charts/                          # generated SPC charts
│   ├── etch_depth_imr.png
│   ├── etch_depth_xbar_r.png
│   ├── etch_depth_capability.png
│   └── etch_depth_by_lot_site.png
└── sem/                             # SEM images of the grating
```

## How to run

```bash
git clone https://github.com/ripon4t/SPC-Blazed-Grating-Etch.git
cd SPC-Blazed-Grating-Etch
pip install -r requirements.txt

python3 spc_analysis.py        # prints the analysis and regenerates charts/
jupyter notebook SPC.ipynb     # or explore it interactively
```

Run both from the repository root. To analyse your own data, replace `data/blazed_grating_etch_data.csv` with a file that has the same columns and adjust the `SPECS` dictionary at the top of the script.

## Tech stack

Python · pandas · NumPy · Matplotlib · Jupyter

## Author

**Ripon Kumar Dey, PhD**: nanofabrication and quantum photonics scientist, Greater Vancouver, BC.
🌐 [ripondey.ca](https://ripondey.ca/) · 🔗 [LinkedIn](https://www.linkedin.com/in/ripon-kumar-dey-phd-6b0960b/) · 💻 [GitHub](https://github.com/ripon4t)
