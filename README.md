# Chromatography Data Analysis

A small, self-contained Python pipeline that simulates a batch of liquid
chromatography (LC) runs, performs automated peak integration and
system-suitability calculations, and trends separation performance over
time (Levey-Jennings / control-chart style) to flag runs that need method
troubleshooting.

> ## ⚠️ Data honesty disclaimer
>
> **All chromatogram data in this project is synthetically generated.**
> `generate_chromatograms.py` uses `numpy`/`scipy` to build simulated
> retention-time-vs-signal traces whose shape, peak count, noise, and
> run-to-run drift are designed to *resemble* the general characteristics
> of real reversed-phase / general LC separations (multi-peak profiles,
> exponentially-tailed peaks, gradual column aging, instrument noise).
>
> **No data is downloaded from any public database, repository, or
> instrument, and no external files are read.** Nothing in this codebase
> claims or implies that real chromatograms were fetched or used. This is
> a portfolio/demo project built to practice the analysis workflow, not a
> scientific study of any real dataset.

## What this is (and isn't)

This project is about **general LC system-suitability analysis and
long-term trending** — the kind of QC work done across many types of
liquid chromatography methods (reversed-phase assays, impurity methods,
etc.), tracking metrics like resolution, tailing factor, theoretical
plates, and purity by area% across a sequence of injections to catch
method/column drift early.

It is a separate, differently-scoped project from `sec-hplc-purity-analysis`,
which focuses specifically on **SEC-HPLC monomer/aggregate/fragment
analysis** for a single method type. This project instead covers
general multi-analyte separations and the **time-series / control-chart
trending** of system-suitability metrics across a run sequence — it does
not use SEC-specific monomer/aggregate framing.

## Pipeline

```
generate_chromatograms.py   -->  data/chromatograms.csv     (simulated raw traces)
peak_integration.py         -->  data/peak_metrics.csv      (per-run metrics)
performance_trending.py     -->  output/trend_data.csv          (metrics + control limits + flags)
                                  output/flagged_runs.csv        (runs needing troubleshooting)
                                  output/performance_trend.png   (Levey-Jennings trend chart)
run_all.py                  -->  runs all of the above, writes output/summary.md
```

### 1. `generate_chromatograms.py`

Simulates **320 LC runs**, each with 4 analyte peaks (one main/target peak
plus 3 flanking impurity-style peaks) built from exponentially modified
Gaussians (EMG) to give realistic peak tailing. Across the sequence of
runs it layers in:

- slow linear + random-walk **retention-time drift** (column/method aging)
- gradual **peak broadening** (loss of theoretical plates over the
  column's working life)
- 10 deliberately injected **"problem" runs** with an abnormal failure
  mode (severe tailing, peak crowding / low resolution, or efficiency
  loss) — standing in for real events like a partial column clog,
  mobile-phase prep error, or temperature excursion
- detector/electronic noise

A fixed random seed (`SEED = 42`) makes the dataset fully reproducible.
Output is one combined long-format CSV (`data/chromatograms.csv`,
`run_id, timestamp, sequence_index, retention_time_min, signal`) rather
than hundreds of separate files.

### 2. `peak_integration.py`

Automated peak detection (`scipy.signal.find_peaks`) and integration
(trapezoidal area between valley boundaries) for every run, computing
standard system-suitability metrics:

- number of peaks detected
- main peak retention time and area
- **purity by area%** of the main peak (area / total area × 100)
- **resolution (Rs)** between every pair of adjacent peaks (min. and avg. reported)
- **USP tailing factor** of the main peak (width at 5% height)
- **theoretical plate count (N)** of the main peak (width at half height)

### 3. `performance_trending.py`

Assembles the per-run metrics into a chronological trend, computes
**Levey-Jennings style control limits** (population mean ± 2SD / ± 3SD)
for resolution, tailing, and plate count, and flags any run that:

- falls outside its 3SD statistical control limit, **or**
- violates a fixed chemistry-based system-suitability threshold
  (Rs < 1.5, tailing > 2.0, or plates < 2000 — typical USP-style minimums)

Writes `output/trend_data.csv` (full data + limits + flags),
`output/flagged_runs.csv` (just the flagged runs and why), and a
3-panel trend plot `output/performance_trend.png`.

### 4. `run_all.py`

Runs all three steps in order, prints a console summary, and writes
`output/summary.md`.

## Setup & usage

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt

python run_all.py
```

Or run each stage individually:

```bash
python generate_chromatograms.py
python peak_integration.py
python performance_trending.py
```

## Results (this run)

Reproducible with the fixed seed (`SEED = 42` in `generate_chromatograms.py`).

| Metric | Value |
|---|---|
| Total chromatograms processed | **320** |
| Mean purity (area%, main peak) | 77.19% |
| Mean min. resolution (Rs) | 6.75 |
| Mean tailing factor (main peak) | 1.04 |
| Mean theoretical plates (main peak) | 6,585 |
| **Runs flagged for method troubleshooting** | **10** (3.1%) |

The trend chart (`output/performance_trend.png`) shows a gradual
downward drift in resolution and theoretical plates over the run
sequence — consistent with simulated column aging — plus 10 sharp
excursions where an injected failure mode (severe tailing, peak
crowding, or efficiency loss) pushed a run outside control limits.
Every flagged run in `output/flagged_runs.csv` corresponds to one of
the runs `generate_chromatograms.py` deliberately perturbed, confirming
the detection logic is catching genuine anomalies rather than noise.

Example flagged runs:

| Run ID | Sequence # | Reason |
|---|---|---|
| RUN_0028 | 28 | excess tailing (1.36); low plate count (2475) |
| RUN_0065 | 65 | low resolution (1.37) |
| RUN_0137 | 137 | low resolution (2.84); low plate count (989) |
| RUN_0242 | 242 | low resolution (3.30); excess tailing (1.80); low plate count (2374) |
| RUN_0317 | 317 | low resolution (3.75) |

(Full list in `output/flagged_runs.csv` / `output/summary.md` after running the pipeline.)

## Project structure

```
chromatography-data-analysis/
├── generate_chromatograms.py
├── peak_integration.py
├── performance_trending.py
├── run_all.py
├── requirements.txt
├── data/
│   ├── chromatograms.csv      (generated)
│   └── peak_metrics.csv       (generated)
├── output/
│   ├── trend_data.csv         (generated)
│   ├── flagged_runs.csv       (generated)
│   ├── performance_trend.png  (generated)
│   └── summary.md             (generated)
└── README.md
```

## Tech stack

`numpy`, `scipy` (signal processing / peak detection), `pandas`
(tabular data), `matplotlib` (Agg backend, chart saved to file).
