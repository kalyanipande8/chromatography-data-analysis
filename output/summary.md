# Chromatography Data Analysis — Pipeline Summary

> **Data note:** all chromatograms analyzed in this run are synthetically generated (see `generate_chromatograms.py` / `README.md`). No real or public LC data was downloaded.

## Run Statistics

| Metric | Value |
|---|---|
| Total chromatograms processed | 320 |
| Mean purity (area%, main peak) | 77.19% |
| Mean min. resolution (Rs) | 6.75 |
| Mean tailing factor (main peak) | 1.04 |
| Mean theoretical plates (main peak) | 6585 |
| Runs flagged for method troubleshooting | 10 |
| Flagged run rate | 3.1% |

## Flagged Runs (require method troubleshooting)

| Run ID | Sequence # | Reason |
|---|---|---|
| RUN_0028 | 28 | excess tailing (1.36); low plate count (2475) |
| RUN_0031 | 31 | excess tailing (1.53) |
| RUN_0065 | 65 | low resolution (1.37) |
| RUN_0137 | 137 | low resolution (2.84); low plate count (989) |
| RUN_0138 | 138 | low resolution (2.62); low plate count (881) |
| RUN_0205 | 205 | low resolution (1.32); low plate count (2109) |
| RUN_0222 | 222 | low resolution (1.40); low plate count (2478) |
| RUN_0242 | 242 | low resolution (3.30); excess tailing (1.80); low plate count (2374) |
| RUN_0272 | 272 | low resolution (3.05); excess tailing (1.74) |
| RUN_0317 | 317 | low resolution (3.75) |

## Output Files

- `data/chromatograms.csv` — raw simulated traces (all runs, long format)
- `data/peak_metrics.csv` — per-run system-suitability metrics
- `output/trend_data.csv` — metrics + control limits + flags, time-ordered
- `output/flagged_runs.csv` — runs requiring troubleshooting
- `output/performance_trend.png` — Levey-Jennings style trend chart
