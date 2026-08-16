"""
run_all.py

Orchestrates the full chromatography-data-analysis pipeline:
  1. generate_chromatograms.py  -> data/chromatograms.csv (simulated data)
  2. peak_integration.py        -> data/peak_metrics.csv
  3. performance_trending.py    -> output/trend_data.csv, output/flagged_runs.csv,
                                    output/performance_trend.png

Prints a console summary and writes output/summary.md.

Reminder: all chromatogram data used here is SYNTHETICALLY GENERATED
(see generate_chromatograms.py docstring / README.md). No public or real
instrument data is downloaded or read anywhere in this pipeline.
"""

import os
import subprocess
import sys
import pandas as pd

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
OUT_DIR = os.path.join(BASE_DIR, "output")
DATA_DIR = os.path.join(BASE_DIR, "data")


def run_step(script_name):
    print(f"\n{'=' * 70}\nRunning {script_name}\n{'=' * 70}")
    subprocess.run([sys.executable, os.path.join(BASE_DIR, script_name)], check=True)


def main():
    os.makedirs(OUT_DIR, exist_ok=True)

    run_step("generate_chromatograms.py")
    run_step("peak_integration.py")
    run_step("performance_trending.py")

    trend = pd.read_csv(os.path.join(OUT_DIR, "trend_data.csv"))
    flagged = pd.read_csv(os.path.join(OUT_DIR, "flagged_runs.csv"))

    n_total = len(trend)
    n_flagged = len(flagged)

    stats = {
        "Total chromatograms processed": n_total,
        "Mean purity (area%, main peak)": f"{trend['purity_pct'].mean():.2f}%",
        "Mean min. resolution (Rs)": f"{trend['min_resolution'].mean():.2f}",
        "Mean tailing factor (main peak)": f"{trend['tailing_factor_main'].mean():.2f}",
        "Mean theoretical plates (main peak)": f"{trend['theoretical_plates_main'].mean():.0f}",
        "Runs flagged for method troubleshooting": n_flagged,
        "Flagged run rate": f"{100 * n_flagged / n_total:.1f}%",
    }

    print(f"\n{'=' * 70}\nPIPELINE SUMMARY\n{'=' * 70}")
    for k, v in stats.items():
        print(f"{k:45s}: {v}")

    summary_path = os.path.join(OUT_DIR, "summary.md")
    with open(summary_path, "w") as f:
        f.write("# Chromatography Data Analysis — Pipeline Summary\n\n")
        f.write(
            "> **Data note:** all chromatograms analyzed in this run are "
            "synthetically generated (see `generate_chromatograms.py` / "
            "`README.md`). No real or public LC data was downloaded.\n\n"
        )
        f.write("## Run Statistics\n\n")
        f.write("| Metric | Value |\n|---|---|\n")
        for k, v in stats.items():
            f.write(f"| {k} | {v} |\n")

        f.write("\n## Flagged Runs (require method troubleshooting)\n\n")
        f.write("| Run ID | Sequence # | Reason |\n|---|---|---|\n")
        for _, row in flagged.iterrows():
            f.write(f"| {row['run_id']} | {row['sequence_index']} | {row['flag_reason']} |\n")

        f.write("\n## Output Files\n\n")
        f.write("- `data/chromatograms.csv` — raw simulated traces (all runs, long format)\n")
        f.write("- `data/peak_metrics.csv` — per-run system-suitability metrics\n")
        f.write("- `output/trend_data.csv` — metrics + control limits + flags, time-ordered\n")
        f.write("- `output/flagged_runs.csv` — runs requiring troubleshooting\n")
        f.write("- `output/performance_trend.png` — Levey-Jennings style trend chart\n")

    print(f"\nWrote summary -> {summary_path}")


if __name__ == "__main__":
    main()
