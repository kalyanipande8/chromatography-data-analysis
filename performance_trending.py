"""
performance_trending.py

Builds a time-ordered trend of system-suitability metrics across all
processed LC runs (Levey-Jennings / control-chart style) and flags runs
that fall outside statistical control limits, i.e. runs that would trigger
method troubleshooting in a real LC-QC operation.

Control limits are computed from the run population's mean and standard
deviation (mean +/- 2SD = warning, mean +/- 3SD = action limit), combined
with fixed chromatographic-science thresholds (USP-style) for resolution
and tailing so that flags are chemically meaningful, not just statistical
outliers.

Input:  data/peak_metrics.csv (from peak_integration.py)
Output: output/trend_data.csv, output/flagged_runs.csv, output/performance_trend.png
"""

import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(BASE_DIR, "data")
OUT_DIR = os.path.join(BASE_DIR, "output")
IN_CSV = os.path.join(DATA_DIR, "peak_metrics.csv")
TREND_CSV = os.path.join(OUT_DIR, "trend_data.csv")
FLAGGED_CSV = os.path.join(OUT_DIR, "flagged_runs.csv")
PLOT_PNG = os.path.join(OUT_DIR, "performance_trend.png")

# Chemistry-based minimum acceptance thresholds (typical USP system-suitability style)
MIN_RESOLUTION = 1.5
MAX_TAILING = 2.0
MIN_PLATES = 2000


def control_limits(series):
    mean = series.mean()
    sd = series.std()
    return mean, sd, mean - 2 * sd, mean + 2 * sd, mean - 3 * sd, mean + 3 * sd


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    df = pd.read_csv(IN_CSV, parse_dates=["timestamp"]).sort_values("sequence_index").reset_index(drop=True)

    metrics = ["purity_pct", "min_resolution", "tailing_factor_main", "theoretical_plates_main"]
    limits = {m: control_limits(df[m].dropna()) for m in metrics}

    for m in metrics:
        mean, sd, lcl2, ucl2, lcl3, ucl3 = limits[m]
        df[f"{m}_mean"] = mean
        df[f"{m}_lcl3"] = lcl3
        df[f"{m}_ucl3"] = ucl3

    # Flagging logic: statistical (3SD, Levey-Jennings action limit) OR
    # chemistry-based hard threshold violation -> requires troubleshooting
    reasons = []
    flags = []
    for _, row in df.iterrows():
        run_reasons = []
        if row["min_resolution"] < MIN_RESOLUTION or row["min_resolution"] < limits["min_resolution"][4]:
            run_reasons.append(f"low resolution ({row['min_resolution']:.2f})")
        if row["tailing_factor_main"] > MAX_TAILING or row["tailing_factor_main"] > limits["tailing_factor_main"][5]:
            run_reasons.append(f"excess tailing ({row['tailing_factor_main']:.2f})")
        if row["theoretical_plates_main"] < MIN_PLATES or row["theoretical_plates_main"] < limits["theoretical_plates_main"][4]:
            run_reasons.append(f"low plate count ({row['theoretical_plates_main']:.0f})")
        flags.append(len(run_reasons) > 0)
        reasons.append("; ".join(run_reasons))

    df["flagged"] = flags
    df["flag_reason"] = reasons

    df.to_csv(TREND_CSV, index=False)

    flagged_df = df[df["flagged"]][
        ["run_id", "timestamp", "sequence_index", "min_resolution",
         "tailing_factor_main", "theoretical_plates_main", "purity_pct", "flag_reason"]
    ]
    flagged_df.to_csv(FLAGGED_CSV, index=False)

    # ---- Plot: Levey-Jennings style trend for the two most diagnostic metrics ----
    fig, axes = plt.subplots(3, 1, figsize=(11, 10), sharex=True)

    plot_specs = [
        ("min_resolution", "Min. Resolution (Rs)", axes[0]),
        ("tailing_factor_main", "Tailing Factor (main peak)", axes[1]),
        ("theoretical_plates_main", "Theoretical Plates (main peak)", axes[2]),
    ]

    flagged_mask = df["flagged"]

    for metric, label, ax in plot_specs:
        mean, sd, lcl2, ucl2, lcl3, ucl3 = limits[metric]
        ax.plot(df["sequence_index"], df[metric], color="#3b6ea5", linewidth=1, alpha=0.8, zorder=1)
        ax.scatter(df.loc[~flagged_mask, "sequence_index"], df.loc[~flagged_mask, metric],
                   s=14, color="#3b6ea5", zorder=2, label="in control")
        ax.scatter(df.loc[flagged_mask, "sequence_index"], df.loc[flagged_mask, metric],
                   s=36, color="#c0392b", zorder=3, marker="x", label="flagged")
        ax.axhline(mean, color="gray", linestyle="-", linewidth=1, label="mean")
        ax.axhline(ucl2, color="orange", linestyle="--", linewidth=0.8, label="+/-2SD")
        ax.axhline(lcl2, color="orange", linestyle="--", linewidth=0.8)
        ax.axhline(ucl3, color="#c0392b", linestyle=":", linewidth=0.8, label="+/-3SD")
        ax.axhline(lcl3, color="#c0392b", linestyle=":", linewidth=0.8)
        ax.set_ylabel(label)
        ax.legend(loc="upper left", fontsize=7, ncol=5, frameon=False)

    axes[-1].set_xlabel("Run sequence index (chronological)")
    fig.suptitle("LC System-Suitability Performance Trend (Levey-Jennings style)", fontsize=13)
    fig.tight_layout(rect=[0, 0, 1, 0.97])
    fig.savefig(PLOT_PNG, dpi=150)
    plt.close(fig)

    print(f"Wrote trend data -> {TREND_CSV}")
    print(f"Wrote flagged runs -> {FLAGGED_CSV} ({len(flagged_df)} runs flagged)")
    print(f"Wrote trend plot -> {PLOT_PNG}")


if __name__ == "__main__":
    main()
