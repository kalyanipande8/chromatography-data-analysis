"""
generate_chromatograms.py

Generates SIMULATED liquid chromatography (LC) run data.

IMPORTANT — DATA HONESTY NOTE:
All chromatograms produced by this script are synthetically generated with
numpy/scipy using parameters chosen to *resemble* the general shape and
run-to-run variability seen in public reversed-phase / general LC datasets
(multi-peak separations, gradual retention-time drift, band broadening,
peak tailing changes). No external files are downloaded and no real
instrument or public database data is read. This is a synthetic dataset
built for portfolio/demo purposes only.

Each simulated "run" represents one injection on an LC system, with 4
analyte peaks eluting at approximately consistent relative retention times.
Across the sequence of runs (which stands in for a chronological sequence
of injections over weeks/months), several instrument-realistic effects are
layered in:
  - slow linear + random-walk drift in retention time (column/method aging)
  - gradual peak broadening (loss of theoretical plates over the column's
    life)
  - a handful of injected "problem" runs with abnormal tailing/resolution,
    representing real events that would prompt method troubleshooting
    (e.g., partial column clogging, mobile-phase prep error, temperature
    excursion)

Output: data/chromatograms.csv (long format: run_id, timestamp,
retention_time_min, signal)
"""

import numpy as np
import pandas as pd
import os
from datetime import datetime, timedelta

# ---------------------------------------------------------------------------
# Config
# ---------------------------------------------------------------------------
SEED = 42
N_RUNS = 320
N_POINTS = 601  # retention time axis resolution
RT_MIN, RT_MAX = 0.0, 15.0  # minutes

# Nominal (run 0) relative retention times and characteristics for 4 analyte peaks
# Peak 0 = main/target analyte (largest, used for purity calc)
PEAK_NAMES = ["Peak_A_impurity", "Peak_B_main", "Peak_C_impurity", "Peak_D_impurity"]
NOMINAL_RT = np.array([3.2, 5.0, 7.6, 10.4])          # minutes
NOMINAL_HEIGHT = np.array([8.0, 100.0, 6.0, 4.5])      # arbitrary signal units
NOMINAL_WIDTH = np.array([0.045, 0.050, 0.060, 0.070])  # base sigma (min), grows with plate loss
NOMINAL_TAU = np.array([0.02, 0.02, 0.03, 0.03])       # EMG tailing constant (min)

MAIN_PEAK_IDX = 1  # index of Peak_B_main within the 4 peaks

# Indices (0-based run sequence) deliberately given anomalous behavior,
# simulating real troubleshooting events. Chosen with the seeded RNG below.
N_PROBLEM_RUNS = 10

OUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
OUT_CSV = os.path.join(OUT_DIR, "chromatograms.csv")


def emg_peak(t, height, center, sigma, tau):
    """Exponentially modified Gaussian peak (models realistic LC peak tailing).

    Uses the standard EMG formulation; falls back gracefully for tau -> 0.
    """
    from scipy.special import erfc

    if tau <= 1e-6:
        return height * np.exp(-0.5 * ((t - center) / sigma) ** 2)

    lam = 1.0 / tau
    arg = lam / 2.0 * (2 * center + lam * sigma ** 2 - 2 * t)
    exp_term = np.exp(np.clip(arg, -700, 700))
    erfc_arg = (center + lam * sigma ** 2 - t) / (np.sqrt(2) * sigma)
    signal = height * lam * sigma * np.sqrt(np.pi / 2) * exp_term * erfc(erfc_arg)
    # Normalize so peak apex height ~= `height` (EMG apex is shifted/scaled)
    apex = np.max(signal) if np.max(signal) > 0 else 1.0
    return signal / apex * height


def build_run(rng, run_index, n_runs, is_problem_run):
    """Build one simulated chromatogram trace and its "true" generation params."""
    t = np.linspace(RT_MIN, RT_MAX, N_POINTS)

    progress = run_index / max(n_runs - 1, 1)  # 0..1 across the sequence

    # --- Slow systematic drift over the run sequence (column/method aging) ---
    rt_drift = 0.15 * progress  # up to 0.15 min systematic shift by run 320
    width_growth = 1.0 + 0.35 * progress  # peaks broaden ~35% by end of sequence
    tau_growth = 1.0 + 0.25 * progress    # slight tailing increase over time

    # --- Run-to-run random walk / noise component ---
    rt_noise = rng.normal(0, 0.015, size=4)
    height_noise = rng.normal(1.0, 0.03, size=4)

    rts = NOMINAL_RT + rt_drift + rt_noise
    widths = NOMINAL_WIDTH * width_growth * rng.normal(1.0, 0.05, size=4)
    taus = NOMINAL_TAU * tau_growth * rng.normal(1.0, 0.08, size=4)
    heights = NOMINAL_HEIGHT * height_noise

    if is_problem_run:
        # Inject a realistic troubleshooting-worthy anomaly: pick one of a
        # few failure modes at random for this run.
        mode = rng.choice(["tailing", "resolution", "plates"])
        if mode == "tailing":
            taus *= rng.uniform(3.5, 6.0)          # severe fronting/tailing
        elif mode == "resolution":
            rts[2] = rts[1] + rng.uniform(0.35, 0.55)  # peaks C/B crowd together
            widths[1:3] *= rng.uniform(1.4, 1.8)
        else:  # plates
            widths *= rng.uniform(2.0, 3.0)             # column efficiency loss

    baseline = 0.15 + 0.02 * np.sin(t / 3.0)
    signal = np.full_like(t, baseline)
    for i in range(4):
        signal += emg_peak(t, heights[i], rts[i], widths[i], taus[i])

    # Detector/electronic noise
    signal += rng.normal(0, 0.05, size=N_POINTS)
    signal = np.clip(signal, 0, None)

    return t, signal


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    rng = np.random.default_rng(SEED)

    problem_indices = set(
        rng.choice(N_RUNS, size=N_PROBLEM_RUNS, replace=False).tolist()
    )

    start_time = datetime(2024, 1, 2, 8, 0, 0)
    rows = []
    for run_index in range(N_RUNS):
        run_id = f"RUN_{run_index+1:04d}"
        timestamp = start_time + timedelta(hours=6 * run_index)  # ~4 injections/day
        is_problem = run_index in problem_indices

        t, signal = build_run(rng, run_index, N_RUNS, is_problem)

        for rt, sig in zip(t, signal):
            rows.append((run_id, timestamp.isoformat(), run_index + 1, round(float(rt), 3), round(float(sig), 4)))

    df = pd.DataFrame(rows, columns=["run_id", "timestamp", "sequence_index", "retention_time_min", "signal"])
    df.to_csv(OUT_CSV, index=False)

    print(f"Generated {N_RUNS} simulated LC runs ({len(df):,} rows) -> {OUT_CSV}")
    print(f"Injected {N_PROBLEM_RUNS} problem runs at sequence indices: {sorted(i+1 for i in problem_indices)}")


if __name__ == "__main__":
    main()
