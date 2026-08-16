"""
peak_integration.py

Automated peak detection, integration, and system-suitability metric
calculation for the simulated LC chromatograms produced by
generate_chromatograms.py.

For every run this computes standard chromatographic system-suitability
metrics (the same class of metrics a real LC-QC lab would track):
  - number of peaks detected
  - per-peak area (trapezoidal integration between valley boundaries)
  - purity by area% of the main analyte peak (area / total area * 100)
  - resolution (Rs) between adjacent peak pairs (USP-style, width at base)
  - USP tailing factor of the main peak (width at 5% height)
  - theoretical plate count (N) of the main peak (width at half height)

Input:  data/chromatograms.csv (from generate_chromatograms.py)
Output: data/peak_metrics.csv (one row per run)
"""

import os
import numpy as np
import pandas as pd
from scipy.signal import find_peaks, peak_widths

DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
IN_CSV = os.path.join(DATA_DIR, "chromatograms.csv")
OUT_CSV = os.path.join(DATA_DIR, "peak_metrics.csv")

MAIN_PEAK_RANK = 1  # 0-based rank by height among detected peaks -> the tallest is main (rank 0)


_trapezoid = getattr(np, "trapezoid", None) or np.trapz


def integrate_peak(signal, left_base, right_base, dt):
    seg = signal[left_base:right_base + 1]
    return float(_trapezoid(seg, dx=dt))


def analyze_run(group):
    t = group["retention_time_min"].to_numpy()
    signal = group["signal"].to_numpy()
    dt = t[1] - t[0]

    # Detect peaks: require modest prominence/height above baseline noise
    peaks, props = find_peaks(signal, prominence=0.8, height=1.0, distance=int(0.3 / dt))

    result = {
        "num_peaks_detected": len(peaks),
        "main_peak_rt_min": np.nan,
        "main_peak_area": np.nan,
        "purity_pct": np.nan,
        "avg_resolution": np.nan,
        "min_resolution": np.nan,
        "tailing_factor_main": np.nan,
        "theoretical_plates_main": np.nan,
    }

    if len(peaks) == 0:
        return result

    # Areas via valley (prominence base) boundaries
    left_bases = props["left_bases"]
    right_bases = props["right_bases"]
    areas = np.array([
        integrate_peak(signal, lb, rb, dt) for lb, rb in zip(left_bases, right_bases)
    ])
    heights = signal[peaks]
    rts = t[peaks]

    total_area = areas.sum()
    main_idx = int(np.argmax(heights))  # tallest peak = main analyte
    main_peak_area = areas[main_idx]
    purity_pct = 100.0 * main_peak_area / total_area if total_area > 0 else np.nan

    # Resolution between all adjacent detected peaks (sorted by RT)
    order = np.argsort(rts)
    rts_sorted = rts[order]
    peaks_sorted = peaks[order]

    # Width at base (~13.4% height, rel_height close to 1 approximates USP base width)
    widths_base = peak_widths(signal, peaks_sorted, rel_height=0.9)[0] * dt

    resolutions = []
    for i in range(len(peaks_sorted) - 1):
        rs = 2.0 * (rts_sorted[i + 1] - rts_sorted[i]) / (widths_base[i] + widths_base[i + 1])
        resolutions.append(rs)

    # Tailing factor (USP): width at 5% height split into front (a) and back (b) of apex
    main_peak_index_in_sorted = int(np.where(peaks_sorted == peaks[main_idx])[0][0])
    w5 = peak_widths(signal, [peaks_sorted[main_peak_index_in_sorted]], rel_height=0.95)
    left_ip5, right_ip5 = w5[2][0] * dt + t[0], w5[3][0] * dt + t[0]
    apex_rt = rts_sorted[main_peak_index_in_sorted]
    a = apex_rt - left_ip5
    b = right_ip5 - apex_rt
    tailing_factor = (a + b) / (2 * a) if a > 0 else np.nan

    # Theoretical plates (N = 5.54 * (RT / W_half)^2), width at half height
    w_half = peak_widths(signal, [peaks_sorted[main_peak_index_in_sorted]], rel_height=0.5)[0][0] * dt
    plates = 5.54 * (apex_rt / w_half) ** 2 if w_half > 0 else np.nan

    result.update({
        "main_peak_rt_min": float(apex_rt),
        "main_peak_area": float(main_peak_area),
        "purity_pct": float(purity_pct),
        "avg_resolution": float(np.mean(resolutions)) if resolutions else np.nan,
        "min_resolution": float(np.min(resolutions)) if resolutions else np.nan,
        "tailing_factor_main": float(tailing_factor),
        "theoretical_plates_main": float(plates),
    })
    return result


def main():
    df = pd.read_csv(IN_CSV, parse_dates=["timestamp"])

    records = []
    for run_id, group in df.groupby("run_id", sort=False):
        group = group.sort_values("retention_time_min")
        metrics = analyze_run(group)
        metrics["run_id"] = run_id
        metrics["timestamp"] = group["timestamp"].iloc[0]
        metrics["sequence_index"] = int(group["sequence_index"].iloc[0])
        records.append(metrics)

    result_df = pd.DataFrame(records)
    cols = ["run_id", "timestamp", "sequence_index", "num_peaks_detected",
            "main_peak_rt_min", "main_peak_area", "purity_pct",
            "avg_resolution", "min_resolution", "tailing_factor_main",
            "theoretical_plates_main"]
    result_df = result_df[cols].sort_values("sequence_index").reset_index(drop=True)
    result_df.to_csv(OUT_CSV, index=False)

    print(f"Processed {len(result_df)} chromatograms -> {OUT_CSV}")
    print(result_df[["purity_pct", "min_resolution", "tailing_factor_main", "theoretical_plates_main"]].describe())


if __name__ == "__main__":
    main()
