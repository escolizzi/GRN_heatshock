#!/usr/bin/env python3
"""
Plot CV (coefficient of variation) vs target time for multiple runs,
distinguished by a parameter value read from each run's HSPR_output.par.

Usage:
    python plot_cv_by_param.py <param_name> <dir1> <dir2> [<dir3> ...]
Examples:
    python plot_cv_by_param.py a3 runs/a3_20 runs/a3_60 runs/a3_100
    python plot_cv_by_param.py a3 runs/a3_* --times 400,610,630,650,700,800

Assumptions:
  - Each directory contains:
      HSPR_output.par          (text file with lines like "a3=60.0")
      HSPR_output_SA0.txt      (space-separated table with at least
                                columns: Iteration, Time, free_HSP70,
                                C_HSFA1_HSP70, C_HSP70_misfprot)
  - CV is computed for totHSP70 = free_HSP70 + C_HSFA1_HSP70 + C_HSP70_misfprot
    across iterations at the row closest to each target time.

Options:
  --times T1,T2,...   Comma-separated list of target times (default below).
"""

import matplotlib as mpl
try:
    import PyQt6   # Adjust this as needed for your PyQt version compatibility
    mpl.use('QtAgg')  # Ensures that matplotlib uses Qt5 backend if available
except ImportError:
    try:
        import PyQt5   # Adjust this as needed for your PyQt version compatibility
        mpl.use('QtAgg')  # Ensures that matplotlib uses Qt5 backend if available
    except ImportError:
        pass

import argparse
import os
import sys
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

DEFAULT_TIMES = [400, 610, 630, 650, 700, 800]
PAR_FILENAME = "HSPR_output.par"
DATA_FILENAME = "HSPR_output_SA0.txt"


def parse_args():
    p = argparse.ArgumentParser(description="Plot CV vs time for multiple runs, labeled by parameter value.")
    p.add_argument("param_name", help="Name of the parameter to read from HSPR_output.par (e.g., a3)")
    p.add_argument("directories", nargs="+", help="One or more directories containing HSPR_output.par and HSPR_output_SA0.txt")
    p.add_argument("--times", type=str, default=None,
                   help=f"Comma-separated list of target times (default: {DEFAULT_TIMES})")
    return p.parse_args()

def read_params(par_path: str, names):
    """
    Read multiple params (e.g., ['a3','hss','hsd']) from a .par file.
    Returns {name: float or None} for each requested name, or None if file missing.
    """
    try:
        want = {n: None for n in names}
        with open(par_path, "r") as f:
            for line in f:
                line = line.strip()
                if not line or "=" not in line:
                    continue
                name, val = line.split("=", 1)
                name = name.strip()
                if name in want:
                    try:
                        want[name] = float(val.strip())
                    except ValueError:
                        want[name] = None
        return want
    except FileNotFoundError:
        return None


def load_data_table(data_path: str) -> pd.DataFrame:
    """
    Load the SA0 table (space-separated). Returns DataFrame or None on failure.
    """
    try:
        df = pd.read_csv(data_path, sep=r"\s+", engine="python")
        return df
    except Exception:
        return None


def ensure_totHSP70(df: pd.DataFrame) -> pd.DataFrame:
    """
    Add totHSP70 column (free_HSP70 + C_HSFA1_HSP70 + C_HSP70_misfprot).
    Raises KeyError if needed columns are missing.
    """
    needed = ["free_HSP70", "C_HSFA1_HSP70", "C_HSP70_misfprot"]
    for c in needed:
        if c not in df.columns:
            raise KeyError(f"Missing required column '{c}' in data table.")
    df = df.copy()
    df["totHSP70"] = df["free_HSP70"] + df["C_HSFA1_HSP70"] + df["C_HSP70_misfprot"]
    return df


def closest_rows_by_iteration(df: pd.DataFrame, target_time: float) -> pd.DataFrame:
    """
    For each iteration, pick the row whose Time is closest to target_time.
    Returns a DataFrame with one row per iteration (index is Iteration).
    """
    if "Iteration" not in df.columns or "Time" not in df.columns:
        raise KeyError("Data table must contain 'Iteration' and 'Time' columns.")
    # For speed: sort by Iteration, then compute idxmin per group
    def _pick(group):
        idx = (group["Time"] - target_time).abs().idxmin()
        return group.loc[idx]

    picked = df.groupby("Iteration", group_keys=False).apply(_pick)
    return picked


def safe_cv(values: np.ndarray) -> float:
    """
    CV = std/mean (using ddof=1 if at least 2 values). Returns np.nan if mean==0 or invalid.
    """
    arr = np.asarray(values, dtype=float)
    arr = arr[~np.isnan(arr)]
    if arr.size == 0:
        return np.nan
    mean = np.mean(arr)
    if arr.size > 1:
        std = np.std(arr, ddof=1)
    else:
        std = 0.0
    if mean == 0 or np.isnan(mean):
        return np.nan
    return std / mean


def compute_cv_curve(df: pd.DataFrame, target_times) -> np.ndarray:
    """
    For each target time, compute CV across iterations for totHSP70.
    Returns array of CVs (same length as target_times).
    """
    cvs = []
    for t in target_times:
        picked = closest_rows_by_iteration(df, t)
        vals = picked["totHSP70"].to_numpy()
        cvs.append(safe_cv(vals))
    return np.array(cvs, dtype=float)

def compute_mean_cv_curves(df: pd.DataFrame, target_times):
    """
    For each target time, compute (mean, CV) across iterations for totHSP70.
    Returns two arrays (mean_curve, cv_curve).
    """
    means, cvs = [], []
    for t in target_times:
        picked = closest_rows_by_iteration(df, t)
        vals = picked["totHSP70"].to_numpy()
        # mean (nan-safe)
        arr = np.asarray(vals, dtype=float)
        arr = arr[~np.isnan(arr)]
        means.append(np.nan if arr.size == 0 else np.mean(arr))
        # cv
        cvs.append(safe_cv(vals))
    return np.array(means, dtype=float), np.array(cvs, dtype=float)


def main():
    args = parse_args()
    param_name = args.param_name
    target_times = DEFAULT_TIMES if not args.times else [float(x) for x in args.times.split(",")]

    # Prepare plot
    fig, (ax_time, ax_mean) = plt.subplots(1, 2, figsize=(13, 5))
    # Left panel: CV vs time (as before)
    ax_time.set_xlabel("target time [AUT]")
    ax_time.set_ylabel("CV of totHSP70 (std/mean)")
    ax_time.set_title(f"CV vs time grouped by '{param_name}'")
    ax_time.set_xticks(range(len(target_times)))
    ax_time.set_xticklabels([str(int(t)) if float(t).is_integer() else str(t) for t in target_times])

    # Right panel: Mean vs CV
    ax_mean.set_xlabel("Mean totHSP70")
    ax_mean.set_ylabel("CV of totHSP70 (std/mean)")
    ax_mean.set_title("Mean vs CV")


        
    # Collect results first (and gather hss/hsd)
    results = []          # list of (param_val, mean_curve, cv_curve)
    hss_values = []
    hsd_values = []

    for d in args.directories:
        par_path = os.path.join(d, PAR_FILENAME)
        data_path = os.path.join(d, DATA_FILENAME)

        par_vals = read_params(par_path, [param_name, "hss", "hsd"])
        if not par_vals:
            print(f"[WARN] Skipping '{d}': missing {PAR_FILENAME}", file=sys.stderr)
            continue

        param_val = par_vals.get(param_name, None)
        hss = par_vals.get("hss", None)
        hsd = par_vals.get("hsd", None)

        if param_val is None:
            print(f"[WARN] Skipping '{d}': could not read '{param_name}' from {PAR_FILENAME}", file=sys.stderr)
            continue
        if hss is None or hsd is None:
            print(f"[WARN] Skipping '{d}': could not read 'hss'/'hsd' from {PAR_FILENAME}", file=sys.stderr)
            continue

        df = load_data_table(data_path)
        if df is None:
            print(f"[WARN] Skipping '{d}': failed to load {DATA_FILENAME}", file=sys.stderr)
            continue

        try:
            df = ensure_totHSP70(df)
            mean_curve, cv_curve = compute_mean_cv_curves(df, target_times)
        except Exception as e:
            print(f"[WARN] Skipping '{d}': {e}", file=sys.stderr)
            continue

        results.append((param_val, mean_curve, cv_curve))
        hss_values.append(hss)
        hsd_values.append(hsd)

    if not results:
        print("[ERROR] No valid data to plot. Check warnings above.", file=sys.stderr)
        sys.exit(1)

    # Check hss/hsd consistency
    def _all_equal(vals):
        return len(vals) > 0 and all(np.isclose(vals[0], v, rtol=0, atol=0) for v in vals)
    hss_consistent = _all_equal(hss_values)
    hsd_consistent = _all_equal(hsd_values)

    # Sort results by param value for a sorted legend
    results.sort(key=lambda x: x[0])


        # Left panel: CV vs time (same idea as before)
    markers_time_series = ["o", "s", "^", "D", "v", "P", "X", "*", "<", ">", "h", "H", "8"]
    for i, (param_val, mean_curve, cv_curve) in enumerate(results):
        marker = markers_time_series[i % len(markers_time_series)]
        x = np.arange(len(target_times))
        ax_time.plot(x, cv_curve, marker=marker, linewidth=1.5, markersize=5,
                     label=f"{param_val:g}")
    
        # Right panel: Mean vs CV (lines = times, markers = runs)
    color_cycle = plt.rcParams['axes.prop_cycle'].by_key().get('color', [])
    if not color_cycle:
        color_cycle = ["C0","C1","C2","C3","C4","C5","C6","C7","C8","C9"]

    run_markers = ["o", "s", "^", "D", "v", "P", "X", "*", "<", ">", "h", "H", "8"]

    # Prepare arrays of means and cvs (shape: n_runs x n_times)
    all_means = np.array([mean_curve for _, mean_curve, _ in results])
    all_cvs   = np.array([cv_curve   for _, _, cv_curve in results])
    run_labels = [f"{param_val:g}" for param_val, _, _ in results]

    time_labels = [str(int(t)) if float(t).is_integer() else str(t) for t in target_times]

    # Plot: loop over times, connect runs
    time_handles = []
    for j, t in enumerate(target_times):
        color = color_cycle[j % len(color_cycle)]
        x_vals = all_means[:, j]
        y_vals = all_cvs[:, j]
        # line through runs at this time
        ax_mean.plot(x_vals, y_vals, linestyle='-', color=color, linewidth=1.5)
        # scatter each run point with its own marker
        for i, label in enumerate(run_labels):
            mk = run_markers[i % len(run_markers)]
            ax_mean.plot(x_vals[i], y_vals[i], marker=mk, color=color,
                         linestyle='None', markersize=6)
        # proxy handle for time legend
        import matplotlib.lines as mlines
        time_handles.append(mlines.Line2D([], [], color=color, marker='o', linestyle='-',
                                          label=f"time {time_labels[j]}"))

    # Legend for runs (markers)
    import matplotlib.lines as mlines
    run_handles = [mlines.Line2D([], [], color='black', marker=run_markers[i % len(run_markers)],
                                 linestyle='None', markersize=6, label=lab)
                   for i, lab in enumerate(run_labels)]

    leg1 = ax_mean.legend(handles=run_handles, title=f"{param_name}", loc="upper left")
    ax_mean.add_artist(leg1)
    ax_mean.legend(handles=time_handles, title="time [AUT]", loc="lower right")



        # Update titles with hss/hsd if consistent
    left_title = f"CV vs time grouped by '{param_name}'"
    right_title = "Mean vs CV"
    if hss_consistent and hsd_consistent:
        suffix = f" | hss={hss_values[0]:g}, hsd={hsd_values[0]:g}"
        left_title += suffix
        right_title += suffix
    else:
        if not hss_consistent:
            print(f"[WARN] 'hss' differs across runs: {hss_values}", file=sys.stderr)
        if not hsd_consistent:
            print(f"[WARN] 'hsd' differs across runs: {hsd_values}", file=sys.stderr)

    ax_time.set_title(left_title)
    ax_mean.set_title(right_title)

    # Legend for left panel (directories)
    ax_time.legend(title=f"{param_name}", loc="upper right")
    
    fig.tight_layout()
    plt.show()


if __name__ == "__main__":
    main()
