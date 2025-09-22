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


def main():
    args = parse_args()
    param_name = args.param_name
    target_times = DEFAULT_TIMES if not args.times else [float(x) for x in args.times.split(",")]

    # Prepare plot
    fig, ax = plt.subplots(figsize=(9, 5))
    ax.set_xlabel("target time [AUT]")
    ax.set_ylabel("CV of totHSP70 (std/mean)")
    ax.set_title(f"CV vs time grouped by '{param_name}'")
    ax.set_xticks(range(len(target_times)))
    ax.set_xticklabels([str(int(t)) if float(t).is_integer() else str(t) for t in target_times])

        # Collect results first (and gather hss/hsd)
    results = []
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
            cv_curve = compute_cv_curve(df, target_times)
        except Exception as e:
            print(f"[WARN] Skipping '{d}': {e}", file=sys.stderr)
            continue

        results.append((param_val, cv_curve))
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

    # Plot in sorted order
    markers = ["o", "s", "^", "D", "v", "P", "X", "*", "<", ">", "h", "H", "8"]
    for i, (param_val, cv_curve) in enumerate(results):
        marker = markers[i % len(markers)]
        x = np.arange(len(target_times))
        ax.plot(x, cv_curve, marker=marker, linewidth=1.5, markersize=5,
                label=f"{param_val:g}")

    # Update title with hss/hsd if consistent
    title = f"CV vs time grouped by '{param_name}'"
    if hss_consistent and hsd_consistent:
        title += f" | hss={hss_values[0]:g}, hsd={hsd_values[0]:g}"
    else:
        if not hss_consistent:
            print(f"[WARN] 'hss' differs across runs: {hss_values}", file=sys.stderr)
        if not hsd_consistent:
            print(f"[WARN] 'hsd' differs across runs: {hsd_values}", file=sys.stderr)
    ax.set_title(title)


    
    ax.legend(title=f"{param_name}",loc="upper right")
    fig.tight_layout()
    plt.show()


if __name__ == "__main__":
    main()
