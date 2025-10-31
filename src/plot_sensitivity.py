#!/usr/bin/env python3
"""
plot_sensitivity_with_default.py

Reads the “default” run and all ±5% sensitivity runs, extracts HSP70_total at a specified time,
and produces a combined boxplot showing:
  - One box for the “default” run (labelled “default”)
  - One box for each parameter‐perturbation (e.g. “a1_minus5”, “a1_plus5”, …)

Usage:
    chmod +x plot_sensitivity_with_default.py
    ./plot_sensitivity_with_default.py \
        --default-dir /path/to/default_run_folder \
        --sensitivity-dir ./sensitivity_results \
        --timepoint 330.0

Arguments:
    --default-dir       Path to the folder containing the default “HSPR_output_SA0.txt” for the baseline run.
                        This folder should contain exactly one file named HSPR_output_SA0.txt, with all iterations.
    --sensitivity-dir   Path to the top‐level sensitivity_results directory. Under this, each subfolder
                        (e.g. “a1_minus5”, “a1_plus5”, etc.) must contain its own HSPR_output_SA0.txt.
    --timepoint         The time (float) at which to sample HSP70_total from each iteration’s trajectory.

Example:
    ./plot_sensitivity_with_default.py \
        --default-dir ./default_run_folder \
        --sensitivity-dir ./sensitivity_results \
        --timepoint 330.0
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
    pass
import os
import glob
import argparse
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import sys

def get_row_nearest_time(df: pd.DataFrame, timecol: str, target_time: float) -> pd.Series:
    """
    Given a DataFrame 'df' with a numeric column 'timecol',
    return the row (as a Series) whose 'timecol' value is closest to 'target_time'.
    """
    idx = (df[timecol] - target_time).abs().idxmin()
    return df.loc[idx]


def extract_hsp70_totals_from_folder(folder: str, timepoint: float) -> np.ndarray:
    """
    Given a folder that contains exactly one file named HSPR_output_SA0.txt,
    which itself holds all iterations (Iteration 0..N),
    read that file, group by 'Iteration', and for each iteration find the row closest to 'timepoint',
    then compute:
        HSP70_total = free_HSP70 + C_HSFA1_HSP70 + C_HSP70_misfprot
    Returns a numpy array of HSP70_total, one entry per iteration.
    """
    fpath = os.path.join(folder, "HSPR_output_SA0.txt")
    if not os.path.isfile(fpath):
        raise FileNotFoundError(f"Expected to find HSPR_output_SA0.txt in {folder!r}, but did not.")

    # Read the entire trajectory file
    df = pd.read_csv(fpath, delim_whitespace=True)

    # Ensure required columns exist
    required_cols = {"Iteration", "Time", "free_HSP70", "C_HSFA1_HSP70", "C_HSP70_misfprot"}
    missing = required_cols - set(df.columns)
    if missing:
        raise KeyError(f"In {fpath}, missing required columns: {missing}")

    # Group by "Iteration" (0..N), sample each at closest timepoint
    grouped = df.groupby("Iteration")
    totals = []
    for iter_id, subdf in grouped:
        row = get_row_nearest_time(subdf, "Time", timepoint)
        free_HSP70       = row["free_HSP70"]
        C_HSFA1_HSP70    = row["C_HSFA1_HSP70"]
        C_HSP70_misfprot = row["C_HSP70_misfprot"]
        total = free_HSP70 + C_HSFA1_HSP70 + C_HSP70_misfprot
        # print(f"Iteration {iter_id}: HSP70_total @ Time ≈ {timepoint} is", total)
        totals.append(total)

    return np.array(totals)


def main():
    parser = argparse.ArgumentParser(
        description="Boxplot of HSP70_total for default vs. ±5% sensitivity folders."
    )
    parser.add_argument(
        "--default-dir",
        required=True,
        help="Folder containing HSPR_output_SA0.txt for the default run."
    )
    parser.add_argument(
        "--sensitivity-dir",
        required=True,
        help="Top‐level directory containing subfolders like a1_minus5, a1_plus5, …"
    )
    parser.add_argument(
        "--timepoint",
        type=float,
        required=True,
        help="Time at which to sample HSP70_total (e.g. 330.0)."
    )
    args = parser.parse_args()

    default_dir = args.default_dir
    sens_dir    = args.sensitivity_dir
    TIMEPOINT   = args.timepoint

    # 1) Extract from default folder
    if not os.path.isdir(default_dir):
        print(f"[ERROR] Default folder not found: {default_dir}", file=sys.stderr)
        sys.exit(1)

    try:
        default_array = extract_hsp70_totals_from_folder(default_dir, TIMEPOINT)
    except Exception as e:
        print(f"[ERROR] Could not process default folder {default_dir!r}: {e}", file=sys.stderr)
        sys.exit(1)

    # 2) Extract from each subfolder in sensitivity_dir
    if not os.path.isdir(sens_dir):
        print(f"[ERROR] Sensitivity folder not found: {sens_dir}", file=sys.stderr)
        sys.exit(1)

    raw_values_dict = {}
    for subdir in sorted(os.listdir(sens_dir)):
        subpath = os.path.join(sens_dir, subdir)
        if not os.path.isdir(subpath):
            continue
        try:
            arr = extract_hsp70_totals_from_folder(subpath, TIMEPOINT)
            raw_values_dict[subdir] = arr
        except FileNotFoundError:
            # If a given subdir doesn’t have HSPR_output_SA0.txt, skip it
            print(f"[WARN] Skipping {subdir!r}: no HSPR_output_SA0.txt found", file=sys.stderr)
        except KeyError as e:
            print(f"[WARN] Skipping {subdir!r}: missing columns: {e}", file=sys.stderr)

    # 3) Prepare data for boxplot
    param_names = ["default"] + sorted(raw_values_dict.keys())
    data = [default_array] + [ raw_values_dict[name] for name in sorted(raw_values_dict.keys()) ]

    # 4) Drop any empty arrays (unlikely, but just in case)
    labels = []
    arrays = []
    for lbl, arr in zip(param_names, data):
        if arr.size > 0:
            labels.append(lbl)
            arrays.append(arr)

    # 5) Create the boxplot
    plt.figure(figsize=(14, 6))
    plt.boxplot(arrays, labels=labels, showfliers=False)
    plt.xticks(rotation=45, ha="right")
    plt.xlabel("Parameter (default first, then param_direction)")
    plt.ylabel(f"HSP70_total @ Time ≈ {TIMEPOINT}")
    plt.title("Boxplot of HSP70_total: default vs. ±5% sensitivity")
    plt.tight_layout()
    plt.show()


if __name__ == "__main__":
    main()
