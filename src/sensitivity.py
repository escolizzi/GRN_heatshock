"""
run_sensitivity.py

For each parameter in [a1..a6, h1..h5, c1..c4, d1, d3] (i.e. everything from a1 to d3 except a7),
this script will:
  1) read your default.par into a dictionary (via HSPR_parameters.ReadCommandLine),
  2) for each parameter, compute −5% and +5% values,
  3) create a subdirectory (e.g. "./sensitivity_results/a1_minus5/"),
  4) call your Gillespie‐driver (HSPR_SANDRO.py) with:
        -parfile default.par
        -<param> <new_value>
        -despath <that_subdir>
        -numberofiteration <nrep>
     (plus any extra flags you pass via --extra-args),
  5) repeat for “+5%” as well,
  6) move on to the next parameter.

Usage example:

    python3 run_sensitivity.py \
        --parfile default.par \
        --script-path /src/HSPR_SANDRO.py \
        --base-output-dir ./sensitivity_results \
        --nrep 250 \
        --extra-args "-save_period 2 -hss 500"

After it finishes, you’ll have folders like:
    sensitivity_results/a1_minus5/
    sensitivity_results/a1_plus5/
    sensitivity_results/a2_minus5/
    …

Inside each, you’ll find exactly whatever files your HSPR_SANDRO.py writes into its `-despath` (e.g. logs, .par files, output data, etc.).
"""

import os
import sys
import argparse
import subprocess
from pathlib import Path

# Import your existing parameter‐handling module
import HSPR_parameters

# ── PARAMETERS TO PERTURB ───────────────────────────────────────────────────────
# “All from a1..a6, h1..h5, c1..c4, d1, d3, but not a7.”
TO_MODIFY = [
    "a1", "a2", "a3", "a4", "a5", "a6",
    "h1", "h2", "h3", "h4", "h5",
    "c1", "c2", 
    "c3", "c4",
    "d1", "d3",
    "leakage_A1",
    "leakage_A2",
    "leakage_B",
    "leakage_HSPR",
    "d4_heat",
    # "n"
]


def load_default_parameters(default_par_path):
    """
    Uses HSPR_parameters.InitialisePar() to get the base dict,
    then calls HSPR_parameters.ReadCommandLine([…, '-parfile', default_par_path], par_dict)
    so that we end up with exactly the same numeric values
    your default.par defines.
    """
    # 1) Start from the “pure‐zero” defaults baked into HSPR_parameters.InitialisePar()
    par = HSPR_parameters.InitialisePar()

    # 2) Simulate “reading” the actual default.par from disk:
    fake_argv = ["run_sensitivity.py", "-parfile", default_par_path]
    par_with_defaults = HSPR_parameters.ReadCommandLine(fake_argv, par)

    return par_with_defaults


def run_one_perturbation(
    script_path: str,
    default_parfile: str,
    param_name: str,
    new_value: float,
    output_dir_for_this_run: str,
    nrep: int,
    extra_args: str
):
    """
    Builds a single subprocess call like:
        python3 <script_path> \
            -parfile <default_parfile> \
            -<param_name> <new_value> \
            -despath <output_dir_for_this_run> \
            -numberofiteration <nrep> \
            <extra_args>

    and waits for it to finish.
    """
    # Make sure the output directory exists (HSPR_SANDRO will write into "-despath …")
    # Path(output_dir_for_this_run).mkdir(parents=True, exist_ok=True) # No need, as HSPR_SANDRO.py will create it

    cmd = [
        "python3",
        script_path,
        "-parfile", default_parfile,
        f"-{param_name}", str(new_value),
        "-despath", output_dir_for_this_run,
        "-numberofiteration", str(nrep)
    ]

    # If you passed other flags (e.g. "-save_period 2 -hss 500"), split them out:
    if extra_args:
        cmd += extra_args.split()

    print(f"→ Running: {' '.join(cmd)}")
    proc = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE)

    if proc.returncode != 0:
        print(f"\n[ERROR] The simulation for {param_name} = {new_value:.6g} failed.")
        print("stdout:\n", proc.stdout.decode("utf8"))
        print("stderr:\n", proc.stderr.decode("utf8"))
        sys.exit(1)

    # (If you want to inspect what it printed, you can uncomment this next line:)
    print(proc.stdout.decode("utf8"))


def main():
    parser = argparse.ArgumentParser(
        description="Sweep each parameter from a1..d3 (except a7) by ±5% and save results."
    )
    parser.add_argument(
        "--parfile",
        required=True,
        help="Path to your default.par (the baseline parameter file)."
    )
    parser.add_argument(
        "--script-path",
        required=True,
        help="Path to your main HSPR_SANDRO.py (e.g. /src/HSPR_SANDRO.py)."
    )
    parser.add_argument(
        "--base-output-dir",
        required=True,
        help="Where to create subfolders like 'a1_minus5/', 'a1_plus5/', etc."
    )
    parser.add_argument(
        "--nrep",
        type=int,
        default=250,
        help="Number of replicates to hand off to HSPR_SANDRO.py (-numberofiteration)."
    )
    parser.add_argument(
        "--extra-args",
        default="",
        help="Any additional flags to pass to HSPR_SANDRO.py (e.g. '-save_period 2')."
    )

    args = parser.parse_args()

    # 1) Load the “true” default‐parameter dictionary from default.par
    defaults = load_default_parameters(args.parfile)

    # 2) Verify we actually have every key we plan to perturb
    missing = [p for p in TO_MODIFY if p not in defaults]
    if missing:
        print(f"[ERROR] The following parameters from TO_MODIFY were not found in {args.parfile}: {missing}")
        sys.exit(1)

    # 3) Make sure base‐output‐dir exists
    os.makedirs(args.base_output_dir, exist_ok=True)

    # 4) Loop over each parameter name in TO_MODIFY, compute ±5%, call HSPR_SANDRO once per perturbation
    for param in TO_MODIFY:
        baseline = float(defaults[param])
        # for direction, factor in [("minus90", 0.9), ("plus90", 1.90)]:
        for direction, factor in [("minus50", 0.5), ("plus50", 1.50)]:
        # for direction, factor in [("minus20", 0.8), ("plus20", 1.20)]:
        # for direction, factor in [("minus5", 0.95), ("plus5", 1.05)]:
            perturbed_value = baseline * factor

            # Build a subfolder name, e.g. "<base>/a1_minus5"
            subfolder_name = f"{param}_{direction}"
            subfolder_path = os.path.join(args.base_output_dir, subfolder_name)

            print(f"\n>>> Perturbing '{param}' by {direction}: {baseline:.6g} → {perturbed_value:.6g}")
            run_one_perturbation(
                script_path=args.script_path,
                default_parfile=args.parfile,
                param_name=param,
                new_value=perturbed_value,
                output_dir_for_this_run=subfolder_path,
                nrep=args.nrep,
                extra_args=args.extra_args
            )

    print("\nAll done. Check your subfolders under:", args.base_output_dir)


if __name__ == "__main__":
    main()
