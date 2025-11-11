#!/usr/bin/env bash
#
# run_sensitivity.sh
#
# Launcher for sensitivity.py with built-in defaults.
# You can override any of these by passing the corresponding flag:
#
#   --parfile          default.par
#   --script-path      /src/HSPR_SANDRO.py
#   --base-output-dir  ./sensitivity_results
#   --nrep             250
#   --extra-args       ""    (i.e. empty)
#
# Usage examples:
#   ./run_sensitivity.sh
#   ./run_sensitivity.sh --parfile my_defaults.par
#   ./run_sensitivity.sh \
#     --parfile default.par \
#     --script-path /src/HSPR_SANDRO.py \
#     --base-output-dir ./sensitivity_results \
#     --nrep 500 \
#     --extra-args "-save_period 2 -hss 500"
#

# ── 1) Defaults ────────────────────────────────────────────────────────────────
parfile="default.par"
script_path="src/HSPR_SANDRO_v3.py"
base_output_dir="./sensitivity_results"
nrep=250
extra_args=""

# ── 2) Parse command-line flags ───────────────────────────────────────────────
while [[ $# -gt 0 ]]; do
  key="$1"
  case $key in
    --parfile)
      parfile="$2"
      shift 2
      ;;
    --script-path)
      script_path="$2"
      shift 2
      ;;
    --base-output-dir)
      base_output_dir="$2"
      shift 2
      ;;
    --nrep)
      nrep="$2"
      shift 2
      ;;
    --extra-args)
      extra_args="$2"
      shift 2
      ;;
    *)
      echo "Unknown option: $1"
      echo "  Valid flags: --parfile, --script-path, --base-output-dir, --nrep, --extra-args"
      exit 1
      ;;
  esac
done

# ── 3) Verify sensitivity.py exists ────────────────────────────────────────────
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PYTHON_CMD="python3"

if [[ ! -f "$HERE/sensitivity.py" ]]; then
  echo "ERROR: 'sensitivity.py' not found in $(dirname "$0")."
  echo "Make sure sensitivity.py sits next to this script."
  exit 1
fi

# ── 4) Invoke the Python wrapper with defaults or overrides ─────────────────────
"$PYTHON_CMD" "$HERE/sensitivity.py" \
  --parfile         "$parfile" \
  --script-path     "$script_path" \
  --base-output-dir "$base_output_dir" \
  --nrep            "$nrep" \
  --extra-args      "$extra_args"

exit $?
