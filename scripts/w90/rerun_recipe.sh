#!/bin/bash
# Print (never submit) the per-endpoint TB2J rerun commands.
#
# Recipe measured offline by replaying wannier90 on the archived mmn/amn/eig
# (scripts/w90/newpool_w90_sweep.py, configs BASE/A2/A3/OUTER).  Full detail:
# docs/TB2J新池执行状态-20261102.md.
#
# Window recipe: "OUTER" = E_F-40..E_F+55 outer, archived -10..10 frozen.
# It passes 20/24 channels across the 12 endpoints that have an archived W90
# run.  The four failures are convergence-only (partitions are correct) and
# their three endpoints converge under the archived windows, so they keep
# them (main_w90.ARCHIVED_WINDOW_ENDPOINTS):
#     BCC-Cr-Cr-2   FCC-Cr-Nb-4   FCC-Nb-Cr-4
#
# Every endpoint has to rerun regardless of windows, because three fixes
# changed the inputs:
#   * site order now survives SpacegroupAnalyzer.get_refined_structure()
#     (7 of 12 were silently reordered before, so structure_checksum described
#     a different structure than the one computed);
#   * MAGMOM is now per-site from magnetic-state.json (the element-keyed dict
#     could not express AFM order -- BCC-Cr-Cr-2 collapsed to 0.001 muB);
#   * COORDINATE_TOLERANCE 1e-6 -> 2e-6 (BCC-Cr-Cr-2 mapped to needs_input).
set -euo pipefail

cd "$(dirname "$0")/../.."
PY=.conda/bin/python

OUTER_ENDPOINTS=(
  BCC-Al-Cr-2 BCC-Cr-Hf-2 BCC-Cr-Ti-2 BCC-Cr-Zr-2
  FCC-Cr-Al-4 FCC-Cr-Hf-4 FCC-Hf-Cr-4 FCC-Zr-Cr-4 FCC-Ta-Cr-4
)
ARCHIVED_ENDPOINTS=(BCC-Cr-Cr-2 FCC-Cr-Nb-4 FCC-Nb-Cr-4)

echo "# --- dry-run: OUTER recipe (9 endpoints) ---"
for name in "${OUTER_ENDPOINTS[@]}"; do
  $PY main_w90.py --dry-run -n "$name" --recipe-windows \
    | grep -E "dis windows" || true
done

echo
echo "# --- dry-run: archived recipe (kept regardless of --recipe-windows) ---"
for name in "${ARCHIVED_ENDPOINTS[@]}"; do
  $PY main_w90.py --dry-run -n "$name" --recipe-windows \
    | grep -E "dis windows|keeping the ARCHIVED" || true
done

echo
echo "# --- submit (COMMENTED OUT until approved) ---"
echo "# ntasks=32 on 429e.  Every endpoint uses --recipe-windows: the flag is a"
echo "# no-op for the three archived-window endpoints (main_w90 keeps their"
echo "# defaults), so one uniform command line is safe."
for name in "${OUTER_ENDPOINTS[@]}" "${ARCHIVED_ENDPOINTS[@]}"; do
  echo "# \$PY main_w90.py --slurm -n $name --rerun --recipe-windows --ntasks 32 --nodelist 429e"
done
echo "#"
echo "# FCC-Cr-Zr-4 has no relaxed geometry and cannot run at all."
