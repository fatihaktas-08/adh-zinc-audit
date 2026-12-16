#!/usr/bin/env bash
# Single-command reproducible runner for IDE-39 (22-ADH-Zink Tur 4 archive analyses)
# Usage: bash run_all_tur4.sh [CORE_DIR] [FLOOR_DIR] [PDBREDO_DIR] [OUTDIR]
set -euo pipefail
PY="${PY:-/opt/homebrew/Caskroom/miniforge/base/envs/bilim/bin/python3}"
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
CORE="${1:-/Users/aktas/.gemini/antigravity/brain/9d4d4177-17ff-4669-b83d-05d14b55ff67/scratch/audit_core/ADH_Zinc_Audit}"
FLOOR="${2:-/Users/aktas/.gemini/antigravity/brain/9d4d4177-17ff-4669-b83d-05d14b55ff67/scratch/extra_data/floor}"
PDBREDO="${3:-/Users/aktas/.gemini/antigravity/brain/9d4d4177-17ff-4669-b83d-05d14b55ff67/scratch/extra_data/pdbredo}"
OUTDIR="${4:-$SCRIPT_DIR}"

"$PY" "$SCRIPT_DIR/tur4_ab_coenzyme_class.py" "$CORE" "$OUTDIR"
"$PY" "$SCRIPT_DIR/tur4_cd_precision_floor.py" "$CORE" "$FLOOR" "$OUTDIR"
"$PY" "$SCRIPT_DIR/tur4_e_bookkeeping.py" "$CORE" "$PDBREDO" "$OUTDIR"
echo "All Tur 4 analyses completed cleanly (seed=20261112)."
