#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export MPLCONFIGDIR="$PWD/.cache" OPENBLAS_NUM_THREADS=1 XDG_CACHE_HOME="$PWD/.cache"
export NODE_PATH="$PWD/node_modules${NODE_PATH:+:$NODE_PATH}"
S="${SKILL_DIR:-../../.agents/skills/3d-print-design}/scripts"
python "$S/model.py"
python "$S/fea.py"
python "$S/report.py"
