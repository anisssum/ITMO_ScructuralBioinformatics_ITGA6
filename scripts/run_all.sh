#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
bash scripts/download_inputs.sh
python scripts/measure_arg153.py
python scripts/conservation.py
python scripts/rotamer_scan.py
python scripts/figure1_variant_map.py
python scripts/figure2_render_panels.py
python scripts/figure2_compose.py
python scripts/figure3_evidence.py
