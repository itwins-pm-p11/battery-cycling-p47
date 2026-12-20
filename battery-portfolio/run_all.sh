#!/usr/bin/env bash
# Rebuilds everything from scratch (needs network for the two Zenodo downloads + pip).
set -euo pipefail
cd "$(dirname "$0")"
[ -d .venv ] || python3 -m venv .venv
.venv/bin/pip install -q -r requirements.txt
for c in ID15 ID01 ID20 ID40; do .venv/bin/python eis_fit.py $c; done
.venv/bin/python dfn_chen2020.py
.venv/bin/python dfn_diagnostics.py
