#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
app=${MOOSE_APP:-combined-opt}
for f in 0*.i; do "$app" -i "$f" --check-input; done
if [ "${1:-}" = --check-only ]; then exit 0; fi
for f in 0*.i; do "$app" -i "$f"; done
python3 postprocess.py
