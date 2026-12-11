#!/bin/bash
# Launch the CAMRa data browser on a JASMIN sci node.
#
#   ./run.sh              # listen on 127.0.0.1:5000
#   ./run.sh 8080         # choose a port
#
# Then from your own machine, tunnelling to the node you actually started
# it on - `hostname` here, not whichever one the sci-vm alias picks:
#   ssh -N -L 5055:localhost:5000 <user>@<this-node>.jasmin.ac.uk
# and open http://localhost:5055
#
# The local end is deliberately not 5000. On macOS, AirPlay Receiver binds
# port 5000, so a tunnel there silently loses to it and the browser shows
# "Method Not Allowed" or "can't open the page" from Apple's service while
# this one sits idle. Any free local port will do; the remote end stays
# 5000. To check which you reached:  curl -i http://localhost:5055/
# should answer  Server: Werkzeug/... Python/...
set -euo pipefail

PORT="${1:-5000}"
HOST="${CAMRA_HOST:-127.0.0.1}"
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CONDA_BASE="${CONDA_BASE:-$HOME/miniforge3}"
CONDA_ENV="${CONDA_ENV:-cao_3_11}"

if [[ -f "$CONDA_BASE/etc/profile.d/conda.sh" ]]; then
    # shellcheck disable=SC1091
    source "$CONDA_BASE/etc/profile.d/conda.sh"
    conda activate "$CONDA_ENV"
fi

cd "$HERE"

if [[ ! -f camra_index.sqlite ]]; then
    echo "No index found - building it first (this takes about 30 seconds)..."
    python build_index.py
fi

echo "Serving CAMRa data browser on http://${HOST}:${PORT}"
exec python -m camra_browser.serve --host "$HOST" --port "$PORT"
