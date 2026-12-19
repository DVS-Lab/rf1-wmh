#!/usr/bin/env bash
# Run privately by default. Only explicit publication sends results to GitHub.
set -euo pipefail
umask 077
unset PYTHONPATH PYTHONHOME

module="$(cd "$(dirname "$0")" && pwd)/structural_phenotypes"
out="${RF1_STRUCTURAL_OUT:-$HOME/.local/share/rf1-structural}"
venv="${RF1_STRUCTURAL_VENV:-$HOME/.venvs/rf1-structural}"
python="$venv/bin/python"

case "${1:-}" in
    -h|--help)
        echo "Usage: bash code/run_structural.sh [preflight | publish | gaps | recover-fs | blind | blind-pack | blind-score | diagnose [--inspect-masks] [--publish] | <audit options>]"
        echo "Default: run the audit and prepare a private GitHub preview."
        echo "gaps --session 02 --subjects ID ... [--execute]  Plan or process only missing WMH visits."
        echo "recover-fs --sublist FILE [--lut FILE] [--ssh-host USER@HOST]  Private preliminary FreeSurfer table."
        echo "blind --sublist FILE [--include-provisional] [--count N]  Private baseline comparison."
        echo "blind-pack [--packet ID] [--ssh-host USER@HOST]  Package an existing private reader for offline use."
        echo "blind-score --ratings FILE  Decode a completed offline review privately."
        echo "diagnose: print aggregate checks for the published audit. Add --publish to push counts."
        echo "--inspect-masks: read existing DeepWMH files and summarize source evidence."
        echo "Use RF1_STRUCTURAL_OUT to choose a private output directory."
        exit 0 ;;
    publish|preflight|diagnose|gaps|recover-fs|blind|blind-pack|blind-score) action="$1"; shift ;;
    ""|-*) action=run ;;
    *) echo "Unknown action. See --help." >&2; exit 2 ;;
esac
if [[ "$action" == diagnose ]]; then
    for option in "$@"; do
        case "$option" in
            --inspect-masks|--publish) ;;
            *) echo "Usage: bash code/run_structural.sh diagnose [--inspect-masks] [--publish]" >&2; exit 2 ;;
        esac
    done
fi
if [[ "$action" == publish && $# != 0 ]]; then
    echo "Publish uses the last prepared preview. No file arguments are accepted." >&2
    exit 2
fi
for option in "$@"; do
    if [[ "$option" == --output-root* ]]; then
        echo "Set RF1_STRUCTURAL_OUT for both run and publish." >&2
        exit 2
    fi
done

if [[ ! -x "$python" ]]; then
    for exe in "${RF1_STRUCTURAL_PYTHON:-python3}" python3.12 python3.11 python3.10 python3.13; do
        if command -v "$exe" >/dev/null && "$exe" -c 'import sys; sys.exit(not ((3,10) <= sys.version_info < (3,14)))'; then
            "$exe" -m venv "$venv"
            break
        fi
    done
fi
if [[ ! -f "$venv/pyvenv.cfg" ]] || ! "$python" -c 'import sys; sys.exit(not (sys.prefix != sys.base_prefix and (3,10) <= sys.version_info < (3,14)))'; then
    echo "Use Python 3.10–3.13 with venv support. Set RF1_STRUCTURAL_PYTHON or RF1_STRUCTURAL_VENV if needed." >&2
    exit 2
fi
# An already provisioned environment can run entirely offline.
if ! "$python" - "$module/requirements.txt" <<'PY'
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path
import sys

try:
    for line in Path(sys.argv[1]).read_text().splitlines():
        if line.strip() and not line.startswith("#"):
            package, pinned = line.split("==")
            if version(package) != pinned:
                sys.exit(1)
except PackageNotFoundError:
    sys.exit(1)
PY
then
    "$python" -m pip install --disable-pip-version-check -r "$module/requirements.txt"
fi

if [[ "$action" == run ]]; then
    set -- --prepare-github "$@"
fi
exec "$python" -B "$module" "$action" --output-root "$out" "$@"
