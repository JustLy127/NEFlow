#!/usr/bin/env bash
# Launch the Linux source installer with the site-selected CPython.
set -euo pipefail
checkout=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
interpreter=${NEFLOW_PYTHON:-python3.12}
if [[ -z "${NEFLOW_PYTHON:-}" ]] && ! command -v "$interpreter" >/dev/null 2>&1; then
    interpreter=python3
fi
if ! command -v "$interpreter" >/dev/null 2>&1 ||
   ! "$interpreter" -I -B -c 'import sys; sys.exit(sys.implementation.name != "cpython" or sys.version_info[:2] != (3, 12))' 2>/dev/null; then
    printf '%s\n' 'Load CPython 3.12.x (reference 3.12.9), or set NEFLOW_PYTHON to its executable path and rerun bash install.sh.' >&2
    exit 2
fi
exec "$interpreter" -I -B "$checkout/installer.py" "$@"
