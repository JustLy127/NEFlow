#!/usr/bin/env bash
# Interactive launcher. The prefix record is read as data and is never sourced.
set -euo pipefail
NEFLOW_BUNDLE=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
NEFLOW_MARKER="$NEFLOW_BUNDLE/.neflow-prefix"
NEFLOW_PREFIX=""
if [[ -L "$NEFLOW_MARKER" ]]; then
  printf '%s\n' 'A symbolic link cannot be used as the installation record.' >&2
  exit 2
fi
if [[ -f "$NEFLOW_MARKER" ]]; then
  IFS= read -r NEFLOW_PREFIX < "$NEFLOW_MARKER" || [[ -n "$NEFLOW_PREFIX" ]]
elif [[ -x "$NEFLOW_BUNDLE/NEFlow-installed/bin/neflow" ]]; then
  NEFLOW_PREFIX="$NEFLOW_BUNDLE/NEFlow-installed"
fi
if [[ -z "$NEFLOW_PREFIX" ]]; then
  printf '%s\n' 'No completed installation was found. Run bash install.sh in this directory first.' >&2
  exit 2
fi
case "$NEFLOW_PREFIX" in
  /*) ;;
  *) printf '%s\n' 'The installation record must contain an absolute path. Run the installation check again.' >&2; exit 2 ;;
esac
if [[ ! "$NEFLOW_PREFIX" =~ ^/[A-Za-z0-9_./-]+$ ]]; then
  printf '%s\n' 'The installation record has an invalid path. Keep the record and review the installation settings.' >&2; exit 2
fi
if [[ ! -x "$NEFLOW_PREFIX/bin/neflow" || ! -x "$NEFLOW_PREFIX/envs/analysis/bin/python" || ! -f "$NEFLOW_PREFIX/reports/INSTALLATION.json" ]]; then
  printf 'Completed installation not found at %s.\nKeep the current files and verify the installation directory.\n' "$NEFLOW_PREFIX" >&2
  exit 2
fi
"$NEFLOW_PREFIX/envs/analysis/bin/python" -I -B -c 'import json,sys;from pathlib import Path;r=Path(sys.argv[1]);s=json.loads((r/".neflow_install_state.json").read_text());d=json.loads((r/"reports/INSTALLATION.json").read_text());assert s.get("phase")=="COMPLETE" and d.get("installed") is True and d.get("version")=="1.5.2" and Path(d["workspace_root"]).resolve()==r.resolve(),"Installation is incomplete or the recorded directory does not match"' "$NEFLOW_PREFIX" || {
  printf '%s\n' 'The installation record failed validation. Keep the current directory and review the installer log.' >&2; exit 2;
}
export NEFLOW_UPLOAD_DIR="$NEFLOW_BUNDLE/inbox"
if [[ "$#" -eq 0 ]]; then
  set -- wizard
fi
exec "$NEFLOW_PREFIX/bin/neflow" "$@"
