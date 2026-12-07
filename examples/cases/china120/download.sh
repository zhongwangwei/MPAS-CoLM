#!/usr/bin/env bash
# The regional 120 km parent mesh and ERA5 for 2001-01-01/02 UTC.
set -euo pipefail
here=$(cd -- "$(dirname -- "$0")" && pwd)
exec bash "$here/../case.sh" "${here##*/}" download "$@"
