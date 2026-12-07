#!/usr/bin/env bash
# The global 480 km mesh and the UCAR CFSR sample for 2010-10-23 00 UTC.
set -euo pipefail
here=$(cd -- "$(dirname -- "$0")" && pwd)
exec bash "$here/../case.sh" "${here##*/}" download "$@"
