#!/usr/bin/env bash
set -euo pipefail

examples=$(cd -- "$(dirname -- "$0")/.." && pwd)
if [[ $# -lt 2 ]]; then
    printf 'Usage: run.sh {all|mesh|atmos-input|land-surface|land-init|run|resume|compare}\n' >&2
    exit 2
fi
case_name=$1
action=$2
shift 2
: "${MPAS_WORK:?Set MPAS_WORK to the MPAS-CoLM installation/work directory}"
export MPAS_CASES="${MPAS_CASES:-$MPAS_WORK/cases}"
export MPAS_DATA="${MPAS_DATA:-$MPAS_CASES/$case_name/data}"

case "$case_name" in
    china120|conus120) data_source=regional-era5 ;;
    global480) data_source=global-cfsr ;;
    *) printf 'Unknown case: %s\n' "$case_name" >&2; exit 2 ;;
esac

download_inputs() {
    if [[ "$data_source" == regional-era5 ]]; then
        export ERA5_TO_INT="${ERA5_TO_INT:-$MPAS_WORK/tools/era5_to_int}"
        export MPAS_LIMITED_AREA="${MPAS_LIMITED_AREA:-$MPAS_WORK/tools/MPAS-Limited-Area}"
        if [[ ! -d "$ERA5_TO_INT" ]]; then
            mkdir -p "$(dirname "$ERA5_TO_INT")"
            git clone https://github.com/NCAR/era5_to_int.git "$ERA5_TO_INT"
        fi
        if [[ ! -d "$MPAS_LIMITED_AREA" ]]; then
            mkdir -p "$(dirname "$MPAS_LIMITED_AREA")"
            git clone https://github.com/MPAS-Dev/MPAS-Limited-Area.git "$MPAS_LIMITED_AREA"
        fi
    fi
    printf 'Case data directory: %s\n' "$MPAS_DATA"
    python3 "$examples/fetch_inputs.py" "$data_source" "$@"
}

case "$action" in
    download) download_inputs "$@" ;;
    all)
        if [[ $# != 0 ]]; then
            printf 'Usage: run.sh all\n' >&2
            exit 2
        fi
        download_inputs
        for step in mesh atmos-input land-surface land-init run resume compare; do
            python3 "$examples/run_case.py" "$case_name" "$step"
        done
        ;;
    *) exec python3 "$examples/run_case.py" "$case_name" "$action" "$@" ;;
esac
