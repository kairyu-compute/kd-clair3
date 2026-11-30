#!/usr/bin/env bash
SCRIPT_PATH="$(dirname "$(readlink -f "$0")")"

set -e -o pipefail

PYTHON_BIN="${KD_CLAIR3_PYTHON:-python3}"

# Pass all arguments directly to run_clair3.py which handles
# argument parsing, validation, default values, and pipeline execution
exec "${PYTHON_BIN}" "${SCRIPT_PATH}/run_clair3.py" "$@"
