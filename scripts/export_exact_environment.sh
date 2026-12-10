#!/usr/bin/env bash
set -euo pipefail

output_dir="${1:-environment_lock}"
mkdir -p "${output_dir}"

python --version > "${output_dir}/python_version.txt" 2>&1
python -m pip freeze --all > "${output_dir}/pip_freeze.txt"

if command -v conda >/dev/null 2>&1; then
    conda env export --no-builds > "${output_dir}/conda_environment_no_builds.yml"
    conda list --explicit > "${output_dir}/conda_explicit.txt"
fi

python scripts/export_session_info.py "${output_dir}/session_info.json"
echo "Environment lock written to ${output_dir}"

