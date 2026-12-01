#!/usr/bin/env bash
set -euo pipefail
script_dir="$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)"
package_root="$(dirname -- "$script_dir")"
if [ "$#" -ne 1 ]; then
  echo "Usage: bash scripts/install_environment.sh /absolute/path/to/new_conda_environment" >&2
  exit 2
fi
case "$1" in /*) ;; *) echo "Environment prefix must be absolute" >&2; exit 2;; esac
if [ -e "$1" ]; then echo "Refusing to modify an existing environment: $1" >&2; exit 2; fi
command -v conda >/dev/null || { echo "Install Conda first, or use the explicit lock with your compatible package manager." >&2; exit 2; }
conda create --yes --prefix "$1" --file "$package_root/environment/conda-linux-64.explicit.txt"
"$1/bin/Rscript" --vanilla "$package_root/scripts/check_installation.R"
