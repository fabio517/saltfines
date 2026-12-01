# Shared locations for the shell launchers under reproducibility/ (the Python side is paths.py; same variables).
# Usage, from any launcher:   source "<path to>/env.sh"
# Every variable keeps a value already set in the environment.
_ENV_SH_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export SALTFINES_REPRO_ROOT="${SALTFINES_REPRO_ROOT:-$_ENV_SH_DIR}"
export SALTFINES_REPRO_OUTPUT="${SALTFINES_REPRO_OUTPUT:-$SALTFINES_REPRO_ROOT/output}"
export SALTFINES_SRC="${SALTFINES_SRC:-$(dirname "$SALTFINES_REPRO_ROOT")}"
export PYTHON="${PYTHON:-python3}"
export PHREEQC="${PHREEQC:-$(command -v phreeqc || echo /usr/local/bin/phreeqc)}"
export PHREEQC_DATABASE_DIR="${PHREEQC_DATABASE_DIR:-/usr/local/share/doc/phreeqc/database}"
export MATLAB="${MATLAB:-matlab}"
export MRST_ROOT="${MRST_ROOT:-$SALTFINES_REPRO_ROOT/external/MRST-2026a}"
unset _ENV_SH_DIR
