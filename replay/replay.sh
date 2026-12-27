#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
python3 - <<'PY'
from pathlib import Path
import hashlib,sys
if sys.version_info<(3,10) or not __debug__:
    raise RuntimeError("Need Python 3.10+ without -O")
for line in Path('SHA256SUMS').read_text().splitlines():
    digest,name=line.split('  ',1)
    if hashlib.sha256(Path(name).read_bytes()).hexdigest()!=digest:
        raise ValueError("File mismatch for "+name)
print("File integrity passed.")
PY
base="$PWD"
testdir="$(mktemp -d)"
trap 'rm -rf "$testdir"' EXIT
cd "$testdir"
export PYTHONDONTWRITEBYTECODE=1
python3 "$base/checks.py" | tee verification.log
python3 "$base/graph_checks.py" | tee graph_verification.log
for item in verification.log cases.csv graph_verification.log graph_cases.csv; do
    cmp "$base/$item" "$item"
done
printf 'Replay matches the saved logs and tables.\n'
