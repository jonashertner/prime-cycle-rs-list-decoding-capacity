#!/bin/sh
set -eu
cd "$(dirname "$0")"
case "${1-}" in
  ""|--quick) ;;
  *) echo 'Use sh run.sh [--quick]' >&2; exit 2 ;;
esac
export LC_ALL=C
export PYTHONUTF8=1
export PYTHONDONTWRITEBYTECODE=1
python=${PYTHON:-python3}
if [ -n "${LEAN:-}" ]; then
  leanbin=$LEAN
elif command -v lean >/dev/null 2>&1; then
  leanbin=lean
elif [ -x /tmp/lean-4.24.0-linux/bin/lean ]; then
  leanbin=/tmp/lean-4.24.0-linux/bin/lean
else
  echo 'Lean 4.24.0 or 4.37.1 required. Set LEAN to its executable.' >&2
  exit 1
fi
"$leanbin" --version | grep -E 'version 4\.(24\.0|37\.1),'
"$python" -B - <<'PY'
import hashlib,sys
from pathlib import Path
if sys.version_info<(3,12) or not __debug__:
    raise SystemExit("Use Python 3.12 or later with assertions enabled")
for line in Path('SHA256SUMS').read_text().splitlines():
    h,name=line.split('  ',1)
    assert hashlib.sha256(Path(name).read_bytes()).hexdigest()==h,name
print('HASHES_PASS')
PY
out=$(mktemp -d)
trap 'rm -f "$out/log1" "$out/log2" "$out/lean"; rmdir "$out"' EXIT
(
  "$leanbin" -s 65536 Certificates.lean
  "$leanbin" -s 65536 Bounds.lean
  "$leanbin" -s 65536 Field.lean
) > "$out/lean" &
job=$!
"$python" -B verify.py > "$out/log1" || { cat "$out/log1"; wait "$job"; exit 1; }
"$python" -B verify_v2.py > "$out/log2" || { cat "$out/log2"; wait "$job"; exit 1; }
"$python" -B - <<'PY'
from search import F, system, largest
rows = system(2, F(1,5), F(4,5), 2)
assert (len(rows), len(rows[0]), largest(rows, (0,1))) == (1517, 3125, F(-1,20))
PY
wait "$job" || { cat "$out/lean"; exit 1; }
cmp axioms.txt "$out/lean"
test "$(grep -c "does not depend on any axioms$" "$out/lean")" -eq 51
echo 'LEAN_KERNEL_PASS 51'
cmp verification.txt "$out/log1"
cmp verification_v2.txt "$out/log2"
cat "$out/log1"
echo '--- v2 ---'
cat "$out/log2"
echo 'RADIUS2_SEARCH_PASS 1517 3125 -1/20'
echo EXACT_DIFF_ZERO
