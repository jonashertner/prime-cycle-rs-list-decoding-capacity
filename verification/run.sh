#!/bin/sh
set -eu
cd "$(dirname "$0")"
case "${1-}" in
    ""|--quick|--extended) ;;
    *) echo 'Use sh run.sh [--quick|--extended]' >&2; exit 2 ;;
esac
export LC_ALL=C PYTHONUTF8=1 PYTHONDONTWRITEBYTECODE=1
python=${PYTHON:-python3}
cc=${CC:-clang}
cxx=${CXX:-clang++}
if ! command -v "$cc" >/dev/null 2>&1; then
    cc=cc
fi
if ! command -v "$cxx" >/dev/null 2>&1; then
    cxx=c++
fi
if [ -n "${LEAN:-}" ]; then
    leanbin=$LEAN
elif command -v lean >/dev/null 2>&1; then
    leanbin=$(command -v lean)
else
    echo 'Set LEAN to Lean 4.24.0 through 4.37.x.' >&2
    exit 1
fi
"$leanbin" --version | grep -Eq 'version 4\.(2[4-9]|3[0-7])\.[0-9]+,'

"$python" -B - <<'PY'
from pathlib import Path
from hashlib import sha256
import sys
assert sys.version_info >= (3, 12) and __debug__
lines = Path('SHA256SUMS').read_text(encoding='utf-8').splitlines()
for line in lines:
    h, name = line.split('  ', 1)
    assert sha256(Path(name).read_bytes()).hexdigest() == h, name
assert {n.name for n in Path('.').iterdir() if n.is_file() and n.name != 'SHA256SUMS' and n.suffix != '.olean'} == {
    line.split('  ', 1)[1] for line in lines
}
print('HASHES_PASS', len(lines))
PY

out=$(mktemp -d)
trap 'rm -rf "$out"' EXIT

"$cc" -std=c99 -O3 -Wall -Wextra -Werror parity.c -o "$out/parity"
if [ "${1-}" = "--quick" ] || [ "${1-}" = "--extended" ]; then
    ("$out/parity" 7 307 && "$out/parity" 4987 4999) > "$out/table" &
    cjobs="$!"
else
    "$out/parity" 7 3400 > "$out/table" &
    cjobs="$!"
    "$out/parity" 3401 4180 > "$out/u" &
    cjobs="$cjobs $!"
    "$out/parity" 4181 4670 > "$out/v" &
    cjobs="$cjobs $!"
    "$out/parity" 4671 5000 > "$out/w" &
    cjobs="$cjobs $!"
fi

"$cxx" -std=c++17 -O3 -Wall -Wextra -Werror -pedantic H43.cpp -o "$out/h43"
"$out/h43" > "$out/h43.log" &
hjob="$!"

"$cxx" -std=c++17 -O3 -Wall -Wextra -Werror -pedantic cycle.cpp -o "$out/cycle"
(
    "$python" -B live.py "$out/cycle"
    "$python" -B triple5.py "$out/cycle"
) > "$out/cycle_v5.log" &
sjob="$!"

(
    for f in Certificates Bounds Field Arithmetic Parity43 Witness Strip \
             Descent Finite4 Reciprocal chirp harmonic4 pad4 \
             Cycle Finite5 Harmonic5 Pad5 Ratio \
             Finite6 Harmonic6 Pad6 Result6 Witness6 \
             Field7 Jet7 Rate7 Endpoint7 Rows Packed7; do
        "$leanbin" -s 65536 -o "$out/$f.olean" "$f.lean" > "$out/$f.ax" || exit 1
        if command -v leanchecker >/dev/null 2>&1; then
            LEAN_PATH="$out" leanchecker "$f" || exit 1
        fi
    done
    cat "$out/Certificates.ax" "$out/Bounds.ax" "$out/Field.ax" \
        "$out/Arithmetic.ax" "$out/Parity43.ax" "$out/Witness.ax" "$out/Strip.ax" \
        "$out/Descent.ax" "$out/Finite4.ax" "$out/Reciprocal.ax" \
        "$out/chirp.ax" "$out/harmonic4.ax" "$out/pad4.ax" \
        "$out/Cycle.ax" "$out/Finite5.ax" "$out/Harmonic5.ax" \
        "$out/Pad5.ax" "$out/Ratio.ax" \
        "$out/Finite6.ax" "$out/Harmonic6.ax" "$out/Pad6.ax" \
        "$out/Result6.ax" "$out/Witness6.ax" \
        "$out/Field7.ax" "$out/Jet7.ax" "$out/Rate7.ax" \
        "$out/Endpoint7.ax" "$out/Rows.ax" "$out/Packed7.ax" > "$out/axioms"
) &
ljob=$!

"$python" -B - <<'PY' > "$out/v1.log"
import verify
totals = verify.audit()
assert totals.encode('ascii') == open('totals.csv', 'rb').read()
print('EXACT_CONTROLS_PASS')
PY
cmp verification.txt "$out/v1.log"
echo V1_EXACT_CONTROLS_PASS

"$python" -B verify_v2.py > "$out/v2.log"
cmp verification_v2.txt "$out/v2.log"
echo V2_EXACT_CONTROLS_PASS

"$python" -B verify_v3.py > "$out/v3.log"
cmp verification_v3.txt "$out/v3.log"
echo V3_EXACT_CONTROLS_PASS

"$python" -B verify_v4.py > "$out/v4.log"
cmp verification_v4.txt "$out/v4.log"
echo V4_EXACT_CONTROLS_PASS

"$python" -B verify_v5.py > "$out/v5.log"
cmp verification_v5.txt "$out/v5.log"
echo V5_EXACT_CONTROLS_PASS

"$python" -B verify_v6.py > "$out/v6.log"
cmp verification_v6.txt "$out/v6.log"
echo V6_EXACT_CONTROLS_PASS

"$python" -B verify_v7.py > "$out/v7.log"
cmp verification_v7.txt "$out/v7.log"
echo V7_EXACT_CONTROLS_PASS

"$python" -B - <<'PY'
import search
rows = search.system(2, search.F(1, 5), search.F(4, 5), 2)
assert (len(rows), len(rows[0]), search.largest(rows, (0, 1))) == (1517, 3125, search.F(-1, 20))
print('RADIUS2_SEARCH_PASS 1517 3125 -1/20')
PY

wait "$hjob"
cmp h43.txt "$out/h43.log"
echo H43_CPP_EXACT_PASS

wait "$sjob"
cmp cycle_v5.txt "$out/cycle_v5.log"
echo CYCLE_CPP_EXACT_PASS

if [ "${1-}" = "--extended" ]; then
    "$python" -B live.py "$out/cycle" --bench --extended > "$out/bench"
    cut -d, -f1-10 "$out/bench" > "$out/counters"
    cmp extended.csv "$out/counters"
    echo EXTENDED_COUNTERS_PASS
fi

wait "$ljob"
cmp axioms.txt "$out/axioms"
test "$(grep -c 'does not depend on any axioms$' "$out/axioms")" -eq 228
echo LEAN_KERNEL_PASS_228

"$python" -B leanrows.py 14 | sed '/^q /i\
r 2 1 2' > "$out/Negative.lean"
if "$leanbin" -s 65536 -R "$out" "$out/Negative.lean" > "$out/rejected" 2>&1; then
    echo 'Corrupt row accepted' >&2
    exit 1
fi
grep -Fq "(kernel) declaration type mismatch, 'Packed140097'" "$out/rejected"
echo CORRUPT_ROW_REJECTED

for pid in $cjobs; do wait "$pid"; done
if [ "${1-}" = "--quick" ] || [ "${1-}" = "--extended" ]; then
    (head -n 60 bounds.csv; tail -n 3 bounds.csv) > "$out/small"
    cmp "$out/small" "$out/table"
    echo QUICK_REPLAY_63_PRIMES
else
    cat "$out/u" "$out/v" "$out/w" >> "$out/table"
    cmp bounds.csv "$out/table"
    echo FULL_REPLAY_666_PRIMES
fi

echo EXACT_DIFF_ZERO
