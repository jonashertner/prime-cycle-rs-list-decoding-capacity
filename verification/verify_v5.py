"""Deterministic exact v5 replay. Verifies source hygiene, examples, CSVs, pure cycle controls, all 4 v5 modules, and totals_v5.csv."""
import ast
import csv
from itertools import combinations
import json
from math import comb
from pathlib import Path
import re
import subprocess
import sys
from cases import examples
from decode import divide, normalize, scale, shift, sub
from live import prefixes


def audit():
    assert __debug__ and sys.version_info >= (3, 12)
    for p in sorted(Path('.').iterdir()):
        if not p.is_file() or p.suffix not in (
            '.lean', '.py', '.c', '.cpp', '.md', '.sh', '.csv', '.jsonl', '.txt', '.log', '.json'
        ):
            continue
        s = p.read_text(encoding='utf-8')
        assert all(chr(c) not in s for c in (8211, 8212)), p
        if p.suffix == '.py':
            for x in ast.walk(ast.parse(s)):
                assert not isinstance(x, ast.Div), p
                if isinstance(x, ast.Constant):
                    assert type(x.value).__name__ not in ('float', 'complex'), p
                if isinstance(x, ast.Call) and isinstance(x.func, ast.Name):
                    assert x.func.id not in ('float', 'complex', 'eval', 'exec'), p
        if p.suffix == '.lean':
            assert not re.search(r'\b(sorry|axiom|unsafe|admit|native_decide)\b', s), p
        if p.suffix in ('.c', '.cpp'):
            assert not re.search(r'\b(float|double|NDEBUG)\b|\d[.]\d', s), p
    assert Path('examples.jsonl').read_text(encoding='utf-8') == ''.join(
        json.dumps(d, separators=(',', ':')) + '\n' for d in examples()
    )
    with open('benchmark.csv', encoding='utf-8') as f:
        a = list(csv.reader(f))
    with open('extended.csv', encoding='utf-8') as f:
        b = list(csv.reader(f))
    assert [v[:-1] for v in a] == b and all(int(v[-1]) >= 0 for v in a[1:])
    print('SOURCE_EXAMPLES_COUNTERS_V5_PASS', flush=True)


def check_pure_cycle_controls():
    total_div = 0
    for p in (7, 11, 13, 17):
        for i in range(p):
            for j in range(p):
                if i != j:
                    a = normalize([x**3 - 2 * x + i * j for x in range(p)])
                    t = divide(a, i, j)
                    assert sub(shift(t, i), shift(t, j)) == scale(a, p)
                    total_div += 1
    assert total_div == 580
    rotations = 0
    for n in range(3, 15):
        for e in range(1, n):
            for subset in combinations(range(n), e):
                assert any(
                    all(v * e <= n * (j - 1) for j, v in enumerate(sorted((i - a) % n for i in subset), 1))
                    for a in subset
                )
                rotations += 1
    assert rotations == 32736
    assert prefixes(43, 15, 8) == 916674 < comb(43, 8)
    for q in (2, 3, 5, 11, 173, 709, 32749, 32768):
        for a in (0, 1, q - 1, q, 2 * q * q - 1):
            recip = (1 << 32) // q
            v = a - q * ((a * recip) >> 32)
            assert 0 <= v < 2 * q and v % q == a % q
    print('PURE_CYCLE_CONTROLS_V5_PASS', total_div, rotations, 916674, flush=True)


def check_totals():
    res = subprocess.run(
        [sys.executable, '-B', 'tables_v5.py'],
        capture_output=True,
        check=True,
    )
    assert res.stdout == Path('totals_v5.csv').read_bytes()
    print('TOTALS_V5_CSV_PASS', flush=True)


if __name__ == '__main__':
    audit()
    for name in ('finite5', 'harmonic5', 'pad5', 'reciprocal5'):
        subprocess.run([sys.executable, '-B', name + '.py'], check=True)
    check_pure_cycle_controls()
    check_totals()
