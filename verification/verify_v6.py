"""Deterministic exact v6 replay. Verifies source hygiene, Witness6 Lean row/packing bounds, all 7 v6 modules, and totals_v6.csv."""
import ast
from math import factorial
from pathlib import Path
import re
import subprocess
import sys
from witness6 import read

V6_LEAN = ('Finite6.lean', 'Harmonic6.lean', 'Pad6.lean', 'Result6.lean', 'Witness6.lean')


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
            if p.name in V6_LEAN:
                assert sorted(re.findall(r'^theorem (\w+)', s, re.M)) == sorted(
                    re.findall(r'^#print axioms (\w+)', s, re.M)
                ), p
        if p.suffix in ('.c', '.cpp'):
            assert not re.search(r'\b(float|double|NDEBUG)\b|\d[.]\d', s), p
    wsrc = Path('Witness6.lean').read_text(encoding='utf-8')
    for l, w in [(4, 8), (7, 17), (7, 19)]:
        rows = read(l, w)
        assert l * factorial(w) * sum(abs(x) for _, coeff in rows for x in coeff) < 2**110
        if l == 7:
            block = wsrc.split('def w' + str(w) + ' : List Row := ')[1].split('theorem')[0]
            literals = ast.literal_eval(block.strip())
            assert [(v, [x - y for x, y in zip(pos, neg)]) for v, pos, neg in literals] == [
                (v, coeff) for v, coeff in rows
            ]
    print('SOURCE_LEAN_ROWS_PACKING_V6_PASS', flush=True)


def check_totals():
    res = subprocess.run(
        [sys.executable, '-B', 'tables_v6.py'],
        capture_output=True,
        check=True,
    )
    assert res.stdout == Path('totals_v6.csv').read_bytes()
    print('TOTALS_V6_CSV_PASS', flush=True)


if __name__ == '__main__':
    audit()
    for name in ('witness6', 'patch6', 'third6', 'small6', 'pad6', 'harmonic6', 'finite6'):
        subprocess.run([sys.executable, '-B', name + '.py'], check=True)
    check_totals()
