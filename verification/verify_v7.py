"""Deterministic exact v7 replay. Verifies source hygiene, Endpoint7/Packed7 regeneration, all 6 v7 modules, and totals_v7.csv."""
import ast
from pathlib import Path
import re
import subprocess
import sys

V7_NAMED_LEAN = ('Endpoint7.lean', 'Field7.lean', 'Jet7.lean', 'Rate7.lean')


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
            if p.name in V7_NAMED_LEAN:
                assert sorted(re.findall(r'^theorem (\w+)', s, re.M)) == sorted(
                    re.findall(r'^#print axioms (\w+)', s, re.M)
                ), p
            if p.name == 'Packed7.lean':
                packed_ax = re.findall(r'^#print axioms (Packed\d+)$', s, re.M)
                assert len(packed_ax) == 75, len(packed_ax)
        if p.suffix in ('.c', '.cpp'):
            assert not re.search(r'\b(float|double|NDEBUG)\b|\d[.]\d', s), p
    ep = subprocess.run([sys.executable, '-B', 'endpoint7.py'], capture_output=True, check=True)
    assert ep.stdout == Path('Endpoint7.lean').read_bytes()
    pk = subprocess.run(
        [sys.executable, '-B', 'leanrows.py', '14', '16', '26'],
        capture_output=True,
        check=True,
    )
    assert pk.stdout == Path('Packed7.lean').read_bytes()
    print('SOURCE_LEAN_REGEN_V7_PASS', flush=True)


def check_totals():
    res = subprocess.run(
        [sys.executable, '-B', 'tables_v7.py'],
        capture_output=True,
        check=True,
    )
    assert res.stdout == Path('totals_v7.csv').read_bytes()
    print('TOTALS_V7_CSV_PASS', flush=True)


if __name__ == '__main__':
    audit()
    for name in ('contact7', 'hankel7', 'jet7', 'rate7', 'inverse7', 'field7'):
        subprocess.run([sys.executable, '-B', name + '.py'], check=True)
    check_totals()
