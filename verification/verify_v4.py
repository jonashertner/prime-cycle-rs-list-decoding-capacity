"""Deterministic exact v4 replay. Verifies source hygiene, all 7 v4 modules, and totals_v4.csv."""
import ast
import io
from pathlib import Path
import re
import subprocess
import sys
import tables


def audit():
    assert __debug__ and sys.version_info >= (3, 12)
    for p in sorted(Path('.').iterdir()):
        if not p.is_file() or p.suffix not in (
            '.lean', '.py', '.c', '.cpp', '.md', '.sh', '.csv', '.txt', '.log', '.json'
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
    print('SOURCE_AUDIT_V4_PASS', flush=True)


def check_totals():
    buf = io.StringIO()
    tables.write(buf)
    assert buf.getvalue().encode('ascii') == Path('totals_v4.csv').read_bytes()
    print('TOTALS_V4_CSV_PASS', flush=True)


if __name__ == '__main__':
    audit()
    for name in ('chirp', 'support4', 'pad4', 'harmonic4', 'jets4', 'profile4', 'finite4'):
        subprocess.run([sys.executable, '-B', name + '.py'], check=True)
    check_totals()
