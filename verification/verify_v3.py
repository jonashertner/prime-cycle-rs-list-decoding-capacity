"""Deterministic exact v3 replay. Regenerate totals_v3.csv only with --write."""
import ast
import csv
import io
from collections import Counter
from itertools import product
from math import comb
from pathlib import Path
import re
import subprocess
import sys
from tracefield import prime
from decoder import eliminate, counts
import split as splitmod


def audit():
    for p in sorted(Path('.').iterdir()):
        if p.suffix not in ('.lean', '.py', '.c', '.md', '.sh', '.csv', '.txt', '.log', '.json'):
            continue
        s = p.read_text(encoding='utf-8')
        assert not any(ord(c) in (8211, 8212) for c in s), p
        if p.suffix == '.py':
            for v in ast.walk(ast.parse(s)):
                assert not isinstance(v, ast.Div), p
                if isinstance(v, ast.Constant):
                    assert type(v.value).__name__ not in ('float', 'complex'), p
                if isinstance(v, ast.Call) and isinstance(v.func, ast.Name):
                    assert v.func.id not in ('eval', 'exec', 'float', 'complex'), p
                if isinstance(v, ast.Name) and p.name not in ('packagecheck.py', 'verify.py'):
                    assert v.id not in ('eval', 'exec', 'float', 'complex'), p
        if p.suffix == '.c':
            assert not re.search(r'\b(float|double)\b|\d+\.\d', s), p
        if p.suffix == '.lean':
            assert not re.search(r'\b(sorry|axiom|admit|native_decide)\b', s), p
    print('exact source audit pass')


def direct(p):
    # Dense centered series powering and rectangular rank, independent of BM.
    top = (p - 3) // 2
    inv = [pow(2 * i + 1, -1, p) for i in range(top + 1)]
    prev = [1] + [0] * top
    best = 1
    for r in range(1, p // 2 + 1):
        u = []
        for n in range(top + 1):
            u.append((prev[n] - sum(u[n - j] * inv[j] for j in range(1, n + 1))) % p)
        prev = u
        for H in range(min((p - 3) // 6, p // 2 - r) + 1):
            a, b = H // 2, (H + r) // 2
            for g in range(1, min((p - 6 * H) // 3, p - 2 * (H + r)) + 1):
                c = (2 * H + r + g - 1) // 2
                mat = [[u[l - j] for j in range(a + 1)] for l in range(b + 1, c + 1)]
                if len(eliminate(mat, p)) != len(eliminate([row[1:] for row in mat], p)):
                    break
                best = max(best, g)
    return best


def sweep():
    rows = [tuple(map(int, r)) for r in csv.reader(Path('bounds.csv').read_text().splitlines())]
    assert [u[0] for u in rows] == [p for p in range(7, 5001) if prime(p)]
    assert len(rows) == 666
    assert Counter(r[1] for r in rows) == {2: 6, 3: 8, 4: 607, 5: 29, 6: 15, 7: 1}
    assert sum(r[-1] for r in rows) == 700600198
    legacy = csv.reader(io.StringIO(Path('generic.csv').read_text()))
    next(legacy)
    assert [tuple(map(int, r[:3])) for r in legacy] == [r[:3] for r in rows[:60]]
    for p, g, b, r, h, i, num in rows:
        assert num == sum(1 + 2 * min((p - 3) // 6, p // 2 - j) for j in range(1, p // 2 + 1))
        assert b == g - 1 + g % 2
        assert g <= 6 or p == 89
        assert p != 43 or g == 3
        if p <= 103:
            assert direct(p) == g
        if p >= 103:
            k = p // 2
            A = (111 * p + 159) // 160
            assert A * A < k * p and p + 2 * k + g < 3 * A
            assert 48 * 900 * A > 13615 * p + 32710 * k
    print('bounds.csv', len(rows), 'primes', sum(r[-1] for r in rows), 'profiles')
    print('historic profiles 60 agree, direct ranks through 103 agree')


def window():
    for s in range(3, 101):
        l = s + 8
        t = 1 << s
        b = 4096 * l * t * t + 1
        h = (1 << 26) * t ** 5 * l * l
        m = 4 * h * l + 1
        assert 8 * h <= 1 << (8 * l)
        assert 1000 * b * (8 * l + 1) * t ** 3 < 3 * h
        assert 4 * b * (8 * l + 1) * 8 * t < 3 * h
        assert 128 * l * 128 * t ** 4 < 3 * h
        assert 2 * (b - 2) > 9 * t * t * (2 * s + 7) and b >= 12 * t
        assert m > 8 * (2 * s + 8) and m > 64
    for p in (7, 11, 13):
        cnt = 0
        for a in product(range(2), repeat=p):
            w = sum(a)
            c = [p * x - w for x in a]
            corr = sum(sum(c[i] * c[(i + h) % p] for i in range(p)) ** 2 for h in range(p))
            v = sum(c[x] * a[(x + h) % p] * a[(x + 2 * h) % p] for x in range(p) for h in range(p))
            assert v ** 4 <= corr * p ** 5
            cnt += 1
        print('window Cauchy-Schwarz', p, cnt)
    print('partial strip parameter checks 3..100')


def spot_table_check():
    # Independently verify all 6 rows of the split-field spot witness table,
    # including collinearity determinant = 0 mod q for (2, 5), (3, 7), (8, 10) at p=23, q=301669.
    expected = [
        (17, 12343, 7684, (1, 5, 2, 7, 4, 6), 6, 11, 19, 2),
        (19, 419, 114, (1, 8, 2, 9, 6, 7), 8, 13, 17, -2),
        (23, 301669, 274344, (2, 5, 3, 7, 8, 10), 6, 13, 31, 8),
        (31, 29947, 23877, (1, 10, 2, 8, 7, 9), 14, 21, 7, -24),
        (31, 926963, 125642, (1, 13, 3, 6, 7, 14), 14, 21, 7, -24),
        (41, 115896013, 36347847, (1, 12, 4, 18, 7, 13), 12, 23, 37, -4),
    ]
    for p, q, z, data, k, A, m1, m2 in expected:
        assert splitmod.generator(p, q) == z
        assert len(set(data)) == 6
        t = [0] + [(pow(z, j, q) + pow(z, -j, q)) % q for j in range(1, p // 2 + 1)]
        pts = [((t[data[i]] + t[data[i + 1]]) % q, (t[data[i]] * t[data[i + 1]]) % q) for i in (0, 2, 4)]
        (x0, y0), (x1, y1), (x2, y2) = pts
        det = ((x1 - x0) * (y2 - y0) - (y1 - y0) * (x2 - x0)) % q
        assert det == 0, (p, q, data, det)
        got_A, _, _, _ = splitmod.chord_witness(p, q, k, z, data)
        assert got_A == A and A * A - k * p == m1 and A * A - (k + 1) * p == m2
    print('split spot table 6/6 collinearity det=0 verified')


def table():
    lines = [
        ('scope', 'parameter', 'quantity', 'numerator', 'denominator'),
        ('char0_all_triples', '7_to_5000_except_89', 'max_certified_excess', 6, 1),
        ('char0_all_triples', 89, 'max_certified_excess', 7, 1),
        ('char0_all_triples', 43, 'max_certified_excess', 3, 1),
        ('extension_7_power_6', 43, 'witness_excess', 3 * 31 - 43 - 42, 1),
        ('split_926963', 31, 'witness_excess', 3 * 21 - 31 - 28, 1),
        ('split_scan', 'first_above_square', 'witness_count', 20, 23),
        ('split_scan', 'first_above_cube', 'witness_count', 17, 23),
        ('split_scan', 'first_above_fourth', 'witness_count', 5, 23),
        ('extension_scan', 'minimal', 'verified_witness_count', 15, 30),
        ('structured_char0', 'sixth_from_9e22', 'D_over_p_strict', 4082, 10000),
        ('structured_char0', 'sixth_from_4e28', 'D_over_p_strict', 4179, 10000),
        ('structured_char0', 'cubic_from_1e16', 'D_over_p_strict', 4092, 10000),
        ('structured_finite', 'cubic_c3_s7', 'D_over_p_strict', 11, 27),
        ('structured_finite', 'sixth_c9_s7', 'D_over_p_strict', 11, 27),
        ('decoder', '2k_lt_p', 'agreement_sufficient', 111, 160),
    ]
    assert counts(48, 14, 66) == (900, 32710, 13615)
    for p in [103, 4999, 524287, 1000003]:
        assert prime(p)
        for c in (2, 3, 4):
            bits = (p ** c - 1).bit_length()
            b = p // (6 * bits)
            if p < 12 * bits:
                continue
            assert comb(p // 2 - b, p // 12) > (p ** c - 1) ** (b - 1)
            k = (p - 3) // 2
            A = (p + 2 * k + 2 * b) // 3
            lines.append(('all_containing_q_le_p_pow_' + str(c), p, 'half_rate_excess_lower', 3 * A - p - 2 * k, 1))
    profiles = [tuple(map(int, r)) for r in csv.reader(Path('bounds.csv').read_text().splitlines())]
    for power, last in ((2, 109), (3, 211), (4, 283), (5, 397), (6, 487)):
        missing = []
        for p, g, *_ in profiles:
            k = (p - 3) // 2
            A = (p + 2 * k + g) // 3 + 1
            b = 3 * A - p - 2 * k
            d = (p + b - k) // 3
            c = (b + 1) // 2
            m = (p + 2 * c - k) // 6
            top = p ** power - 1
            if d >= b >= 3 and d <= k and comb(p - b, d) > top ** (b - 1):
                assert k + 3 * d <= p + b
            elif m >= c >= 2 and 2 * m <= k and comb(p // 2 - c, m) > top ** (c - 1):
                assert k + 6 * m <= p + 2 * c and (p + 2 * k + 2 * c) // 3 >= A
            else:
                missing.append(p)
        assert max(missing) == last
        size = sum(p > last for p, *_ in profiles)
        lines.append(('finite_char0_strict_separation', 'q_le_p_pow_' + str(power), 'primes_above_' + str(last) + '_through_5000', size, 1))
        print('separated max common hits q <= p^', power, 'for primes above', last, 'through 5000', size)
    p = 4999
    assert all((q - 1) % p == 0 and prime(q) and p ** u < q <= p ** (u + 1)
               for u, q in enumerate((19997, 25034993, 124925069989), 1))
    for i, d, b, A in [(2, 878, 135, 3376), (3, 863, 90, 3361), (4, 856, 67, 3354)]:
        assert 2498 + 3 * d <= p + b and d >= b >= 3 and comb(p - b, d) > (p ** i - 1) ** (b - 1)
        assert (p + 2 * 2498 + b) // 3 == A and A > 3333
        lines.append(('finite_4999', 'q_le_p_pow_' + str(i), 'three_hits_at_least', A, 1))
    f = io.StringIO()
    csv.writer(f, lineterminator='\n').writerows(lines)
    if sys.argv[1:] == ['--write']:
        Path('totals_v3.csv').write_bytes(f.getvalue().encode())
    assert Path('totals_v3.csv').read_bytes() == f.getvalue().encode()
    print('totals_v3.csv exact comparison pass')


if __name__ == '__main__':
    audit()
    sweep()
    window()
    spot_table_check()
    table()
    for name in ['sixth', 'split', 'tracefield', 'shifts', 'decoder']:
        print('===', name, flush=True)
        subprocess.run([sys.executable, '-B', name + '.py'], check=True)
