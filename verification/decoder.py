"""Exact first-order prime-field reference and projection checks for decoder.md."""
from itertools import combinations, product
from math import comb, isqrt


def prime(n):
    return n > 1 and all(n % j for j in range(2, isqrt(n) + 1))


def cycle(n, ell):
    assert prime(n) and prime(ell) and (ell - 1) % n == 0
    root = next(pow(i, (ell - 1) // n, ell) for i in range(2, ell)
                if pow(i, (ell - 1) // n, ell) != 1)
    out = [pow(root, j, ell) for j in range(n)]
    assert len(set(out)) == n
    return out


def counts(m, c, b):
    cols = debt = rows = 0
    for degree in range(b + 1):
        tail = min(c, degree)
        cols += tail + 1
        debt += (tail + 1) * degree
        for level in range(degree - tail, m):
            rows += min(m - level, tail - max(0, degree - level) + 1)
    return cols, debt, rows


def eliminate(rows, ell):
    """Normalized echelon matrix indexed by pivot column."""
    piv = {}
    for src in rows:
        v = list(src)
        for i in range(len(v)):
            a = v[i] % ell
            if not a:
                continue
            if i not in piv:
                inv = pow(a, -1, ell)
                piv[i] = [inv * x % ell for x in v]
                break
            base = piv[i]
            for j in range(i, len(v)):
                v[j] = (v[j] - a * base[j]) % ell
    return piv


def interpolate(xs, ws, ell, k, A, m, c, b):
    cols = [(i, d - j, j)
            for d in range(b + 1) for j in range(min(d, c) + 1)
            for i in range(m * A - k * d + j)]
    bound = len(xs) * counts(m, c, b)[2]
    assert len(cols) > bound
    rows = {}
    for idx, (i, u, v) in enumerate(cols):
        for x, w in zip(xs, ws):
            for a in range(min(i + 1, m)):
                for j in range(min(u + 1, m - a)):
                    base = (comb(i, a) * pow(x, i-a, ell)
                            * comb(u, j) * pow(w, u-j, ell)) % ell
                    if base:
                        for t in range(min(j + 1, m - a - j)):
                            key = (x, a + j + t, j - t + v, t)
                            if key not in rows:
                                rows[key] = [0] * len(cols)
                            row = rows[key]
                            row[idx] = (row[idx] + base * comb(j, t)) % ell
    piv = eliminate(rows.values(), ell)
    assert len(piv) <= bound
    vec = [0] * len(cols)
    vec[next(i for i in range(len(cols)) if i not in piv)] = 1
    for i in sorted(piv, reverse=True):
        vec[i] = -sum(a * b for a, b in zip(piv[i], vec)) % ell
    assert all(sum(a * b for a, b in zip(row, vec)) % ell == 0
               for row in rows.values())
    return {e: v for e, v in zip(cols, vec) if v}, (len(cols), bound, len(piv))


def mul(a, b, ell, size):
    out = [0] * size
    for i, u in enumerate(a[:size]):
        if u:
            for j, v in enumerate(b[:size-i]):
                out[i+j] += u*v
    return [x % ell for x in out]


def at(poly, x, ell):
    y = 0
    for a in reversed(poly):
        y = (y * x + a) % ell
    return y


def sep(poly, s, ell):
    out = {}
    for key, c in poly.items():
        e = list(key)
        if e[s+1]:
            v = c * e[s+1] % ell
            assert v
            e[s+1] -= 1
            out[tuple(e)] = v
    return out


def sub(poly, x, c, depth, ell):
    z = [(i * c[i]) % ell for i in range(1, len(c))]
    table = []
    for j, coeffs in enumerate(([x, 1], c, z)):
        powers = [[1]]
        for _ in range(max(e[j] for e in poly)):
            powers.append(mul(powers[-1], coeffs, ell, depth+1))
        table.append(powers)
    v = 0
    for (a, b, d), u in poly.items():
        yz = mul(table[1][b], table[2][d], ell, depth+1)
        v += u * sum(t * yz[depth-i] for i, t in enumerate(table[0][a]))
    return v % ell


def local(poly, x, ell):
    groups = {}
    for (i, u, v), a in poly.items():
        key = (u, v)
        groups[key] = (groups.get(key, 0) + a * pow(x, i, ell)) % ell
    return lambda b, c: sum(t * pow(b, u, ell) * pow(c, v, ell)
                             for (u, v), t in groups.items()) % ell


def recover(poly, xs, ws, ell, k, A):
    """Enumerate regular seeds over a small prime field, use all singular strata."""
    assert ell > max(k, max(u + v for _, u, v in poly))
    assert len(xs) == len(set(xs)) == len(ws) and k < A
    output = set()
    provenance = {}
    layer = 0
    while any(u or v for _, u, v in poly):
        s = int(any(v for _, _, v in poly))
        derivative = sep(poly, s, ell)
        anchors = 1 + max(i + k*u + (k-1)*v for i, u, v in derivative)
        assert anchors <= ell
        for x in range(anchors):
            eq, dif = local(poly, x, ell), local(derivative, x, ell)
            for seed in product(range(ell), repeat=s+1):
                b, z = seed[0], seed[s]
                if eq(b, z):
                    continue
                h = dif(b, z)
                if not h:
                    continue
                coeffs = list(seed)
                for j in range(s+1, k+1):
                    rem = sub(poly, x, coeffs, j-s, ell)
                    coeffs.append(-rem * pow(comb(j, s) * h, -1, ell) % ell)
                hits = sum(at(coeffs, a-x, ell) == w for a, w in zip(xs, ws))
                if hits >= A:
                    f = tuple(sum(comb(j, t) * pow(-x, j-t, ell) * coeffs[j]
                                  for j in range(t, k+1)) % ell for t in range(k+1))
                    output.add(f)
                    provenance.setdefault(f, set()).add(layer)
        poly = derivative
        layer += 1
    return output, provenance


def decode(xs, ws, ell, k, A, m, c, b):
    poly, stats = interpolate(xs, ws, ell, k, A, m, c, b)
    return recover(poly, xs, ws, ell, k, A)[0], stats


def projection_test():
    # Reject evaluation-only compressions over F_2. Test formal diagonal weights.
    checked = [(2, 3, 3), (3, 2, 3)]
    count = 0
    for ell, n, m in checked:
        for data in product(range(ell), repeat=n*m):
            a = [data[i*m:(i+1)*m] for i in range(n)]
            rank = len(eliminate(a, ell))
            for r in range(1, min(n, m)+1):
                pairs = [(ii, jj) for ii in combinations(range(n), r)
                         for jj in combinations(range(m), r)
                         if len(eliminate([[a[i][j] for j in jj] for i in ii], ell)) == r]
                assert bool(pairs) == (rank >= r)
                if pairs:
                    scores = [(sum(ii), sum(jj)) for ii, jj in pairs]
                    assert scores.count(min(scores)) == 1
            count += 1
    # All weights evaluate identically at the only nonzero binary scalar.
    assert (1 + 1) % 2 == 0 and len(eliminate([[1, 1]], 2)) == 1
    return count


def test():
    assert counts(48, 14, 66) == (900, 32710, 13615)
    assert 48*900*111 == (13615+32710//2)*160
    primes = [n for n in range(11, 104) if prime(n)]
    strict = []
    for n in primes:
        ell = next(t*n+1 for t in range(2, 2*n+1) if prime(t*n+1))
        xs = cycle(n, ell)
        k = (n-1)//2
        A = (111*n+159)//160
        assert A > k and 43200*A > 13615*n+32710*k
        if A*A < k*n:
            strict.append(n)
        # Distinct hits, including cancellation of intermediate coefficients
        # in positive characteristic. Check the full product criterion.
        for hit in (A-1, A, n):
            f = [i*i+5 for i in range(k+1)]
            poly = [1]
            for j, x in enumerate(xs):
                actual = at(f, x, ell)
                w = (actual + int(j >= hit)) % ell
                poly = mul(poly, [(actual-w) % ell, 1], ell, len(poly)+1)
            assert next(i for i, a in enumerate(poly) if a) == hit
    print("C first-order ledger", *counts(48, 14, 66))
    print("C product checks", 3*len(primes), "strict rounded half-degree primes", *strict)
    print("C compression matrices", projection_test())
    xs = cycle(13, 53)
    fs = [(2, 3, 7), (4, 5, 0)]
    ws = [at(fs[0], x, 53) if j < 6 else at(fs[1], x, 53) for j, x in enumerate(xs)]
    assert 5*5 < 13*2
    sol = {f for f in product(range(53), repeat=3)
           if sum(at(f, x, 53) == w for x, w in zip(xs, ws)) >= 5}
    got, stats = decode(xs, ws, 53, 2, 5, 4, 2, 10)
    assert got == sol and set(fs) <= sol
    print("C H13 F53 columns,bound,rank", *stats, "exhaustive solutions", *sorted(sol))
    # A repeated leading factor forces three singular descents and an order drop.
    # Q=(Z-3-14X)^3(Y-4-5X). Ordinary first-coordinate assumptions lose both.
    mon = {(0, 0, 0): 1}
    for other in ([{(0, 0, 1): 1, (0, 0, 0): -3, (1, 0, 0): -14}]*3
                  + [{(0, 1, 0): 1, (0, 0, 0): -4, (1, 0, 0): -5}]):
        new = {}
        for t, a in mon.items():
            for u, b in other.items():
                key = tuple(i+j for i, j in zip(t, u))
                new[key] = (new.get(key, 0)+a*b) % 53
        mon = {key: v for key, v in new.items() if v}
    got, path = recover(mon, xs, ws, 53, 2, 5)
    assert set(fs) <= got <= sol and path[fs[0]] == {2} and path[fs[1]] == {3}
    print("C repeated-factor layers", min(path[fs[0]]), min(path[fs[1]]))
    # Cyclotomic support is spoiled by reduction at 53 and preserved at 79.
    # Compute Q(zeta_13) values in the basis 1,...,zeta^11 using Phi_13.
    def cyclo(f, j, shift):
        a = [shift]+[0]*12
        for i, v in enumerate(f):
            a[(i*j) % 13] += v
        return [v - a[12] for v in a[:12]]
    word = [cyclo(fs[int(j > 6)], j, 53 * int(j == 0)) for j in range(13)]
    exact = [[j for j, w in enumerate(word) if cyclo(f, j, 0) == w] for f in fs]
    assert exact == [list(range(1, 7)), list(range(7, 13))]
    for ell in (53, 79):
        xs = cycle(13, ell)
        ww = [at(v, xs[1], ell) for v in word]
        reduced = [[j for j, x in enumerate(xs) if at(f, x, ell) == ww[j]] for f in fs]
        assert reduced == (exact if ell == 79 else [[0]+exact[0], [2]+exact[1]])


if __name__ == "__main__":
    test()
