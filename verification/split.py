"""Exact polynomial-size split fields on prime cycles."""
from itertools import combinations
from math import comb, isqrt

P = 31
Q = 926963
Z = 125642
K = 14
A = 21
F = [654656, 690467, 434423, 704231, 13000, 452977, 399051, 693755,
     33262, 117663, 712483, 305168, 566326, 711278, 1]
G = [495269, 567748, 544527, 867464, 593231, 65047, 349565, 791402,
     660483, 181131, 347854, 923809, 118044, 688480, 221650]
W = [0, 0, 0, 0, 0, 0, 0, 302921, 0, 0, 0, 0, 0, 0, 308007, 0,
     337659, 534785, 0, 915990, 883664, 76812, 144532, 61967,
     107916, 0, 0, 0, 0, 0, 0]


def prime(u):
    return u >= 2 and all(u % j for j in range(2, isqrt(u) + 1))


def generator(p, q):
    assert prime(p) and prime(q) and (q - 1) % p == 0
    z = next(v for u in range(2, q) if (v := pow(u, (q - 1) // p, q)) != 1)
    assert pow(z, p, q) == 1
    return z


def first_split(p, power):
    q = p ** power + p + 1
    while not prime(q):
        q += 2 * p
    return q


def trace_pairs(p, q, z):
    t = [0] + [(pow(z, j, q) + pow(z, -j, q)) % q for j in range(1, p // 2 + 1)]
    assert len(set(t[1:])) == p // 2
    return [(a, b, (t[a] + t[b]) % q, t[a] * t[b] % q)
            for a, b in combinations(range(1, len(t)), 2)]


def find(p, q, z):
    pairs = trace_pairs(p, q, z)
    for i, (a, b, s, t) in enumerate(pairs):
        slopes = {}
        for c, d, v, w in pairs[i + 1:]:
            if a == c or b == c or b == d:
                continue
            assert (v, w) != (s, t)
            slope = (w - t) * pow(v - s, -1, q) % q if v != s else q
            if slope in slopes:
                ans = (a, b, *slopes[slope], c, d)
                assert len(set(ans)) == 6
                return ans
            slopes[slope] = c, d
    return None


def mul(f, g, q):
    out = [0] * (len(f) + len(g) - 1)
    for i, u in enumerate(f):
        for j, v in enumerate(g):
            out[i + j] = (out[i + j] + u * v) % q
    return out


def ev(f, x, q):
    y = 0
    for a in reversed(f):
        y = (y * x + a) % q
    return y


def product(indices, z, q):
    f = [1]
    for j in indices:
        f = mul(f, [-pow(z, j, q), 1], q)
    return f


def aux_nonsingular(p, I, J, C):
    # A split-prime nonzero evaluation rules out zero in Q(zeta_p).
    q = 2 * p + 1
    while True:
        if prime(q):
            z = generator(p, q)
            a, b = product(I, z, q), product(J, z, q)
            v, w = (pow(z, i, q) for i in C[:2])
            if (ev(a, v, q) * ev(b, w, q) - ev(a, w, q) * ev(b, v, q)) % q:
                return q
        q += 2 * p
        assert q < 1000 * p


def witness(p, q, z, k, I, J, C):
    assert len(I) == len(J) and len(C) >= 2
    used = set(I + J + C)
    assert len(used) == len(I) + len(J) + len(C) and used <= set(range(p))
    assert len(C) <= len(I) <= k
    assert k + 3 * len(I) <= p + len(C)
    free = sorted(set(range(p)) - used)
    s = k - len(I)
    assert s <= len(free)
    a, b = product(I, z, q), product(J, z, q)
    x = pow(z, C[0], q)
    r = ev(a, x, q) * pow(ev(b, x, q), -1, q) % q
    h = product(free[:s], z, q)
    f, g = mul(a, h, q), mul(mul(b, h, q), [r], q)
    assert len(f) == len(g) == k + 1 and f != g and f[-1] and g[-1]
    goal = (p + 2 * k + len(C)) // 3
    extra = goal - k - len(C)
    assert 0 <= 2 * extra <= len(free) - s
    d1, d2 = free[s:s + extra], free[s + extra:s + 2 * extra]
    word, hits = [], [0, 0, 0]
    for j in range(p):
        x = pow(z, j, q)
        u, v = ev(f, x, q), ev(g, x, q)
        assert (u == 0) == (j in I or j in free[:s])
        assert (v == 0) == (j in J or j in free[:s])
        assert j not in C or u == v
        y = u if j in C or j in d1 else (v if j in d2 else 0)
        word.append(y)
        hits = [w + (y == z0) for w, z0 in zip(hits, (0, u, v))]
    assert min(hits) == goal and sum(hits) == p + 2 * k + len(C)
    return goal, f, g, word


def signed(xs, p):
    return [j for i in xs for j in (i, p - i)]


def chord_witness(p, q, k, z, data):
    assert len(set(data)) == 6 and min(data) > 0 and max(data) <= p // 2
    I, J, C = [signed(data[i:i + 2], p) for i in (0, 2, 4)]
    # Take representatives from different inverse pairs for the minor.
    C[1], C[2] = C[2], C[1]
    aux_nonsingular(p, I, J, C)
    a, f, g, w = witness(p, q, z, k, I, J, C)
    assert a * a > k * p
    return a, f, g, w


def spread(n, d):
    return sum(comb(n, j) << j for j in range(min(d, 2 * n + 1 - d) + 1))


def small_orientation():
    # Orientation count by enumeration and a split-prime certificate.
    for p in (7, 11, 13, 17):
        n = (p - 3) // 2
        for d in range(n + 1):
            dirs = {}
            for ss in combinations([0, *range(2, p - 1)], d):
                dirs[tuple((a in ss) - (p - a in ss) for a in range(2, n + 2))] = ss
            assert len(dirs) == spread(n, d)
            if d == n:
                assert len(dirs) == 3 ** n
        # Full distinct count over one large split prime proves a lower bound.
        q = first_split(p, 5)
        for _ in range(200):
            z = generator(p, q)
            ratios = {}
            for a in range(2, p - 1):
                x = pow(z, a, q)
                ratios[a] = (z - x) * pow(pow(z, -1, q) - x, -1, q) % q
            values = {1}
            for a in range(2, n + 2):
                assert ratios[a] * ratios[p - a] % q == z * z % q
                u = ratios[a] * pow(-z, -1, q) % q
                v = pow(u, -1, q)
                values = values | {j * u % q for j in values} | {j * v % q for j in values}
            if len(values) == 3 ** n:
                break
            q += 2 * p
            while not prime(q):
                q += 2 * p
        assert len(values) == 3 ** n
        print("orientations", p, q, len(values))


def collide(p, q, d, c):
    assert c >= 2 and comb(p // 2 - c, d) > (q - 1) ** (c - 1)
    z = generator(p, q)
    t = [0] + [(pow(z, j, q) + pow(z, -j, q)) % q for j in range(1, p // 2 + 1)]
    nodes = range(1, c + 1)
    ratios = {i: [(t[j] - t[i]) * pow(t[1] - t[i], -1, q) % q for j in range(2, c + 1)]
              for i in range(c + 1, len(t))}
    seen = {}
    for ss in combinations(ratios, d):
        v = [1] * (c - 1)
        for x in ss:
            v = [r * u % q for r, u in zip(v, ratios[x])]
        if tuple(v) in seen:
            aa, bb = set(ss), set(seen[tuple(v)])
            i, j = signed(sorted(aa - bb), p), signed(sorted(bb - aa), p)
            roots = signed(nodes, p)
            roots[1], roots[2] = roots[2], roots[1]
            aux_nonsingular(p, i, j, roots)
            k = p // 4 + c
            a = witness(p, q, z, k, i, j, roots)[0]
            assert a * a > k * p
            print("pigeonhole", p, q, d, c, k, a, len(seen), i, j)
            return
        seen[tuple(v)] = ss
    raise AssertionError


def ledger():
    print("split p power q z six_indices_or_none degree agreement")
    counts = [0, 0, 0, 0, 0]
    for p in range(11, 104, 2):
        if not prime(p):
            continue
        for power in (2, 3, 4):
            q = first_split(p, power)
            z = generator(p, q)
            data = find(p, q, z)
            if data is None:
                print("split", p, power, q, z, "-", 0, 0)
                continue
            k = max(j for j in range(4, (p - 3) // 2 + 1)
                    if ((p + 2 * j + 4) // 3) ** 2 > j * p)
            a = chord_witness(p, q, k, z, data)[0]
            counts[power] += 1
            print("split", p, power, q, z, ",".join(map(str, data)), k, a)
    assert counts[2:] == [20, 17, 5]
    print("split successes", counts[2:])


def parameter_check():
    # Sweep all integral bit lengths admitted by each of the two corollaries.
    count = 0
    for p in range(11, 308, 2):
        if not prime(p):
            continue
        # The normalized ratio (z-x)/(1-zx) is unchanged by inversion.
        q = first_split(p, 2)
        z = generator(p, q)
        for i in [0, *range(2, p - 1)]:
            x = pow(z, i, q)
            u, v = pow(z, -1, q), pow(x, -1, q)
            assert ((z - x) * (1 - u * v) - (u - v) * (1 - z * x)) % q == 0
        for ell in (2, 3, 5, 7, 101):
            if ell == p:
                continue
            h = next(j for j in range(1, p) if pow(ell, j, p) in (1, p - 1))
            assert 2 * h == len({t * pow(ell, j, p) % p
                                 for j in range(p - 1) for t in (1, -1)})
        for v, cutoff in ((8, 29), (12, 41)):
            if p < cutoff:
                continue
            for bits in range(p.bit_length(), p // v + 1):
                d = p // v
                c = (2 * p) // (v * bits)
                k = p // 4 + c if v == 8 else (p - 3) // 2
                assert 2 <= c <= d and d >= 3 and p // 2 - c >= 3 * d
                assert comb(p // 2 - c, d) >= comb(3 * d, d) >= 4 ** d
                assert 4 ** d > 2 ** (bits * (c - 1))
                assert 2 * d <= k and k + 6 * d <= p + 2 * c
                a = (p + 2 * k + 2 * c) // 3
                assert 3 * a - p - 2 * k >= 2 * c - 2
                if v == 8:
                    assert a * a > (k + int(c >= 5)) * p
                count += 1
    print("uniform parameter checks", count)


def check():
    parameter_check()
    assert Q > P ** 4 and A * A > K * P
    assert generator(P, Q) == Z
    data = find(P, Q, Z)
    assert data == (1, 13, 3, 6, 7, 14)
    assert (A, F, G, W) == chord_witness(P, Q, K, Z, data)
    print("split flagship", P, Q, Z, K, A, A * A - K * P)
    for p, q, k in [(17, 12343, 6), (19, 419, 8), (23, 301669, 6),
                    (31, 29947, 14), (41, 115896013, 12)]:
        z = generator(p, q)
        data = find(p, q, z)
        a = chord_witness(p, q, k, z, data)[0]
        print("split spot", p, q, z, data, k, a, a * a - k * p, a * a - (k + 1) * p)
    small_orientation()
    for p, power, c in [(37, 2, 2), (59, 3, 2), (73, 4, 2), (73, 2, 3), (103, 2, 3)]:
        collide(p, first_split(p, power), p // 8, c)
    ledger()


if __name__ == "__main__":
    check()
