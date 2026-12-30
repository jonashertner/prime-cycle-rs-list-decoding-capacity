"""Exact finite checks for the period, finite-difference and correlation steps."""
from fractions import Fraction as F
from itertools import product
from math import factorial
from random import Random


def choose(z, k):
    out = F(1, factorial(k))
    for j in range(k):
        out *= z - j
    return out


def periods():
    # R with its usual lattice and a level-one coordinate. Dual quadratic test.
    witness = []
    for p in (5, 7, 11, 13, 17, 19):
        a = p
        y0 = choose(F(-1, a), 2)
        y1 = choose(F(-1 - a, a), 2)
        y2 = choose(F(-1 - a**2, a), 2)
        assert (y1 - y0).denominator == a
        assert (y2 * a).denominator == a
        assert (y2 * a**2).denominator == 1
        witness.append((p, y2 * a))
    n = 0
    for p in (5, 7, 11, 17):
        for k in (1, 2):
            a = p**k
            for t in range(1, min(8, p)):
                for x in (-19, -1, 0, 1, 4, 20):
                    for j in range(t):
                        y = choose(F(x, a), j)
                        assert (y * a**(t - 1)).denominator == 1
                        for r in range(1, min(8, p)):
                            delta = (choose(x + a**t, r) - choose(x, r)) * F(1, a)
                            assert (delta * y).denominator == 1
                            n += 1
    print('period checks', n, 'old obstruction p=5', witness[0][1])


def isolates():
    n = 0
    for k in range(1, 9):
        for r in range(1, k + 1):
            for i in range(1 << k):
                w = i.bit_count()
                if w > r:
                    continue
                shifts = [lambda j, b=b: (j >> b) & 1 for b in range(k) if i >> b & 1]
                shifts.extend(lambda j, c=c: j.bit_count() - c for c in range(w+1, r+1))
                assert len(shifts) == r
                assert all(1 <= abs(s(i)) <= r for s in shifts)
                assert all(i == j or any(not s(j) for s in shifts)
                           for j in range(1 << k) if j.bit_count() <= r)
                n += 1
    print('cube isolation patterns', n)


def conv(f, g):
    n = len(f)
    return [sum(f[i]*g[(i+t) % n] for i in range(n)) for t in range(n)]


def autocorr():
    # Exact group-ring calculation at primitive roots. For an autocorrelation
    # of f, inner product with a character equals squared Fourier magnitude.
    rng = Random(72031)
    n = 0
    for p in (3, 5, 7, 11, 13):
        for _ in range(50):
            f, g = ([rng.randint(-5,5) for _ in range(p)] for _ in range(2))
            lhs = sum(x*y for x, y in zip(conv(f, f), conv(g, g)))
            rhs = sum(x*x for x in conv(f, g))
            assert lhs == rhs
            for h in range(p):
                aa = [0]*p
                bb = [0]*p
                for i, j in product(range(p), repeat=2):
                    aa[(h*(j-i)) % p] += f[i]*f[j]
                for t, val in enumerate(conv(f, f)):
                    bb[(t*h) % p] += val
                assert aa == bb
                n += 1
    print('autocorrelation identities', n)


def action():
    # Integer Heisenberg group; (a,b,c) is the unitriangular matrix
    # with entries 12=a, 23=b, 13=c.
    def mul(g, h):
        a, b, c = g
        x, y, z = h
        return a+x, b+y, c+z+a*y
    def w(g):
        return g[2]
    o = (0, 0, 0)
    h = (1, 0, 0)
    k = (0, 1, 0)
    # Translating the input on the wrong side reverses h k.
    assert w(mul(mul(o, k), h)) == 0
    assert w(mul(o, mul(h, k))) == 1
    for g in product(range(-2, 3), repeat=3):
        for i, j in product((o, h, k, g), repeat=2):
            assert w(mul(i, mul(j, g))) == w(mul(mul(i, j), g))


if __name__ == '__main__':
    action()
    periods()
    isolates()
    autocorr()
