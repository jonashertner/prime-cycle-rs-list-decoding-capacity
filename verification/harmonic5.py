"""Finite checks behind the jet comparison. No external theorem is certified here."""
from fractions import Fraction
from math import comb, isqrt
from itertools import product


def mul(a, b, p):
    x, y, z = a
    u, v, w = b
    return ((x+u) % p, (y+v) % p, (z+w+x*v) % p)


def jet(c, n, p):
    a, b, d, e, f, g, h = c
    return ((a+b*n) % p, (d+e*n) % p, (f+g*n+h*comb(n, 2)) % p)


def shift(c, d, p):
    a, b, v, e, f, g, h = c
    return ((a+b*d) % p, b, (v+e*d) % p, e,
            (f+g*d+h*comb(d, 2)) % p, (g+h*d) % p, h)


def increment(n, i, j, t, p):
    return tuple((t*comb(n, j)) % p if k == i else 0 for k in range(3))


def tests():
    primes = [p for p in range(7, 308) if all(p % k for k in range(2, isqrt(p)+1))]
    shifts = 0
    mixtures = 0
    for p in primes:
        for d in range(1, 7):
            for r in range(1, 5):
                c = tuple(pow(2*i+r, d+2, p) for i in range(7))
                assert shift(c, d, p)[1::2][:2] == c[1::2][:2]
                assert shift(c, d, p)[6] == c[6]
                for n in range(6):
                    assert jet(c, n+d, p) == jet(shift(c, d, p), n, p)
                    for i, j in [(2, 0), (2, 1), (0, 0), (1, 0)]:
                        l = increment(n+d, i, j+1, r, p)
                        a = increment(n, i, j+1, r, p)
                        b = increment(n, i, j, r*d, p)
                        rhs = mul(a, b, p)
                        if j == 1:
                            rhs = mul(rhs, (0, 0, r*comb(d, 2)), p)
                        assert l == rhs
                        assert mul(l, jet(c, n+d, p), p) == mul(rhs, jet(c, n+d, p), p)
                        shifts += 1
            # Two distinct affine coordinates give two independent uniforms.
            for x in range(p):
                y = (x*x+x+1) % p
                u = ((y-x)*pow(d, -1, p)) % p
                assert (x+u*d) % p == y
        # The p=7 complete census probes all (a,u), not just sample values.
        if p == 7:
            for i, j in product(range(p), repeat=2):
                if i != j:
                    assert len({((a+i*u) % p, (a+j*u) % p)
                                for a, u in product(range(p), repeat=2)}) == p*p
        for i in range(1, 11):
            for j in range(i+1):
                # xi(n^l)=n^l evaluated at n=p+1, divided by p for a rational test.
                n = p+1
                md = sum((-1)**(i-a-u) * comb(i-j, a) * comb(j, u)
                         * (comb(a+n*u, i) + comb(a+n*u, i-1))
                         for a in range(i-j+1) for u in range(j+1))
                assert Fraction(md, p) == Fraction(n**j, p)
                mixtures += 1
    assert mul((1, 0, 0), (0, 1, 0), 7) != mul((0, 1, 0), (1, 0, 0), 7)
    print('jet primes', len(primes), 'shears', shifts, 'mixed differences', mixtures)


def budget():
    count = 0
    for b, M in product([65536, 100000, 10**7], [2, 3, 4, 6, 8]):
        h = M*M+1
        J = 10000*b*M
        t0 = (100000*b*J*h)**(5*h)
        t = t0*t0
        assert 5*32*b < t0
        assert (200*b*J)**h*(h+6)*b*b < t0
        assert h*(2000*b)**2*4 < t**7
        assert J > 1000*b
        # e is represented in units 1/sqrt(tau).
        e = 10*J*(h+6)
        for _ in range(1, h):
            d = h+3
            raw = J*(2*d+1+4*b*(2*(h+6)+4+2*e+2*d))
            e = 100*b*J*(e+h+6)
            assert raw <= e
        assert e*b*b < t0
        assert (2*10**9*b*b + 1).bit_length() < b
        count += 1
    assert 3*2000**2 < 10**9
    print('jet error recurrences', count, 'PASS')


if __name__ == '__main__':
    tests()
    budget()
