"""Exact checks for the one-variable path, growth repair, and lattice correction."""
from fractions import Fraction as Q
from itertools import product
from math import comb, factorial, gcd, isqrt


def prime(p):
    return p > 1 and all(p % d for d in range(2, isqrt(p)+1))


def paths(primes):
    tested = 0
    for p in primes:
        for s in range(1, 18):
            d = s*(s+1)
            if d >= p:
                break
            # The p-step difference is triangular with diagonal p.
            assert gcd(factorial(d), p) == 1
            assert all(comb(p, i) % p == 0 for i in range(1, d+1))
            v = p-3
            poly = {(i, j): Q(2*i+3*j, p*factorial(i)*factorial(j))
                    for i in range(s+1) for j in range(s+1-i)}
            path = {}
            for i, j in poly:
                power = i+(s+1)*j
                assert power not in path and power <= d
                path[power] = sum(poly[i, l]*comb(l, j)*v**(l-j)
                                  for l in range(j, s+1-i))
            # Forget the constant, recover all mixed terms, and translate back.
            del path[0]
            for i, j in poly:
                if i+j:
                    assert poly[i, j] == sum(
                        path[i+(s+1)*l]*comb(l, j)*(-v)**(l-j)
                        for l in range(j, s+1-i))
            if p <= 31:
                assert len({(n, (pow(n, s+1, p)+a) % p)
                            for n in range(p) for a in range(p)}) == p*p
            tested += 1
    # Integer-valued does not imply integral monomial coefficients.
    assert Q(1, 2).denominator == 2 and all(a*(a-1) % 2 == 0 for a in range(-100, 101))
    return tested


def glue(W, p, t, i):
    # Positive support with the weakest threshold (one common upper face).
    graph = {}
    for x, h in W:
        key = (h[:i]+h[i+1:], (x+h[i]) % p)
        graph.setdefault(key, []).append(x)
    return {(other, x, y) for (other, _), origins in graph.items()
            for x in origins for y in origins}


def counter(p):
    assert prime(p)
    m = isqrt(isqrt(p**3))
    assert m**4 <= p**3 < (m+1)**4 and 2*m < p
    c = m*m*(p*p-4*m*m) // p**3
    S = p*m*m+(p*p-m*m)*c
    assert 2*c*p*p < S <= p**3
    cap = p*m*(2*m-1)
    if p <= 31:
        freq = {h: p if max(h) < m else c for h in product(range(p), repeat=2)}
        assert sum(freq.values()) == S
        W = [(x, h) for h, size in freq.items() if 2*size*p*p >= S for x in range(p)]
        assert all(len(glue(W, p, 2, i)) == cap for i in range(2))
    return m, c, S, cap


def fibers():
    checked = 0
    for p in range(2, 13):
        for mask in range(1, 1 << p):
            A = [i for i in range(p) if mask >> i & 1]
            r = [0]*p
            for x in A:
                for y in A:
                    r[(x-y) % p] += 1
            energy = sum(x*x for x in r)
            m = len(A)
            assert sum(r) == m*m
            assert m**4 <= sum(x > 0 for x in r)*energy
            for scale in [10, 20, 200]:
                if scale**2*energy <= (scale**2-1)*m**3:
                    continue
                B = {i for i, z in enumerate(r) if scale*z >= (scale-1)*m}
                D = {(i-j) % p for i in B for j in B}
                assert len(B)*scale >= (scale-1)*m
                assert len(D)*(scale-2) <= m*scale
                assert 2*len(D) < 3*len(B)
                assert D == {(i-j) % p for i in D for j in D}
            checked += 1
    return checked


def losses():
    checks = 0
    for t in range(1, 26):
        for den in [1, 2, 10, 101]:
            c = Q(1, den)
            rho = c*Q(1, 10*t)
            beta = rho**2*Q(1, 400)
            kappa = c*beta*Q(1, 1000*t*t)
            gain = (1-6*kappa)*(1-kappa)*(1+100*kappa)
            assert gain >= 1+kappa
            assert (1-rho)**t*(1-4*t*kappa-c*Q(1,10*t))**(t-1) >= 1-c*Q(1, 2)
            for delta in [Q(1, 2000), Q(1, 4), Q(1)]:
                a = kappa*delta
                gamma = kappa**3*delta**2
                nu = kappa**5*delta**4*Q(1, 100)
                # Clear a*gamma*delta in 12*nu/(a*gamma)+nu/delta.
                assert nu*(12*delta+a*gamma) <= kappa*delta**2*a*gamma*Q(13, 100)
                checks += 1
    return checks


def lattice():
    # (x,y) = (a,b+a/2), both checked in doubled coordinates.
    def member(x, y2):
        return (y2-x) % 2 == 0
    assert not member(1, 0) and member(1, 1)
    for x, y in product(range(-10, 11), repeat=2):
        assert member(2*x, 4*y) and member(x, 2*y+x)
        assert member(x, y) == (y == 2*((y-x)//2)+x)
    return 21**2


def kernels():
    # On p^2 points, compute both fiber kernels and the resulting average.
    count = 0
    for p in (3, 5, 7):
        points = list(product(range(p), repeat=2))
        source = {(x, y): Q(1 if (x*y+x+y) % 3 else -1) for x, y in points}
        for D in (1, 2, 6):
            u = source
            for i in (1, 0):
                v = {}
                for a in range(p):
                    fiber = [(a, z) if i else (z, a) for z in range(p)]
                    bumps = {x: Q((x[0]+2*x[1]+x[0]*x[1]) % p, p-1)
                             for x in fiber}
                    t = sum(bumps.values())*Q(1, p)
                    def entry(x, y):
                        b, c = bumps[x], bumps[y]
                        return sum(b*c*(1-t)**l+(1-b)*(1-c)*t**l for l in range(D))
                    deficit = 0
                    for x in fiber:
                        row = [entry(x, y) for y in fiber]
                        assert row == [entry(y, x) for y in fiber]
                        assert min(row) >= 0 and sum(row) <= p
                        deficit += 1-sum(row)*Q(1, p)
                        v[x] = Q(1, p)*sum(entry(x, y)*u[y] for y in fiber)
                    assert deficit == p*(t*(1-t)**D+(1-t)*t**D)
                    assert deficit*(D+1) <= 2*p
                    count += 1
                assert max(map(abs, v.values())) <= 1
                assert sum(a*a for a in v.values()) <= sum(a*a for a in u.values())
                u = v
    return count


def tests():
    primes = [p for p in range(7, 308) if prime(p)]
    print("harmonic6 primes", len(primes), "paths", paths(primes))
    for p in primes:
        if p >= 19:
            counter(p)
    p = 1000000007
    m, c, size, cap = counter(p)
    assert (m, c) == (5623413, 31618)
    assert 100*cap < 101*size and size*1000 < p**3 and size > 1000*p*p
    print("harmonic6 counter", p, m, c, size, cap)
    print("harmonic6 fibers", fibers(), "losses", losses(), "lattice", lattice(), "kernels", kernels())


if __name__ == "__main__":
    tests()
