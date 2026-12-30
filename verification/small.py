"""Exact finite checks of the families in small.md."""
from collections import Counter
from math import comb, isqrt


def prime(n):
    return n > 1 and all(n % j for j in range(2, isqrt(n) + 1))


def base(q):
    if q < 2:
        return None
    l = next((j for j in range(2, isqrt(q) + 1) if q % j == 0), q)
    while q % l == 0:
        q //= l
    return l if q == 1 else None


class Field:
    """Coefficient digits start with the constant in the units place."""

    def __init__(self, q):
        l = base(q)
        assert l and prime(l)
        self.q = q
        self.l = l
        if q == l:
            gen = next(a for a in range(2, q) if len({pow(a, i, q) for i in range(q - 1)}) == q - 1)
            step = lambda x: gen * x % q
        else:
            # If q = l^m then X^m equals the polynomial encoded in c.
            c = {8: 3, 32: 5, 128: 3, 256: 29, 512: 17, 65536: 45, 27: 5,
                 81: 4, 125: 7, 25: 8, 121: 14, 361: 24, 4913: 20}[q]

            def step(x):
                high, low = divmod(l * x, q)
                return self.add(low, c, high)
        self.exp = [1]
        for _ in range(q - 2):
            self.exp.append(step(self.exp[-1]))
        assert step(self.exp[-1]) == 1
        self.log = {x: i for i, x in enumerate(self.exp)}
        assert set(self.log) == set(range(1, q))

    def add(self, x, y, scale=1):
        l = self.l
        if l == 2:
            return x ^ (y if scale & 1 else 0)
        ans = 0
        b = 1
        while x or y:
            x, a = divmod(x, l)
            y, c = divmod(y, l)
            ans += ((a + scale * c) % l) * b
            b *= l
        return ans

    def power(self, a, n):
        if a:
            return self.exp[self.log[a] * n % (self.q - 1)]
        assert n > 0
        return 0

    def mul(self, a, b):
        if not a or not b:
            return 0
        return self.exp[(self.log[a] + self.log[b]) % (self.q - 1)]


def projective(Q, h):
    """Check the pencil and the reduced degree after cancellation."""
    p = (Q**h - 1) // (Q - 1)
    f = Field(Q**h)
    e = (Q + 1) // 3
    u = Q**(h - 2)
    d = e * u

    def trace(a):
        z = 0
        for _ in range(h):
            z = f.add(z, a)
            a = f.power(a, Q)
        return z

    colors = []
    for j in range(p):
        a, b = trace(f.exp[j]), trace(f.exp[(j + 1) % (f.q - 1)])
        if not (a or b):
            continue
        colors.append(f.mul(a, f.power(b, -1)) if b else None)
    assert sorted(Counter(colors).values()) == [u] * (Q + 1)
    assert all(x is None or x == f.power(x, Q) for x in colors)
    if Q % 3 == 2:
        # Powers of a + omega*b in the algebra omega^2 = -1 - omega.
        def compress(x):
            a, b = 1, 0
            if x is not None:
                for _ in range(e):
                    a, b = f.add(f.mul(x, a), b, -1), f.add(f.add(a, f.mul(x, b)), b, -1)
            # (a + b*omega) divided by its conjugate lies in mu_3.
            assert (not b) + (a == b) + (not a) == 1
            return not b, a == b
        values = [compress(x) for x in colors]
    elif Q % 3 == 1:
        values = [f.power(x, e) for x in colors if x]
    else:
        def small_trace(x):
            y, power = 0, 1
            while power < Q:
                y = f.add(y, f.power(x, power))
                power *= 3
            return y
        values = [small_trace(x) for x in colors if x is not None]
    assert sorted(Counter(values).values()) == [d] * 3
    return d


def minus(q, N):
    f = Field(q)
    assert (q - 1) % N == 0
    d = (q - 1) // N
    c = f.exp[1]
    values = []
    for y in f.exp:
        z = f.power(y, d)
        other = f.power(f.mul(c, f.power(y, -1)), d)
        assert z != other
        values.append(f.add(z, other))
    assert sorted(Counter(values).values()) == [2*d] * (N // 2)
    return d


def plus(q, N):
    assert prime(q) and (q + 1) % N == 0
    d = (q + 1) // N
    c = next(v for v in range(2, q) if pow(v, (q - 1) // 2, q) == q - 1)
    sites = {pow(t, 2, q) for t in range(1, q)}
    values = []
    for x in sites:
        num = 2 * sum(comb(2*d, 2*j) * pow(x, j, q) * pow(c, d-j, q) for j in range(d+1))
        values.append(num * pow(x-c, -d, q) % q)
    counts = sorted(Counter(values).values())
    if N == 5:
        assert counts == [d // 2 - 1, d, d]
    else:
        assert counts.count(d) == N // 2 - 1
    return d


def hits(p, d):
    assert 6*d >= p-1 and 3*d <= p
    k = (p - 3) // 2
    s = k - d
    b = p - 3*d
    assert s >= 0
    if s <= b:
        a = s + 2*d + (b-s) // 3
    else:
        a = p - d + (s-b) // 3
    assert a == min((p + 2*k + d) // 3, (2*p + k - d) // 3)
    assert (13*p - 19) // 18 <= a <= (p+k) // 2
    if 4*d == p+1:
        assert a == (p+k) // 2
    return a


def binary():
    f = Field(32)
    masks = []
    for i in range(3):
        js = [j for j in range(12) if comb(11, j) % 2 and (11-j+i) % 3]
        mask = 0
        for j, x in enumerate(f.exp):
            v = 0
            for r in js:
                v ^= f.power(x, r)
            if not v:
                mask |= 1 << j
        masks.append((sum(1 << j for j in js), mask))
    assert masks == [(1547, 1378102), (3334, 1826662400), (2829, 319443145)]
    print("BINARY", masks)


def main():
    binary()
    rows = []
    print("p balanced_degrees full_cap hits threshold")
    for p in range(7, 308):
        if not prime(p):
            continue
        ds = []
        full = []
        for Q in range(2, p):
            if not base(Q):
                continue
            h = 2
            while (Q**h - 1) // (Q - 1) <= p:
                if (Q**h - 1) // (Q - 1) == p:
                    ds.append(projective(Q, h))
                h += 1
        if base(p+1) == 2:
            full.append((p+2) // 3)
        if base(2*p-1):
            for N in (6, 8):
                if (2*p-2) % N == 0:
                    ds.append(minus(2*p-1, N))
        if base(2*p+1) not in (None, 3):
            ds.append(plus(2*p+1, 8 if p % 4 == 3 else 12))
            if (2*p+2) % 5 == 0:
                full.append(plus(2*p+1, 5))
        if not ds:
            continue
        D = min(full + [p - 2*d for d in ds])
        A = max(hits(p, d) for d in ds)
        k = (p-3) // 2
        T = isqrt(k*p - 1)
        rows.append((p, D, A, T))
        print(p, sorted(set(ds)), D, A, T)
    totals = (len(rows), sum(27*D < 11*p for p,D,A,T in rows),
              sum(A >= T for p,D,A,T in rows), sum(A*A > p*((p-3)//2) for p,D,A,T in rows))
    assert totals == (37, 21, 37, 37)
    print("SMALL", *totals)
    for p in (8191, 65537, 131071, 524287):
        assert prime(p)
        if base(p+1) == 2:
            d, D = (p+1)//4, (p+2)//3
        else:
            assert base(p-1) == 2 and (p-2) % 3 == 0
            d, D = (p-2)//3, (p+4)//3
        A = hits(p, d)
        assert 27*D < 11*p and 10*A > 7*p and A*A > p*((p-3)//2)
        print("LARGE", p, d, D, A)


if __name__ == "__main__":
    main()
