"""Exact finite certificates for fixed list size. See search.md for the proof.

No arguments runs bounded tests. Three integers request an unbounded search
for a list size and a positive rational slack given by numerator, denominator.
"""

from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations_with_replacement, count, product
from math import ceil, comb, factorial
import sys


def bins(eta):
    if type(eta) is not F or eta <= 0:
        raise ValueError("a positive Fraction is required")
    M = ceil(F(4 * eta.denominator, eta.numerator))
    for j in range(M):
        a, c = F(j + 1, M), F(j, M) + eta
        if c <= 1:
            assert 0 < a < c
            yield a, c


def sectors(L, eta):
    if type(L) is not int or L < 2:
        raise ValueError("list size must be an integer at least two")
    for a, c in bins(eta):
        # Two distinct messages have at most k common hits.
        for m in range(2, L):
            yield m, a, c


def partitions(n):
    """Canonical set partitions, as tuples of bit masks. Singletons first."""
    if n == 0:
        yield ()
        return
    bit = 1 << (n - 1)
    for blocks in partitions(n - 1):
        yield blocks + (bit,)
        for j, old in enumerate(blocks):
            yield blocks[:j] + (old | bit,) + blocks[j + 1:]


def score(blocks, mask):
    occupied = sum(bool(b & mask) for b in blocks)
    return F(max(0, occupied - 1), len(blocks) - 1)


def alphabet(m):
    # Empty and singleton hit sets have identical constraints and scores.
    return (0,) + tuple(s for s in range(1 << (m + 1)) if s.bit_count() >= 2)


def basis(m, mask):
    """Disjoint support of free basis vectors, with message zero anchored."""
    free = tuple(1 << j for j in range(1, m + 1) if not mask & (1 << j))
    if mask and not mask & 1:
        free += (mask,)
    return free


def arc(n, k):
    return sum(F((-1) ** j, (2*j + 1)*n**(2*j + 1)) for j in range(k + 1))


def cosine(x, k):
    return sum((-1)**j * x**(2*j) * F(1, factorial(2*j)) for j in range(k + 1))


def enclosure(x, t):
    """Lower and upper bounds for 2 - 2 cos(pi x) on the entire unit interval."""
    assert 0 <= x <= 1 and t >= 1
    if x > F(1, 2):
        low, high = enclosure(1 - x, t)
        return 4 - high, 4 - low
    lower_pi = 16*arc(5, 2*t + 1) - 4*arc(239, 2*t)
    upper_pi = 16*arc(5, 2*t) - 4*arc(239, 2*t + 1)
    assert 3 < lower_pi < upper_pi < 4
    return 2 - 2*cosine(lower_pi*x, 2*t), 2 - 2*cosine(upper_pi*x, 2*t + 1)


def width(a, c):
    assert type(a) is F and type(c) is F and 0 <= a < c <= 1
    r = (a + 3*c)*F(1, 4)
    for t in count(1):
        lo, hi = enclosure(r, t)[1], enclosure(c, t)[0]
        if 0 < lo < hi <= 4:
            d = 1
            while True:
                lam = F((lo.numerator*d)//lo.denominator + 1, d)
                if lam < hi:
                    assert 0 < lo < lam < hi <= 4
                    return r, lam
                d *= 2


@lru_cache(maxsize=8)
def gram(N, lam):
    """Scalar window Gram matrix for the powers of the discrete Laplacian."""
    n = 2*N + 1
    A = [[F(int(i == j)) for j in range(n)] for i in range(n)]
    for s in range(1, N + 1):
        weight = F(1, s*(s + 1))*lam**(-2*s)
        stencil = [(-1)**i * comb(2*s, i) for i in range(2*s + 1)]
        for offset in range(n - 2*s):
            for i, x in enumerate(stencil):
                for j, y in enumerate(stencil):
                    A[i + offset][j + offset] += weight*x*y
    return A


def bound(m, word, lam):
    """Trace upper bound. Each block b represents an unnormalized indicator."""
    N = len(word)//2
    assert 2*N + 1 == len(word) and type(lam) is F and lam > 0
    v = [(i, b) for i, mask in enumerate(word) for b in basis(m, mask)]
    center = [j for j, (i, _) in enumerate(v) if i == N]
    if not center:
        return F(0)
    A = gram(N, lam)
    Q = [[A[i][j]*(b & d).bit_count() for j, d in v]
         + [F(int(index == j)) for j in center]
         for index, (i, b) in enumerate(v)]
    # Extract the required inverse columns by exact elimination.
    n = len(v)
    for i in range(n):
        pivot = Q[i][i]
        assert pivot > 0
        scale = F(pivot.denominator, pivot.numerator)
        Q[i] = [x*scale for x in Q[i]]
        for j in range(n):
            factor = Q[j][i]
            if j != i and factor:
                Q[j] = [x - factor*y for x, y in zip(Q[j], Q[i], strict=True)]
    value = sum(min(F(1), 2*v[j][1].bit_count()*Q[j][n + t])
                for t, j in enumerate(center))
    assert 0 <= value <= len(center)
    return value


def system(m, a, c, N):
    """Rows act on probabilities of all words in product order, with sign >= 0."""
    assert m >= 2 and N >= 1
    r, lam = width(a, c)
    letters = alphabet(m)
    words = list(product(letters, repeat=2*N + 1))
    rows = [[bound(m, w, lam) - (r - a) for w in words]]
    variance = F(1, 4) if 2*c <= 1 else c*(1 - c)
    for blocks in partitions(m + 1):
        if len(blocks) == 1:
            continue
        q = {s: score(blocks, s) for s in letters}
        rows.append([(len(blocks) - 1)*(q[w[N]] - c) for w in words])
        for k in range(1, N + 2):
            def shortfall(w):
                avg = sum(q[s] for s in w[N:N + k])*F(1, k)
                return variance*F(1, k) - max(F(0), c - avg)**2
            rows.append(list(map(shortfall, words)))

    def equality(left, right):
        for tag in sorted(set(left) | set(right)):
            row = [int(x == tag) - int(y == tag)
                   for x, y in zip(left, right, strict=True)]
            if any(row):
                rows.extend((row, [-x for x in row]))

    equality([w[:-1] for w in words], [w[1:] for w in words])
    for h in range(2, N + 1):
        b = N//h
        equality([w[N-b:N+b+1] for w in words],
                 [tuple(w[N + h*i] for i in range(-b, b+1)) for w in words])
    return rows


def largest(rows, witness):
    """A certificate passes exactly when the largest column sum is negative."""
    if not witness or any(type(i) is not int or not 0 <= i < len(rows) for i in witness):
        raise ValueError("invalid multiplier indices")
    return max(sum(col) for col in zip(*(rows[i] for i in witness), strict=True))


def separate(rows, weight):
    for ids in combinations_with_replacement(range(len(rows)), weight):
        if all(sum(col) < 0 for col in zip(*(rows[i] for i in ids), strict=True)):
            return ids
    return None


def search(m, a, c):
    # Dovetail over the window radius and the integer multiplier weight.
    for total in count(2):
        for N in range(1, total):
            rows = system(m, a, c, N)
            ids = separate(rows, total - N)
            if ids is not None:
                worst = largest(rows, ids)
                assert worst < 0
                return N, ids, worst
            del rows


def universal(L, eta):
    table = [(m, a, c, *search(m, a, c)) for m, a, c in sectors(L, eta)]
    cutoff = max((2*item[3] + 1 for item in table), default=2)
    return cutoff, table


def replay(L, eta, cutoff, table):
    expected = list(sectors(L, eta))
    if [row[:3] for row in table] != expected:
        raise ValueError("incomplete sector list")
    if cutoff != max((2*row[3] + 1 for row in table), default=2):
        raise ValueError("incorrect threshold")
    for m, a, c, N, ids, worst in table:
        if type(N) is not int or N < 1:
            raise ValueError("invalid radius")
        actual = largest(system(m, a, c, N), ids)
        if actual != worst or actual >= 0:
            raise ValueError("certificate failed")


def run(L, eta):
    cutoff, table = universal(L, eta)
    replay(L, eta, cutoff, table)
    print("L", L, "eta", eta, "prime threshold", cutoff)
    for m, a, c, N, ids, worst in table:
        r, lam = width(a, c)
        print("m", m, "a", a, "c", c, "r", r, "lambda", lam,
              "radius", N, "rows", ids, "maximum", worst)
    return cutoff, table


def test():
    checks = 0
    for n, bell in enumerate((1, 1, 2, 5, 15, 52, 203, 877)):
        parts = list(partitions(n))
        assert len(set(parts)) == len(parts) == bell
        if n < 2:
            continue
        for mask in range(1 << n):
            blocks = basis(n - 1, mask)
            dup = max(0, mask.bit_count() - 1)
            assert len(blocks) == n - 1 - dup
            for part in parts:
                if len(part) < 2:
                    continue
                inside = sum(max(0, (mask & b).bit_count() - 1) for b in part)
                assert score(part, mask)*(len(part) - 1) == dup - inside
                checks += 1
    print("Partition and hit-set identities", checks)
    for eta in (F(1, 9), F(1, 30), F(4, 5), F(1)):
        for a, c in bins(eta):
            r, lam = width(a, c)
            assert a < r < c and 0 < lam < 4
            assert enclosure(r, 5)[1] < lam < enclosure(c, 5)[0]
    eps = F(1, 10**6)
    r, lam = width(1 - 3*eps, 1 - eps)
    assert enclosure(r, 5)[1] < lam < enclosure(1 - eps, 5)[0]
    print("Near the unit width", r, "lambda", lam)

    assert bound(2, (5, 3, 5), F(1)) == F(2, 3)
    assert bound(2, (5, 5, 3, 5, 5), F(1)) == F(1, 5)
    assert bound(2, (7, 6, 7), F(1)) == F(2, 3)
    assert bound(3, (0, 15, 0), F(1)) == 0
    assert bound(3, (15, 14, 15), F(1)) == F(2, 3)
    assert bound(3, (15, 6, 15), F(1)) == F(4, 3)
    assert bound(3, (0, 0, 0), F(2)) == 3
    assert gram(2, F(1))[2][2] == 1 + F(6, 2) + F(36, 6)
    print("Window Gram controls passed")

    hit = (7, 0, 5, 10, 12, 15, 3)
    p = len(hit)
    count_tests = 0
    for part in partitions(4):
        if len(part) < 2:
            continue
        sequence = [score(part, s) for s in hit]
        mean = sum(sequence)*F(1, p)
        variance = sum((x - mean)**2 for x in sequence)*F(1, p)
        for k in range(1, p + 1):
            samples = [sum(sequence[(b + u*i) % p] for i in range(k))*F(1, k)
                       for u in range(1, p) for b in range(p)]
            actual = sum((x - mean)**2 for x in samples)*F(1, len(samples))
            assert actual == variance*F(p - k, k*(p - 1))
            count_tests += 1
    print("Exact affine variance checks", count_tests)
    assert separate([[1, -2], [-2, 1]], 1) is None
    assert separate([[1, -2], [-2, 1]], 2) == (0, 1)
    assert separate([[1, -1], [-1, 1]], 4) is None
    assert universal(2, F(1, 10)) == (2, [])
    assert universal(12, F(3, 2)) == (2, [])
    cutoff, table = run(3, F(4, 5))
    assert cutoff == 3 and [row[-1] for row in table] == [F(-1, 20), F(-9, 20)]
    cutoff, table = run(4, F(9, 10))
    assert cutoff == 3 and [row[-1] for row in table] == [F(-13, 40), F(-9, 40)]
    print("Finite certificates replayed")


if __name__ == "__main__":
    if len(sys.argv) == 1:
        test()
    elif len(sys.argv) == 4:
        L, numerator, denominator = map(int, sys.argv[1:])
        run(L, F(numerator, denominator))
    else:
        raise SystemExit("use search.py or search.py L numerator denominator")
