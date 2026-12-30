"""Self-contained exact checks of the differential Hankel inequality."""
from math import isqrt


def rank(rows, p):
    pivots = {}
    for row in rows:
        row = list(row)
        for j, c in enumerate(row):
            if not c:
                continue
            if j not in pivots:
                pivots[j] = [v * pow(c, -1, p) % p for v in row[j:]]
                break
            row[j:] = [(a-c*b) % p for a, b in zip(row[j:], pivots[j], strict=True)]
    return len(pivots)


def powers(p):
    length = p - 1
    log = [(-1)**i * pow(i + 1, -1, p) % p for i in range(length)]
    series = [1] + [0] * (length - 1)
    for r in range(1, (p+1)//2):
        for i in range(1, length):
            series[i] = (series[i]-sum(log[j]*series[i-j] for j in range(1, i+1))) % p
        yield r, series[:]


def feasible(p, r, h, g, series):
    # Rows of the coefficient equations for A in ascending order.
    rows = ([series[d-j] for j in range(h+1)]
            for d in range(h+r+1, g+2*h+r))
    return rank(rows, p) < h + 1


def sixth_roots():
    count = 0
    for p in range(13, 308, 6):
        if any(p % d == 0 for d in range(2, isqrt(p)+1)):
            continue
        q = (p-1)//6
        mu = next(i for i in range(1, p) if pow(i, 3, p) == p-1 and i != p-1)
        colors = {}
        for x in range(1, p):
            g = pow(x, q, p)
            f = (g*g+mu) % p
            c = f*pow(g, -1, p) % p
            colors[c] = colors.get(c, 0)+1
        assert list(colors.values()) == [2*q]*3 and sum(colors) % p == 0
        # Divide z^q by the reversed numerator, through degree 3q.
        coeffs = []
        for j in range(3*q+1):
            u = coeffs[j-2*q] if j >= 2*q else 0
            coeffs.append((int(j == q)-mu*u) % p)
        assert [(i, s) for i, s in enumerate(coeffs) if s] == [(q, 1), (3*q, p-mu)]
        assert 2*q >= 4
        count += 1
    return count


def check():
    r, series = list(powers(31))[9]
    assert r == 10
    assert feasible(31, r, 2, 6, series)
    assert not feasible(31, r, 2, 7, series)
    matrices = profiles = tests = 0
    for p in range(7, 54, 2):
        if any(p % d == 0 for d in range(2, isqrt(p)+1)):
            continue
        for r, series in powers(p):
            coeffs = [1]
            for i in range(r, p):
                coeffs.append(coeffs[-1] * pow(i, -1, p) % p)
            for m in range(1, (p-r)//2+1):
                for start in (0, 1):
                    size = m+1-start
                    rows = [coeffs[i+start:i+start+size] for i in range(start, m+1)]
                    assert all(len(row) == size for row in rows)
                    assert rank(rows, p) == size
                    matrices += 1
            for h in range((p+1)//2-r):
                profiles += 1
                for g in range(1, p-2*(h+r)+1):
                    if not feasible(p, r, h, g, series):
                        break
                    for m in range(1, (p-r)//2+1):
                        assert m*(g-m+1) <= r+(m*m+1)*h
                        tests += 1
    return matrices, profiles, tests


if __name__ == "__main__":
    print("pade2 matrices profiles inequalities", *check())
    print("pade2 sixth roots", sixth_roots())
