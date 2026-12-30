"""Emit compact Horner-packed Lean kernel expressions for dual14, dual16, dual26."""
from contact7 import *
import sys


def check_horner(f, B, M):
    pos = neg = 0
    for c in reversed(f):
        pos *= B
        neg *= B
        if c < 0:
            neg += -c
        else:
            pos += c
    assert pos < M and neg < M
    v = pos - neg if pos >= neg else M - (neg - pos)
    assert v == horner(f, B) % M
    return 'h ' + ' '.join(map(str, f))


def emit(w):
    c, b, step = (4, 8, 136) if w < 26 else (6, 11, 256)
    rows = data(w)
    B = 1 << step
    assert factorial(w) * 2**len(rows[0][0]) * sum(abs(a) for _, f in rows for a in f) < B
    M = B**(len(rows[0][1]) + w + 1)
    inst = []
    def word(t):
        inst.append(t)
        return len(inst) - 1
    word('n ' + str(M))
    word('n ' + str(B))
    one = word('n 1')
    bs = [word('b ' + str(i)) for i in range(11)]
    H = defaultdict(list)
    mult = {(): one}
    fc = []
    for j, (idx, f) in enumerate(rows):
        fc.append(word(check_horner(f, B, M)))
        raw = sorted(set(idx))
        cnt = [idx.count(i) for i in raw]
        for js in product(*(range(k + 1) for k in cnt)):
            n = sum(js)
            if n != c - 1 and 2 * n >= w - b + idx.count(0):
                continue
            t = tuple(i for i, u in zip(raw, js) for _ in range(u))
            pole = sum(t) + n < w - b
            if not pole and n != c - 1:
                continue
            z = prod(comb(k, u) for k, u in zip(cnt, js))
            if pole:
                H[0, t].extend([fc[j], z, one])
            if n == c - 1:
                g = tuple(i for i, u, k in zip(raw, js, cnt) if i for _ in range(k - u))
                if g not in mult:
                    mult[g] = word('p ' + ' '.join(str(bs[i]) for i in g))
                H[1, t].extend([fc[j], z, mult[g]])
    for mode, E in enumerate(endpoints(w)):
        U = []
        for j, (idx, f) in enumerate(rows):
            if not mode or idx.count(0) == (3 if w < 26 else 5):
                U.extend([fc[j], factorial(w) // prod(factorial(i) for i in idx), one])
        U.extend([word(check_horner([-x for x in E], B, M)), 1, one])
        H[2, mode] = U
    count = 0
    ids = []
    for i, v in enumerate(H.values()):
        assert len(v) % 3 == 0
        word('r ' + ' '.join(map(str, v)))
        count += len(v)
        if count >= 4500 or i + 1 == len(H):
            ids.append(w * 10000 + i)
            word('q ' + str(ids[-1]))
            count = 0
    print('run_cmd check7 "' + '\n'.join(inst) + '"')
    for i in ids:
        print('#print axioms Packed' + str(i))


if __name__ == '__main__':
    sys.set_int_max_str_digits(30000)
    print(Path('Rows.lean').read_text(encoding='utf-8'))
    for arg in sys.argv[1:]:
        emit(int(arg))
