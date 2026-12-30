"""Exact tests for balanced coset markings at nonzero exponents."""
from itertools import count
from math import isqrt


def prime(n):
    return n > 1 and all(n % d for d in range(2, isqrt(n) + 1))


def sixth(p):
    q = (p - 1) // 6
    mu = next(j for j in range(2, p) if (j * (j - 1) + 1) % p == 0)
    fibers = {}
    for x in range(1, p):
        s = pow(x, q, p)
        c = (s + mu * pow(s, -1, p)) % p
        fibers.setdefault(c, []).append(x)
    assert sorted(map(len, fibers.values())) == [2*q]*3
    return list(fibers.values())


def rank(a, ell):
    t = 0
    for j in range(len(a[0])):
        pivot = next((i for i in range(t, len(a)) if a[i][j]), None)
        if pivot is None:
            continue
        a[pivot], a[t] = a[t], a[pivot]
        inv = pow(a[t][j], -1, ell)
        for i in range(t+1, len(a)):
            c = -(a[i][j]*inv) % ell
            if c:
                a[i] = [(x+c*y) % ell for x, y in zip(a[i], a[t])]
        t += 1
    return t


def certify(p, fibers, ell, d):
    z = next(x for x in range(2, ell) if pow(x, p, ell) == 1)
    a, b, c = [[pow(z, i, ell) for i in rows] for rows in fibers]
    w = max(d-len(a)+1, 0)
    assert len(a) == len(b)
    if w == 0:
        return True
    def block(x, roots):
        v = 1
        for t in roots:
            v = v * (x-t) % ell
        return [v * pow(x,j,ell) % ell for j in range(w)]
    m = [block(x, a) + block(x, b) for x in c]
    return rank(m, ell) == 2*w


def sweep():
    ledger = []
    for p in range(7, 308, 6):
        if not prime(p):
            continue
        fibers = sixth(p)
        d = (p-1)//2 - 1
        for step in count(1):
            ell = step*p + 1
            if prime(ell) and certify(p, fibers, ell, d):
                break
            if step == 400:
                return ledger, ('FAIL',p,d)
        ledger.append((p,ell,d+1))
    return ledger, 'OK'


def fractions():
    from fractions import Fraction as F
    from math import comb
    # sec(z)*cos(z)=1 in exponential-series coefficients.
    euler = [1]
    for k in range(1, 8):
        euler.append(sum((-1)**(j+1)*comb(2*k, 2*j)*euler[k-j] for j in range(1,k+1)))
    assert euler == [1,1,5,61,1385,50521,2702765,199360981]
    print("closed walk majorants", *euler)
    b = [F(1),0,0,F(2,15),0,0,F(1286,5775),0]
    n = 1 << 30
    w7 = [6,10,10,10,10,10,6]
    w8 = [6,8,9,8,8,9,8,6]
    for a,t,w,num in ((1,10**8,w7,4092),(4,3*10**11,w7,4082),(4,2*10**14,w8,4179)):
        assert t*t > 4*n*(len(w)-1)
        caps = [b[k]+2*k*(F(6,n)+F(4,t*t)+F(euler[k]*a**k,t)) for k in range(len(w))]
        cost = sum(x*y*caps[abs(i-j)] for i,x in enumerate(w)
                   for j,y in enumerate(w))*F(1,sum(w)**2)
        assert (1-cost)*10000 > 2*num
        target = F(5,12) if len(w)==8 else F(11,27)
        assert F(num,10000) - F(1,t*t) > target
        print('filter a T strict D per 10000', a,t,num)


def windows():
    # Uniform arithmetic margins after cancelling l and delta powers.
    assert 1025*5*1000 < 3*2**23
    assert 1025*5*4*250 < 3*2**23
    assert 1024*11-1 > 288*3*11
    assert 3*50*8 <= 5*48*5
    assert 1000*8 - 8*6*8 > 6*1000
    assert 1+4 < 8
    for s in (3,4,5,8,12,20,50,100):
        l = s+8
        b = 1024*l+1
        h = (1 << (2*s+23))*l*l
        r = 2*h*l
        m = 2*r + 1
        assert 8*h <= 1 << (4*l)
        assert 3*b*8 <= 5*(b-2)*5 and b-2 > 288*(s+6)
        assert r-b >= h*l and h*3 > 64*(1<<s)
        assert b*(4*l+1)*1000*(1 << (2*s)) < 3*h
        assert m >= 16 and m > 4*(s+6)
        print('strip s M log6 exponent for sixth excluding prefactor 4',s,m,3*m)
    for w in range(1,7):
        assert w+(6-w+2)//3 >= 3


def transfer(ledger):
    from fractions import Fraction as F
    for n,d,c,b,pmin in ((63,128,3,1,1000),(63,128,9,3,1000),
                         (4092,10000,144,1,10**6),(4179,10000,72,3,10**6)):
        assert F(n,d) - F(1,pmin) - F(b*pmin,4*c*(pmin-1)) > F(11,27)
    tests = cubic = 0
    for p,first,m in ledger:
        # Stabilizer of the unordered partition of the exponent field.
        groups = {frozenset(f) for f in sixth(p)}
        ok = [u for u in range(1,p)
              if {frozenset(u*x%p for x in f) for f in groups} == groups]
        assert (p-1)==3*len(ok)
        # Full-rank certificate from sweep and a different split prime.
        # Test the necessary bound with rational c=3, not an extension size.
        ell = next(p*j+1 for j in count(p**2) if prime(p*j+1))
        assert p**3 <= ell
        d = m - m*(p-m)//(p-1) - 1
        assert (p-1)*(m-d) > m*(p-m)
        assert certify(p,sixth(p),ell,d)
        tests += 1
        thirds = {}
        for x in range(1,p):
            thirds.setdefault(pow(x,(p-1)//3,p), []).append(x)
        f = list(thirds.values())
        assert len(f) == 3
        for m0 in range(m,0,-1):
            if certify(p,f,first,m0-1):
                break
        assert m0>0
        d0 = m0 - m0*(p-m0)//(3*(p-1)) - 1
        assert 3*(p-1)*(m0-d0) > m0*(p-m0)
        assert certify(p,f,ell,d0)
        cubic += int(d0>=len(f[0]))
    print("transfer margins 4 primes", tests, "nontrivial cubic cuts", cubic)


def verify():
    ledger, res = sweep()
    assert res == 'OK' and len(ledger)==29
    print('sixth p split_prime minimum_degree')
    for row in ledger:
        print(*row)
    fractions()
    windows()
    transfer(ledger)


if __name__ == '__main__':
    verify()
