"""Prime-period carry checks. Every coordinate is an integer or exact rational."""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import comb, isqrt


def prime(p):
    return p >= 2 and all(p % i for i in range(2, isqrt(p)+1))


def row(v, M):
    return tuple(sum(a*b for a, b in zip(v, col)) for col in zip(*M))


def dot(x, y):
    return sum(a*b for a, b in zip(x,y))


def carry(p, xi, M, b, a, S):
    """Return the small-character witness and the case in Section 1."""
    assert len(S) >= 2 and prime(p)
    l = len(xi)
    assert len(M)==l and all(len(R)==l for R in M)
    assert all(M[i][j] == -M[j][i] for i,j in product(range(l),repeat=2))
    c = max(abs(z) for r in M for z in r)
    assert c > 0
    t = (p+len(S)-3)//(len(S)-1)
    y = {0: (0,)*l}
    pieces = {}
    for h in S:
        rem = tuple((h*x) % p for x in xi)
        assert (a+h*b+dot(row(tuple((h*x)//p for x in xi),M),xi)) % p==0
        assert (-dot(row(rem,M),xi)+p*(a+h*b)) % (p*p)==0
        pieces[h] = rem
    # Prefix representatives for a sumset of doubling length.
    def combine(left, right):
        out = {}
        for h,z in left.items():
            for j,v in right.items():
                u = (j+h)%p
                if u not in out:
                    out[u] = tuple(e+f for e,f in zip(z,v))
            if len(out)==p:
                break
        assert len(out)>=min(p,len(left)+len(right)-1)
        return out
    y = pieces
    for digit in bin(t)[3:]:
        y = combine(y,y)
        if digit=='1':
            y = combine(y,pieces)
    assert len(y)==p
    v = None
    for h in range(p):
        assert all(0<=y[h][i]<p*t and (y[h][i]-h*xi[i])%p==0 for i in range(l))
        assert (dot(row(y[h],M),xi)-p*(t*a+h*b))%(p*p)==0
        w = tuple(y[h][j]+y[1][j]-y[(h+1)%p][j]-y[0][j] for j in range(l))
        assert all(u%p==0 and abs(u)<2*p*t for u in w)
        r = row(tuple(u//p for u in w),M)
        assert dot(r,xi)%p==0
        if any(r):
            v = r
    fallback = v is None
    if fallback:
        v = next(r for r in M if any(r))
    assert dot(v,xi)%p==0 and 0<sum(map(abs,v))<=4*l*l*t*c
    return fallback


def sweep(P):
    m2 = ((0,1),(-1,0))
    m3 = ((0,1,-2),(-1,0,3),(2,-3,0))
    stats = [0,0]
    def test(p, xi, M, b):
        residues = [(-h*b-dot(row(tuple((h*x)//p for x in xi),M),xi))%p
                    for h in range(p)]
        a,k = Counter(residues).most_common(1)[0]
        if k>1:
            stats[carry(p,xi,M,b,a,[h for h in range(p) if residues[h]==a])] += 1
    for p in P:
        if p<=13:
            for x,y,b in product(range(p),repeat=3):
                test(p,(x,y),m2,b)
        test(p,(-p-7,5*p+isqrt(p)),m2,0)
        test(p,(3*p+3,2,1),m3,0)
        test(p,(1,3-p,-isqrt(p)),m3,7)
        for n in range(2,min(p,15)):
            t = (p+n-3)//(n-1)
            assert t*(n-1)>=p-1>(t-1)*(n-1)
            # Sharp initial-interval example, plus proper congruence obstruction
            # if the cycle is made composite.
            assert len({j%p for j in range(t*(n-1)+1)})==p
    assert all(stats)
    assert {sum(v)%9 for v in product((0,3,6),repeat=4)}=={0,3,6}
    return tuple(stats)


def mul(x,y):
    a,b,c = x
    d,e,f = y
    return a+d,b+e,c+f-d*b


def inv(x):
    a,b,c = x
    return -a,-b,-c-a*b


def logc(x):
    return x[2]+Q(1,2)*x[0]*x[1]


def heisenberg(P):
    tests=0
    for p in P:
        a,b,c = -p-4, 2*p+7, p-1
        def g(n):
            x,y = Q(n*a,p),Q(n*b,p)
            return x,y,Q(n*a*b,2*p)+Q(c*n*(n-1),2*p)-Q(1,2)*x*y
        for h in [0,1,2,p//2,p-1]:
            x,y,z = g(h)
            i,j = x//1,y//1
            k = (z+i*(y-j))//1
            lat = (i,j,k)
            u = mul(g(h), inv(lat))
            assert all(0<=r<1 for r in u)
            def pair(n):
                return mul(mul(inv(u),g(n+h)),inv(lat)),g(n)
            for n in (-2,0,1,p-1,p+4):
                U,V = pair(n)
                assert U[:2]==V[:2]
                assert logc(U)-logc(V)==Q(c*n*h+n*(i*b-j*a),p)
                deltas = [mul(inv(old),new) for old,new in zip(pair(n),pair(n+p))]
                assert deltas[0][:2]==deltas[1][:2]
                assert all(Q(r).denominator==1 for d in deltas for r in d)
                tests+=1
        for s in range(2,min(15,p)):
            vals = [p-1+i**3 for i in range(s+1)]
            for i in range(s):
                assert sum(comb(p,j-i)*vals[j] for j in range(i+1,s+1))%p==0
            # Leading i-th difference under n -> p n.
            assert sum((-1)**(s-j)*comb(s,j)*comb(p*j,s)
                       for j in range(s+1))==p**s
    return tests


def main():
    P = [p for p in range(7,308) if prime(p)]
    assert len(P)==60 and P[-1]==307
    print("rate7 primes",len(P),"carry witnesses (direct, torsion-free)",sweep(P))
    print("rate7 periodic Heisenberg pair checks",heisenberg(P))


if __name__=="__main__":
    main()
