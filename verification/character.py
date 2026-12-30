"""Cubic-character Hankel ranks, exact paths, and effective constants."""
from fractions import Fraction as F
from math import isqrt, comb, factorial
from itertools import combinations
from collections import Counter

def rank_prime(a, p, m):
    pivots = {}
    for i in range(m):
        v = a[i:i+m]
        for j in range(m):
            if not v[j]:
                continue
            if j not in pivots:
                t = pow(v[j], -1, p)
                pivots[j] = [t*x%p for x in v[j:]]
                break
            t = v[j]
            v[j:] = [(x-t*y)%p for x,y in zip(v[j:],pivots[j],strict=True)]
    return len(pivots)

def rank_four(digits, m):
    # Coefficients of 1, w. w^2=w+1.
    def times(pair, t):
        x,y = pair
        return ((0,0),(x,y),(y,x^y),(x^y,x))[t]
    pivots = {}
    for i in range(m):
        x = sum((d!=1)<<j for j,d in enumerate(digits[i:i+m]))
        y = sum((d!=0)<<j for j,d in enumerate(digits[i:i+m]))
        while x|y:
            j = ((x|y)&-(x|y)).bit_length()-1
            t = (x>>j&1)+2*(y>>j&1)
            if j not in pivots:
                pivots[j] = times((x,y),(0,1,3,2)[t])
                break
            u,v = times(pivots[j],t)
            x,y = x^u,y^v
    return len(pivots)

def ranks():
    for p in range(7,308,6):
        if any(p%i==0 for i in range(2,isqrt(p)+1)):
            continue
        m = (p-1)//2
        a = [pow(x,2*((p-1)//3),p) for x in range(1,p)]
        r = next(x for x in a if x!=1)
        logs = {1:0,r:1,r*r%p:2}
        d = [logs[x] for x in a]
        rank = rank_prime(a,p,m)
        assert rank==m-2*int(p==31)
        if p==31:
            assert r==5
            x = (-1,0,-1,0,0,0,-1,1,0,0,0,1,0,1)
            y = (0,-1,0,1,-1,0,0,0,0,1,-1,0,1,0)
            for t in range(17):
                row = [((u,v),(-v,u-v),(v-u,-u))[d[t+j]]
                       for j,(u,v) in enumerate(zip(x,y,strict=True))]
                assert tuple(map(sum,zip(*row)))==(0,0)
        assert 27*rank>11*p
        out = [p,m,rank,rank_four(d,m)]
        for q,r0 in ((7,2),(13,3)):
            assert (1+r0+r0*r0)%q==0
            for index in (1,2):
                t = [pow(r0,index*i,q) for i in d]
                out.append(rank_prime(t,q,m))
        yield tuple(out)

def moment():
    # Euler's identity from the cotangent series, checked by power series division.
    z = [0]
    for i in range(1,7):
        u = F((-1)**i,factorial(2*i))-F((-1)**i,factorial(2*i+1))
        u += sum(2*z[j]*F((-1)**(i-j),factorial(2*(i-j)+1)) for j in range(1,i))
        z.append(-u*F(1,2))
    s = [2*(4**i-1)*z[i] for i in range(7)]
    assert s[1:4]==[1,F(1,3),F(2,15)] and s[6]==F(1382,155925)
    halves = list(combinations(range(6),3))
    hist = Counter(sum((i in b)+((i+1)%6 in b) for i in a)
                   for a in halves for b in halves)
    assert hist=={1:12,2:96,3:184,4:96,5:12}
    both = 0
    diagonal = (s[3]**2-s[6])*F(1,2)
    for t,weight in sorted(hist.items()):
        a,b = (comb(5-l,t-l) if t>=l else 0 for l in (4,2))
        c,d = (comb(5-l,6-t-l) if 6-t>=l else 0 for l in (4,2))
        A,B = a+c,b+d
        assert (A,B)==[(1,1),(1,4),(0,6),(1,4),(1,1)][t-1]
        norm = (A*s[2])**2*z[2]+2*A*B*s[2]*s[1]*z[3]+(B*s[1])**2*z[4]
        both += weight*F(1,2)*(norm-diagonal)
    m3 = s[3]
    m6 = s[6]+40*diagonal+both
    assert m6==F(1286,5775)
    bound = (9+2*(6*m3+3*m6))*F(1,81)
    assert bound==F(851,5775)
    return m3,m6,bound

def effective():
    n = 2048
    # 1+sum(1/(2j+1)) < 1+log(4095)/2. Check with rational arithmetic as well.
    assert sum((1000000+j-1)//j for j in range(1,2*n,2))*4 < 21*1000000
    mt = moment()[2]
    kernel = sum(2*(9-k)*2*k for k in range(1,9))
    weil = sum(2*(9-k)*2*k*7**(2*k-2) for k in range(1,9))
    assert kernel==480 and weil==22499059404000
    T = 10**14
    assert 16*2*n<T*T
    error = F(kernel,81)*(F(6,n)+F(4,T*T))+F(weil,81*T)
    loss = mt+error+F(4,T*T)
    assert loss<F(42,250) and F(52,125)>F(11,27)
    return kernel,weil,loss

if __name__=='__main__':
    print('p m rankQ rank4 rank7a rank7b rank13a rank13b')
    for row in ranks():
        print(*row)
    print('m3 m6 K9',*moment())
    print('sum, Weil coefficient, loss at 10^28',*effective())
