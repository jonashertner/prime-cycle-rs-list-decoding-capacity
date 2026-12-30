"""Exact finite certificates and a live trace construction. Python stdlib."""
from math import isqrt, gcd

CASES = [
    (291280009243618888211558641, 23, 136001801693588573749909256,
     136001801693588573749909256, 19276405856441740711740129),
    (82280195167144119832390568177, 29, 38397507803356792723533715208,
     38397507803356792723533715208, 5485179560430534385323137761),
    (20988936657440586486151264256610222593863921, 37,
     11111789995114481708745623874333861869181417,
     9799981454025567954930921178637861046851336,
     1388973749389450576289421899334500500161249)
]
FACTORS = {
    CASES[0][0]: [2,3,5,23,89,353,397,683,2113,2931542417],
    CASES[1][0]: [2,13,17,29,71,89,580231,218844570055711],
    CASES[2][0]: [2,3,5,7,13,19,37,73,97,109,241,257,433,577,673,38737,487824887233],
    2931542417: [2,11,1913,8707],
    218844570055711: [2,3,5,19,23,39371,423991],
    487824887233: [2,3,1091,28751]
}


def certify(n):
    if n < 10**8:
        assert n >= 2 and all(n%i for i in range(2, isqrt(n)+1))
        return
    r = n-1
    for d in FACTORS[n]:
        certify(d)
        assert r%d == 0
        while r%d == 0:
            r //= d
    assert r == 1
    assert any(pow(a,n-1,n)==1 and all(pow(a,(n-1)//d,n)!=1
               for d in FACTORS[n]) for a in range(2,1000))


def verify(p,v,j,left,w):
    certify(p)
    certify(v)
    m = 8*v
    assert pow(2,m,p)==1 and all(pow(2,m//r,p)!=1 for r in (2,v))
    orbit = [j*16**i%p for i in range(2*v)]
    assert len(set(orbit)) == 2*v and min(orbit)==left and max(orbit)==left+w
    h, rem = divmod(16**v+1,p)
    assert rem==0 and set(format(h*j-1,'x'))==set('78')
    assert 15*w <= p
    k = (p-3)//2
    b = isqrt(p)+1
    s = k-4*w
    a = (p+2*k+182*p//256-8*w-5*b)//3
    d = 5*w+p-226*p//256+4*b
    assert s>=0 and 256*b < 60*p
    assert 256*(s+4*b)+181*p <= 256*p
    assert 256*(s+3*b)+121*p <= 256*a
    assert 40*a > 29*p and a*a > (k+1)*p
    assert 1000*d < 451*p
    q = 1<<m
    assert 288*p*p < q < p**3
    if v==29:
        assert q > 10**12*p*p
    print('p',p,'m',m,'H',h,'A',a,'3A-p-2k',3*a-p-2*k,'D',d,'q//p^2',q//(p*p))


def live():
    # X^16 + X^12 + X^3 + X + 1, generator X
    n, p, j, k = 65535, 257, 120, 127
    E = []
    x = 1
    for _ in range(n):
        E.append(x)
        x <<= 1
        if x>n:
            x ^= 0x1100b
    assert x==1 and len(set(E))==n
    log = {x:i for i,x in enumerate(E)}
    def mul(a,b):
        return E[(log[a]+log[b])%n] if a and b else 0
    def pw(a,b):
        return E[log[a]*b%n] if a else int(b==0)
    def tr(a):
        return a^pw(a,16)^pw(a,256)^pw(a,4096)
    def ev(f,x):
        y = 0
        for a in reversed(f):
            y = mul(x,y)^a
        return y
    def prod(f,g):
        r = [0]*(len(f)+len(g)-1)
        for i,a in enumerate(f):
            for h,b in enumerate(g):
                r[i+h] ^= mul(a,b)
        return r
    def power(f,d):
        a = [1]
        for _ in range(d):
            a = prod(a,f)
        return a
    def add(f,g):
        assert len(f)==len(g)
        return [x^y for x,y in zip(f,g)]
    def scale(f,c):
        return [mul(a,c) for a in f]
    xs = E[::n//p]
    assert len(xs)==p
    def poly(a):
        f = [0]*18
        for i in range(4):
            f[(j*16**i-j)%p] = pw(a,16**i)
        assert all(mul(pw(x,j),ev(f,x)) == tr(mul(a,pw(x,j))) for x in xs)
        return f
    U,V = poly(1),poly(E[3])
    for e in (4,5):
        P = add(power(U,4),prod(U,power(V,3))) if e==4 else power(U,5)
        Q = power(V,e)
        a,b,c = 1,E[n//3],E[2*n//3]
        F = scale(add(P,scale(Q,a)),b^c)
        G = scale(add(P,scale(Q,b)),a^c)
        assert add(F,G)==scale(add(P,scale(Q,c)),a^b)
        blanks = [x for x in xs if ev(F,x) and ev(G,x) and ev(F,x)!=ev(G,x)]
        s = k-17*e if e==4 else len(blanks)
        assert s<=len(blanks)
        for x in blanks[:s]:
            F,G = prod(F,[x,1]),prod(G,[x,1])
        assert any(F) and any(G) and any(add(F,G))
        counts = [0]*3
        rows = [[0,ev(F,x),ev(G,x)] for x in xs]
        word = []
        for row in rows:
            w = next((y for y in row if row.count(y)>1),None)
            word.append(w)
            if w is not None:
                counts = [n+int(y==w) for n,y in zip(counts,row)]
        for i,row in enumerate(rows):
            if word[i] is None:
                h = counts.index(min(counts))
                counts[h] += 1
                word[i] = row[h]
        assert counts == [sum(row[h]==w for row,w in zip(rows,word)) for h in range(3)]
        d = len(F)-1
        if e==4:
            assert d<=k and min(counts)**2 > p*(k+1)
        else:
            assert all(len(set(row))<=2 for row in rows) and d<k
        print('live p=257 e',e,'degree cap',d,'hits',*counts)


def sweep():
    checked = narrow = ruled = equal = 0
    for t in (4,16,64):
        b = t.bit_length()-1
        for p in range(max(7,t+1),308):
            if any(p%d==0 for d in range(2,isqrt(p)+1)):
                continue
            m = next(i for i in range(1,p) if pow(2,i,p)==1)
            if m%(2*b):
                continue
            v = m//(2*b)
            h = (t**v+1)//p
            small = any(v%l==0 for l in range(3,t,2))
            for j in range(1,p):
                ys = sorted(j*pow(t,i,p)%p for i in range(2*v))
                w = p-max(y-x for x,y in zip(ys,ys[1:]+[ys[0]+p]))
                M = j*h-1
                digit = all((M//t**i)%t in (t//2-1,t//2) for i in range(v))
                assert ((t+1)*w<2*p) == digit == ((t-1)*w<=p)
                assert not (small and digit)
                checked += 1
                narrow += digit
                ruled += small
                equal += (t+1)*w==2*p
    assert equal > 0
    print('orbit sweep',checked,'narrow',narrow,'small-divisor',ruled,'boundary',equal)


def signs():
    for t in (2,4,8,16):
        for ell in range(3,18,2):
            # One column. All possible grouped values from ell signs.
            assert any(d%(t+1)==0 for d in range(-ell,ell+1,2)) == (ell>t)
        for a in (1,2,5,11):
            ell = t+1
            digits = [0]*(a*ell)
            for i in range(a):
                d = t+1 if i==0 else t-1
                for j in range(ell):
                    digits[j*a+i] = (-1)**j*(1 if 2*j<ell+d else -1)
            S = sum(c*t**i for i,c in enumerate(digits))
            assert S%(t**a+1)==0
    for h in range(3,102,2):
        assert gcd(16,h)==1
        partial = {0}
        for i in range(h-1):
            partial |= {(x+2*pow(16,i,h))%h for x in partial}
        assert len(partial)==h
    print('signed columns and residual subset checks OK')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Assertions required')
    sweep()
    live()
    signs()
    for case in CASES:
        verify(*case)
