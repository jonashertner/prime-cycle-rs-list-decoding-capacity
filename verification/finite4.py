"""Trace obstructions to finite-field capacity. Python standard library only."""
from math import gcd, isqrt
from functools import lru_cache

FACTORS = {
    4432676798593: [2,3,7,43,337,5419],
    3203431780337: [2,59,421,8060489],
    581283643249112959: [2,3,7,11,31,13528921548413],
    57912614113275649087721: [2,5,83,383,4049,11248342573613],
    13528921548413: [2,19,73,1861,1310329],
    11248342573613: [2,2812085643403],
    2812085643403: [2,3,7,379,19628971],
    54410972897: [2,7,242906129],
    2879347902817: [2,3,7,11,17,19,1205951],
    24517014940753: [2,3,17,19,2309,684857],
}

@lru_cache(None)
def prime(n):
    if n < 10**9:
        return n >= 2 and all(n % t for t in range(2, isqrt(n)+1))
    u = n-1
    for t in FACTORS[n]:
        assert prime(t) and u % t == 0
        while u % t == 0:
            u //= t
    assert u == 1
    return any(pow(g,n-1,n)==1 and all(pow(g,(n-1)//t,n)!=1 for t in FACTORS[n])
               for g in range(2, 200))

def width(p, ell, m, t, j, zero=False):
    assert prime(p) and p > t and prime(ell)
    assert 1 <= j < p
    assert pow(ell,m,p) == 1 and all(pow(ell,i,p)!=1 for i in range(1,m))
    u = next(i for i in range(1,m+1) if pow(t,i,p)==1)
    assert t**u == ell**m
    points = [j*pow(t,i,p)%p for i in range(u)]
    if zero:
        points.append(0)
    return max(points)-min(points)

FOUR = [
    (61681,40,20806),
    (15790321,56,5263686),
    (6700417,64,2233498),
    (54410972897,112,18141404902),
    (2879347902817,136,960540733978),
    (24517014940753,152,8172743495306),
]
THREE = [(3851,11,64), (34511,17,574), (363889,19,4550),
         (368089,21,18764), (4404047,31,970)]
TWO = [(178481,23,175), (616318177,37,1213151),
       (164511353,41,5302263), (4432676798593,49,549687103),
       (3203431780337,59,51642625519), (581283643249112959,77,4612792493701313),
       (57912614113275649087721,83,1725930498991895)]
def four_bound(p,m,j):
    W=width(p,2,m,4,j)
    k=(p-3)//2
    s=k-W
    e=isqrt(p)+1
    assert 0 <= s and 3*p>16*e and 16*s+10*p+64*e <= 16*p
    A=(p+2*k+11*p//16-2*W-5*e)//3
    assert 16*(A-s-3*e)>=7*p
    assert 3*A>p+2*k
    if m>=112:
        h=(4**(m//4)+1)//p
        assert (4**(m//4)+1)==h*p
        assert all((j*h-1)//4**i%4 in (1,2) for i in range(m//4))
        assert 49*(3*A-p-2*k)>=p and p**3<2**m<p**4
    return W,k,A

def three_bound(p,m,j):
    W=width(p,3,m,3,j,True)
    k=(p-3)//2
    s=k-W
    B=isqrt((2*p)//3)+1
    assert s >=3*B
    A=(2*p+s)//3
    assert 3*A>p+2*k
    return W,k,A

def binary_bound(p,m,j,r):
    W=width(p,2,m,2,j)
    k=(p-3)//2
    h=((1<<m)-1)//p
    n=j*h
    ones=[i for i in range(m) if (n>>i)&1]
    s=min(b-a for a,b in zip(ones,ones[1:]+[m+ones[0]]))
    assert max(j*pow(2,i,p)%p for i in range(m))*(2**s-1)<=p*2**(s-1)
    C=((1<<(m-r))-1+h-1)//h
    assert C>=max(W-k,0)
    A=p-W+C-max(W-k,0)
    return W,k,A,s

def digit_tests():
    for B in (2,4,8,16):
        for h in range(3,302,2):
            L=1
            while B**L<h:
                L+=1
            r=2*B*B*(8*B*L-1).bit_length()
            T=2*B*B
            assert 2*(T-1)**T<T**T
            assert 7*((8*L+1)**L-(8*L)**L)<=(8*L)**L
            assert 6*(1<<(r*L))>7*h
            codes=set()
            for a in range(h):
                x=(a+h//2)%h-h//2
                ds=[]
                for _ in range(L):
                    y=(B*x+h//2)%h-h//2
                    d=(B*x-y)//h
                    assert 2*abs(d)<=B and (not d or 2*B*abs(x)>=h)
                    ds.append(d)
                    x=y
                codes.add(tuple(ds))
            assert len(codes)==h
            active=set()
            z=1
            for _ in range(L*r):
                active=active | {z} | {(d+z)%h for d in active}
                if len(active)==h:
                    break
                z=z*B%h
            assert len(active)==h

@lru_cache(None)
def phi_at(t,m):
    v=t**m-1
    for d in range(1,m):
        if m%d==0:
            v//=phi_at(t,d)
    return v

def small_test(m,mod,p,t,j):
    q=1<<m
    E=[]
    z=1
    for _ in range(q-1):
        E.append(z)
        z<<=1
        if z>=q:
            z^=mod
    assert z==1 and len(set(E))==q-1
    # The shift is multiplication by X modulo mod over the binary field.
    log={x:i for i,x in enumerate(E)}
    def mul(a,b):
        return E[(log[a]+log[b])%(q-1)] if a*b else 0
    h=(q-1)//p
    u=next(i for i in range(1,m+1) if t**i==q)
    xs=E[::h]
    assert len(xs)==p
    lo=min(j*pow(t,i,p)%p for i in range(u))
    W=width(p,2,m,t,j)
    def coeffs(c):
        f=[0]*(W+1)
        for i in range(u):
            f[j*pow(t,i,p)%p-lo]=E[(t**i*c)%(q-1)]
        return f
    def traces(c):
        ans=[]
        for x in range(p):
            v=0
            for i in range(u):
                v ^= E[((c+j*x*h)*t**i)%(q-1)]
            ans.append(v)
        return ans
    def ev(f,x):
        v=0
        for a in reversed(f):
            v=a^mul(v,x)
        return v
    for i in range(5):
        assert [mul(ev(coeffs(i),x),E[(lo*h*l)%(q-1)]) for l,x in enumerate(xs)]==traces(i)
    if t==4:
        arr=[traces(c) for c in range(q-1)]+[[0]*p]
        directions={(a,b):0 if not a*b and a==b else
                    1 if not a else 2 if not b else
                    3+((log[a]-log[b])%(q-1))//((q-1)//3)
                    for a in [0]+E[::(q-1)//3] for b in [0]+E[::(q-1)//3]}
        val=0
        for xs1 in arr:
            for xs2 in arr:
                counts=[0]*6
                for a,b in zip(xs1,xs2):
                    counts[directions[a,b]]+=1
                val+=sum((16*c-jj*p)**2 for c,jj in zip(counts,[1,3,3,3,3,3]))
        assert val==p*(256-46)*q*q
    else:
        k=(p-3)//2
        C=((1<<(m-2))-1+h-1)//h
        masks=[sum((v==0)<<l for l,v in enumerate(traces(i))) for i in range(q-1)]
        i0,i1=next((i,y) for i,mask in enumerate(masks) for y in range(i)
                   if (mask&masks[y]).bit_count()>=C)
        a,b=coeffs(i0),coeffs(i1)
        roots=[x for x in xs if ev(a,x)==ev(b,x)==0]
        assert len(roots)>=C>=W-k>=1
        def cut(f):
            for x in roots[:W-k]:
                g=f[1:]
                for d in range(len(g)-1,0,-1):
                    g[d-1]^=mul(x,g[d])
                assert mul(x,g[0])==f[0]
                f=g
            assert len(f)==k+1
            return f
        A,B=cut(a),cut(b)
        fs=[A,B,[x^y for x,y in zip(A,B)]]
        assert len(set(map(tuple,fs)))==3
        word=[]
        for x in xs:
            vals=[ev(f,x) for f in fs]
            word.append(max(vals,key=vals.count))
        assert min(sum(ev(f,x)==v for x,v in zip(xs,word)) for f in fs)>=p-W+C-(W-k)

def sweep():
    small_test(8,285,17,4,1)
    small_test(11,2053,89,2,3)
    digit_tests()
    print('trace t p m j W k A excess')
    for t,rows,func in [(4,FOUR,four_bound),(3,THREE,three_bound)]:
        for p,m,j in rows:
            W,k,A=func(p,m,j)
            print(t,p,m,j,W,k,A,3*A-p-2*k)
    assert 2**152 > 387397*24517014940753**3
    assert 3**31 > 31*4404047**2
    print('binary p m j W s k A3 A3sq-minus-dimension*p max_certified_r')
    for p,m,j in TWO:
        W,k,A,s=binary_bound(p,m,j,2)
        assert 3*A>p+2*k
        R=2
        while R<m-1 and p//(1<<(R+1))>=max(W-k,0):
            b=binary_bound(p,m,j,R+1)[2]
            if (b-k)*((1<<(R+1))-1)<=p-k:
                break
            R+=1
        print(p,m,j,W,s,k,A,A*A-(k+1)*p,R)
    # Independent small checks of sparse-word rotations and two-symbol obstructions.
    checked=0
    for p in range(7,308,2):
        if not prime(p):
            continue
        for t in (2,3,4,5,7):
            if t>=p:
                continue
            m=next(i for i in range(1,p) if pow(t,i,p)==1)
            h=(t**m-1)//p
            for j in range(1,p):
                xs=sorted(j*pow(t,i,p)%p for i in range(m))
                w=p-max(b-a for a,b in zip(xs,xs[1:]+[xs[0]+p]))
                if 2*t*w<3*p:
                    z=j*h
                    digits=[(z//t**i)%t for i in range(m)]
                    b=min(range(t), key=lambda a:max((x-a)%t for x in digits))
                    assert all((x-b)%t<=2 for x in digits)
                    if t>=3:
                        low=next(y%p for x,y in zip(xs,xs[1:]+[xs[0]+p]) if p-y+x==w)
                        c=low*(t-1)//p
                        y=(z-c*((t**m-1)//(t-1)))%(t**m-1)
                        assert all(y//t**i%t<=2 for i in range(m))
                        M=phi_at(t,m)
                        assert M%p==0 and y%(M//p)==0 and y%M
                        assert M//p <= (2*m)**sum(gcd(m,u)==1 for u in range(m))
                    checked+=1
                if t==2:
                    ones=[i for i in range(m) if ((j*h)>>i)&1]
                    s=min(b-a for a,b in zip(ones,ones[1:]+[m+ones[0]]))
                    assert max(xs)*(2**s-1)<=p*2**(s-1)
    print('short orbit checks',checked)

if __name__=='__main__':
    sweep()
