"""Exact orbit, local word, lift, and two-value checks. No dependency outside stdlib."""
from itertools import combinations, product
from math import isqrt, comb
from functools import reduce
from operator import xor

# v5 and v4 orbit inputs. Each certificate is checked below.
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
BINARY = (57912614113275649087721,83,1725930498991895)
SMALL = (24517014940753,152,8172743495306)
FACTORS = {
    BINARY[0]: [2,5,83,383,4049,11248342573613],
    11248342573613: [2,2812085643403],
    2812085643403: [2,3,7,379,19628971],
    SMALL[0]: [2,3,17,19,2309,684857],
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


def orbit(p,m,j,t):
    certify(p)
    assert 0<j<p and p>t
    assert pow(2,m,p)==1 and all(pow(2,i,p)!=1 for i in range(1,m))
    orb = set()
    y = j
    while y not in orb:
        orb.add(y)
        y = y*t%p
    assert y==j and t**len(orb)==2**m
    return min(orb), max(orb)-min(orb)


def lift(p,m,j,t):
    b,w = orbit(p,m,j,t)
    k=(p-3)//2
    err=isqrt(p)+1
    c=p//(t*t)-err
    n=(t-1)*p//(t*t)-err
    e=t//2-1
    s=k-e*w+(e-1)*c
    assert c>0 and n>0 and s>0
    project=c+(e+1)*n+(t-e)*(s//(t+1))
    assert s//(t+1) <= n
    finite=c+(e+1)*n+min(s,n)
    if t==4:
        assert 2**m>387397*p**3
        assert 5*finite>3*p and 6*finite>p+5*k
        print('t=4 m',m,'p',p,'M=6',finite)
        return
    assert t==16 and 288*p**2 < 2**m < p**3
    assert 1000*project>502*p and 1000*finite>529*p and 1000*(finite+n)>588*p
    if m==232:
        assert 2**m>10**12*p**2
    print('t=16 m',m,'p',p,'M=24310',project,'M=12870',finite,'M=715',finite+n)
    if m!=232:
        assert k>=8*(w-c)
        assert 1000*(9*n)>527*p
        print('entire common factor m',m,'M=24310',9*n)


def bent_binary():
    p,m,j=BINARY
    b,w=orbit(p,m,j,2)
    k=(p-3)//2
    s=w-k
    h=256
    count=h*(h+1)//2
    err=h*(isqrt(p)+1)
    assert p//(h*h)-err>=s>0
    assert p//2>err
    a=p*(h+1)//(2*h)-err-s
    assert a==29068977457207239098666
    assert 50000*a>25097*p and count*a>p+(count-1)*k
    print('binary m',m,'p',p,'M',count,'A',a,'excess',count*a-p-(count-1)*k)


class GF:
    def __init__(self,poly):
        self.n=2**(poly.bit_length()-1)-1
        self.exp=[]
        x=1
        for _ in range(self.n):
            self.exp.append(x)
            x <<= 1
            if x>self.n:
                x ^= poly
        assert x==1 and len(set(self.exp))==self.n
        self.log={x:i for i,x in enumerate(self.exp)}

    def mul(self,x,y):
        return self.exp[(self.log[x]+self.log[y])%self.n] if x and y else 0

    def pw(self,x,e):
        if x:
            return self.exp[e*self.log[x]%self.n]
        assert e>=0
        return int(e==0)

    def ev(self,f,x):
        v=0
        for a in reversed(f):
            v=self.mul(v,x)^a
        return v

    def prod(self,f,g):
        out=[0]*(len(f)+len(g)-1)
        for i,a in enumerate(f):
            for j,b in enumerate(g):
                out[i+j]^=self.mul(a,b)
        return out

    def vanish(self,S):
        f=[1]
        for x in S:
            f=self.prod(f,[x,1])
        return f

    def cancel(self,f,x):
        out=[0]*(len(f)-1)
        for i in reversed(range(len(out))):
            out[i]=f[i+1]^(self.mul(x,out[i+1]) if i+1<len(out) else 0)
        assert self.prod(out,[x,1])==f
        return out


def local():
    # All 24310 projective labels over F16 extended to F256.
    K=GF(0x11d)
    z=[0]+K.exp[::17]
    top=2
    assert top not in z
    labels=set()
    for r in (7,8):
        for S in combinations(z,r):
            f=K.vanish(S)
            if r==7:
                # (Z+c) P_S has Z^7 coefficient top.
                f=K.prod(f,[top^reduce(xor,S),1])
            assert f.pop()==1
            assert (f[-1]==top)==(r==7)
            assert tuple(x for x in z if K.ev(f,x)==K.pw(x,8))==S
            labels.add(tuple(f))
    assert len(labels)==comb(17,8)==24310
    assert sum(f[-1]!=top for f in labels)==comb(16,8)==12870
    print('projective labels',len(labels))


def live():
    # Lift the sum-zero local list to actual polynomials on the 257-cycle.
    K=GF(0x1100b)
    p,j,k,e=257,120,127,7
    xs=K.exp[::K.n//p]
    z=[0]+K.exp[::K.n//15]
    b,w=orbit(p,16,j,16)
    def compressed(a):
        f=[0]*(w+1)
        for i in range(4):
            f[(j*16**i-b)%p]=K.pw(a,16**i)
        return f
    U,V=compressed(1),compressed(K.exp[3])
    def classify(x):
        u,v=K.ev(U,x),K.ev(V,x)
        if v:
            return K.mul(u,K.pw(v,-1))
        return -1 if u else -2
    classes={x:classify(x) for x in xs}
    assert set(classes.values())<=set(z)|{-1,-2} and len(set(classes.values()))==17
    common=[x for x in xs if classes[x]==-2]
    blank=[x for x in xs if classes[x]==-1]
    assert len(common)==1
    s=min(k-e*w+(e-1)*len(common),len(blank))
    assert s>0
    den=K.vanish(common*(e-1))
    pad=K.vanish(blank[:s])
    word={}
    for x in xs:
        y=classes[x]
        if y<0:
            word[x]=0
        else:
            scaler=K.mul(K.ev(pad,x),K.pw(K.ev(den,x),-1))
            word[x]=K.mul(scaler,K.mul(K.pw(K.ev(V,x),e),K.pw(y,9)))
    blocks=[]
    for i in range(e+1):
        f=[1]
        for j0 in range(e):
            f=K.prod(f,U if j0<i else V)
        for x in common*(e-1):
            f=K.cancel(f,x)
        blocks.append(K.prod(f,pad))
    matrix=[[K.ev(f,x) for f in blocks] for x in xs]
    fits=set()
    hits=[]
    for S in combinations(z,9):
        if reduce(xor,S):
            continue
        u=K.vanish(S)
        assert u[-2:]==[0,1]
        H=[0]*len(blocks[0])
        for a,block in zip(u[:8],blocks):
            for i,val in enumerate(block):
                H[i]^=K.mul(a,val)
        assert len(H)<=k+1
        fits.add(tuple(H))
        # Evaluate the polynomial by linearity at all sites and compare direct Horner controls.
        vals=[reduce(xor,(K.mul(a,v) for a,v in zip(u[:8],row))) for row in matrix]
        if len(fits)<=2:
            assert vals==[K.ev(H,x) for x in xs]
        hits.append(sum(y==word[x] for x,y in zip(xs,vals)))
    assert len(hits)==len(fits)==715
    assert len(fits)*min(hits)>p+(len(fits)-1)*k
    print('live p',p,'k',k,'common',len(common),'pad',s,'M',len(fits),'hits',min(hits),max(hits))


def dot(x,y):
    return (x&y).bit_count()%2


def vectorial():
    # Small binary-coordinate controls use arbitrary nonzero linear functional (low bit).
    for h,poly in [(2,3),(4,7),(8,11)]:
        K=GF(poly)
        counts=[]
        for a,b in product(range(h),repeat=2):
            agreement=0
            for u,v,w in product(range(h),repeat=3):
                z=K.mul(K.mul(u,v),K.pw(w,-1)) if w else 0
                y=K.mul(a,u)^K.mul(b,v)^K.mul(K.mul(a,b),w)
                agreement+=int((z^y)&1==0)
            counts.append(agreement)
        assert 2*min(counts)==h**3+h*(h-1)
    p,m,j=BINARY
    _,w=orbit(p,m,j,2)
    s=w-(p-3)//2
    h=32
    err=2*h*(isqrt(p)+1)
    assert p//h**3-err >= s > 0 and 2*h**3<=2**m
    a=p*(h*h+h-1)//(2*h*h)-err-s
    assert 1000*a>515*p
    print('vectorial m',m,'M',h*h,'A',a)


def mersenne(m,modulus=None):
    p=2**m-1
    certify(p)
    h=2**((m-1)//2)
    n=p-1
    k=(p-3)//2
    M=h*(h+1)//2
    a=h*h+h-2
    assert M*M*(2*a-n)**2==n*M*(n+(M-1)*(2*k-n))
    if modulus is not None:
        K=GF(modulus)
        assert K.n==p
        xs=K.exp
        def trace(u):
            return reduce(xor,(K.pw(u,2**j) for j in range(m)))
        basis=[]
        span={0}
        for u in xs:
            if trace(u)==0 and u not in span:
                basis.append(u)
                span |= {x^u for x in span}
        assert len(span)==h*h and len(basis)==m-1
        def split(x):
            v=sum(trace(K.mul(u,x))<<i for i,u in enumerate(basis))
            return v%h,v//h
        assert split(1)==(0,0)
        coords=[split(x) for x in xs]
        assert coords.count((0,0))==1 and len(set(coords))==h*h
        assert all(coords.count(z)==2 for z in set(coords)-{(0,0)})
        def rat(x,t):
            return K.mul(t,K.pw(K.mul(x,x^1),-1)) if x!=1 else 0
        word=[rat(x,dot(*z)) for x,z in zip(xs,coords)]
        fits=set()
        for b,c in product(range(h),repeat=2):
            if dot(b,c):
                continue
            lam=reduce(xor,(a0 for i,a0 in enumerate(basis) if ((b+h*c)>>i)&1),0)
            F=[0]*(k+3)
            for i in range(m):
                F[2**i]=K.pw(lam,2**i)
            f=K.cancel(K.cancel(F,0),1)
            assert len(f)==k+1
            vals=[K.ev(f,x) for x in xs]
            assert vals[0]==lam
            assert vals[1:]==[rat(x,dot(b,u)^dot(c,v)) for x,(u,v) in zip(xs[1:],coords[1:])]
            assert sum(y==v for y,v in zip(vals,word))==a+int(lam==0)
            fits.add(tuple(f))
        assert len(fits)==M
    print('Mersenne p',p,'k',k,'M',M,'A',a,'direct' if modulus else 'arithmetic')


def main():
    if not __debug__:
        raise SystemExit('Assertions required')
    for m,poly in [(3,0xb),(5,0x25),(7,0x83),(13,None),(17,None),(19,None)]:
        mersenne(m,poly)
    local()
    live()
    for p,v,j,left,w in CASES:
        assert (left,w)==orbit(p,8*v,j,16)
        lift(p,8*v,j,16)
    lift(*SMALL,4)
    bent_binary()
    vectorial()


if __name__=='__main__':
    main()
