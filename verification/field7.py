"""Checks on the prime cycle. Certificate inputs and GF helper from v6."""
from math import isqrt
from functools import reduce
from operator import xor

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



# Degree-six homogeneous forms in U,V, increasing U exponent
P=[0,13,11,9,14,1,0]
Q=[6,5,13,9,0,13,7]
# Q = 7*(7+13z+8z^2+3z^3+8z^5+z^6) over F16.
R=[a^b for a,b in zip(P,Q)]


def local():
    F=GF(19)
    assert Q==[F.mul(7,a) for a in [7,13,8,3,0,8,1]]
    polys=[P,Q,R]
    zeros=[[x for x in range(16) if F.ev(f,x)==0]+([16] if f[6]==0 else [])
           for f in polys]
    assert zeros==[[0,1,2,6,11,16],[3,5,7,10,13,14],[4,8,9,12,15]]
    a=F.prod(F.prod(P,Q),R)
    assert a==[0,5,6]+[0]*13+[5,6,0]
    print('F16 sextics',zeros,'product',a)
    for t,poly in [(4,7),(16,19),(64,67),(256,285)]:
        L=GF(poly)
        def tr(x):
            return reduce(xor,(L.pw(x,4**i) for i in range((t.bit_length()-1)//2)))
        targets=sorted(set(map(tr,range(t))))
        assert len(targets)==4
        for z in targets:
            assert sum(tr(x)==z for x in range(t))==t//4
        for a in targets:
            assert all((L.pw(x,3)^L.pw(x^a,3)^1)==
                       (L.mul(a,L.pw(x,2))^L.mul(a,L.mul(a,x))^L.pw(a,3)^1)
                       for x in targets)
            assert [x for x in targets if (L.pw(x^a,3)^1)]==[a]
        print('local four-label check',t,'trace preimages',t//4)


def big():
    for p,v,j,B,W in CASES:
        m=8*v
        assert orbit(p,m,j,16)==(B,W)
        assert 288*p*p<2**m<p**3
        k=(p-3)//2
        E=isqrt(p)+1
        c=p//256-E
        n=15*p//256-E
        assert c>0 and n>0
        D=6*W-5*c
        s=k-8*(W-c)
        assert 1000*D < 381*p
        if v==29:
            assert 2**m>10**12*p*p and s<0
            print('m',m,'p',p,'D',D,'four-label padding unavailable',s)
            continue
        assert 172*D<65*p-70 and 0<s<n
        A=12*n+(n+3*s)//4
        assert A==12*n+s+(n-s)//4
        assert 1000*A>719*p and A*A>(k+1)*p
        assert 4*A>p+3*k
        print('m',m,'p',p,'D',D,'margin',65*p-70-172*D,'M=4 A',A,'s',s)


def live():
    F=GF(0x1100b)
    p,j,k=257,120,127
    xs=F.exp[::F.n//p]
    B,W=orbit(p,16,j,16)
    assert (B,W)==(120,17)
    U,V=([0]*(W+1) for _ in range(2))
    for i in range(4):
        idx=j*16**i%p-B
        U[idx]=F.pw(4,16**i)
        V[idx]=F.pw(2,16**i)
    def add(*ps):
        return [reduce(xor,(v[i] for v in ps if i<len(v)))
                for i in range(max(map(len,ps)))]
    def product(*ps):
        return reduce(F.prod,ps,[1])
    def power(f,n):
        return product(*([f]*n))
    def scale(a,f):
        return F.prod([a],f)
    def divide(f,g):
        for x in common:
            for _ in range(g):
                f=F.cancel(f,x)
        return f
    common=[x for x in xs if not F.ev(U,x) and not F.ev(V,x)]
    inf=[x for x in xs if F.ev(U,x) and not F.ev(V,x)]
    assert len(common)==2 and len(inf)==15
    assert F.ev([1,1,0,0,1],26)==0
    def lift(a):
        return F.ev([(a>>i)&1 for i in range(4)],26)
    def sextic(coeff):
        return divide(add(*(scale(lift(a),product(power(U,i),power(V,6-i)))
                           for i,a in enumerate(coeff))),5)
    fs=list(map(sextic,[P,Q,R]))
    assert add(*fs)==[0]*len(fs[0]) and len(fs[0])==93
    colors=[next(i for i,f in enumerate(fs) if not F.ev(f,x)) for x in xs]
    assert all(any(f) for f in fs)
    assert min(colors.count(i) for i in range(3))>0
    print('live 257 D',len(fs[0])-1,'color sizes',[colors.count(i) for i in range(3)])
    z=add(product(U,power(V,3)),power(U,4))
    s=k-8*(W-len(common))
    H=F.vanish(inf[:s])
    labels=[0]+F.exp[::F.n//3]
    def form(a):
        return add(scale(a,power(z,2)),scale(F.pw(a,2),product(z,power(V,4))),
                   scale(F.pw(a,3)^1,power(V,8)))
    gs=[product(H,divide(form(a),8)) for a in labels]
    assert len(set(map(tuple,gs)))==4 and all(len(g)==k+1 for g in gs)
    word={}
    for x in xs:
        y=F.ev(V,x)
        if y:
            w=F.mul(F.ev(z,x),F.pw(y,-4))
            assert w in labels
            word[x]=F.mul(F.pw(w,3),F.mul(F.ev(H,x),
                F.pw(F.mul(y,F.pw(F.ev(F.vanish(common),x),-1)),8)))
        elif x in common:
            word[x]=0
        else:
            word[x]=F.ev(gs[inf.index(x)%4],x)
    hits=[sum(F.ev(g,x)==word[x] for x in xs) for g in gs]
    assert min(hits)>=189 and min(hits)**2>p*(k+1)
    print('live 257 k',k,'M=4 hits',hits)


def family():
    from fractions import Fraction as F
    assert 16**21+1 > 17*2**79
    assert (2**40+2)*10**10 < 2**79
    w=F(271,4095)
    z=F(1,10**10)
    c=F(1,256)-z
    n=F(15,256)-z
    s=F(1,2)-2*z-8*(w-c)
    assert 0<s<n and 172*(6*w-5*c)+70*z < 65
    assert 1000*(12*n+(n+3*s)*F(1,4)-z)>719
    for v in range(21,202,2):
        eps=[(-1)**i*(-1 if i<(v-17)//2 else 1) for i in range(v)]
        digits=[(15+x)//2 for x in eps]
        B=sum(x*16**i for i,x in enumerate(digits))
        p=(16**v+1)//17
        assert (B+1)%17==0
        j=(B+1)//17
        assert 0<j<p
        y=[j*16**i%p for i in range(2*v)]
        assert (max(y)-min(y))*4095<=271*p
    print('family exact margins and odd word lengths 21 through 201')


if __name__=='__main__':
    local()
    live()
    big()
    family()
