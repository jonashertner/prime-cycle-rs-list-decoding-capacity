"""Coefficient identities in Z[r]. All arrays have low degree first."""
from collections import defaultdict
from functools import lru_cache
from itertools import product
from math import comb, factorial, prod, gcd
from pathlib import Path
import json

W=(14,16,26)
def data(w):
    return json.loads(Path('dual'+str(w)+'.json').read_bytes())

def horner(f,x):
    a=0
    for b in reversed(f):
        a=a*x+b
    return a

def endpoints(w):
    rows=data(w)
    m=3 if w<26 else 5
    return [[sum(f[j]*(factorial(w)//prod(factorial(x) for x in t))
              for t,f in rows if not mode or t.count(0)==m)
             for j in range(len(rows[0][1]))] for mode in range(2)]

def certify(w):
    l,c,b,n,h=((7,4,8,61,9) if w==14 else
               (7,4,8,108,11) if w==16 else (11,6,11,986,47))
    top=3 if w<26 else 5
    rows=data(w)
    assert len({tuple(t) for t,f in rows})==len(rows)==n
    assert all(len(t)==l and sum(t)==w and min(t)>=0 and max(t)<=10 and
               t.count(0)<=top and len(f)==h+1 and any(f) for t,f in rows)
    # Multiply by w! before using the coefficient bound in Z[r].
    B=1<<300
    assert factorial(w)*2**l*sum(abs(a) for t,f in rows for a in f)<B
    A=defaultdict(int)
    H=defaultdict(int)
    C=[comb(B,i) for i in range(11)]
    for idx,f in rows:
        u=horner(f,B)
        raw=sorted(set(idx))
        cnt=[idx.count(i) for i in raw]
        for js in product(*(range(k+1) for k in cnt)):
            m=sum(js)
            if m>c-1 and 2*m>w-b+idx.count(0): continue
            t=tuple(i for i,j in zip(raw,js) for _ in range(j))
            pole=sum(t)+m<w-b
            if not pole and m!=c-1: continue
            K=u*prod(comb(k,j) for k,j in zip(cnt,js))
            if pole:H[t]+=K
            if m==c-1:
                A[t]+=K*prod(C[i]**(k-j) for i,k,j in zip(raw,cnt,js))
    assert not any(A.values()),w
    assert not any(H.values()),w
    print('weight',w,'degrees',l,b,'contact >=',c,'terms',n,
          'shift equations',len(A),'pole equations',len(H))

if __name__=='__main__':
    for w in W:certify(w)

def add(f,g):
    return [(f[i] if i<len(f) else 0)+(g[i] if i<len(g) else 0)
            for i in range(max(len(f),len(g)))]

def mul(f,g):
    a=[0]*(len(f)+len(g)-1)
    for i,x in enumerate(f):
        for j,y in enumerate(g):
            a[i+j]+=x*y
    return a

def trim(f):
    f=f[:]
    while f and f[-1]==0:f.pop()
    return f

def fieldgcd(a,b,p):
    a,b=trim([i%p for i in a]),trim([i%p for i in b])
    while b:
        while len(a)>=len(b):
            z=-a[-1]*pow(b[-1],-1,p)%p
            a=trim([u%p for u in add(a,[0]*(len(a)-len(b))+[z*x for x in b])])
        a,b=b,a
    return [x*pow(a[-1],-1,p)%p for x in a]

CERT=[
 ([-20,11],[-3360,329,-135,4],
  [11709,-15455,484],[-1331],4237980,[2,3,5,23,37,83]),
 ([540,89,-371,64,-16],[-731640,-340282,-97207,-64804,-17659,-2812,128],
  [-20143049313301950,52190600185120703,-17091349651229573,
   -8061912926109378,-2222094401007448,91596146255104],
  [-709401799352385,366009042422926,-72028268498256,11449518281888],
  508149485848995908400,[2,3,5,7,29,994229,11101099])]
CASES=[(0,37,22),(0,83,32),(1,29,28),(1,994229,495104),(1,11101099,866045)]

def prime(p):
    from math import isqrt
    return p>=2 and all(p%i for i in range(2,isqrt(p)+1))

def smooth(z,primes):
    assert z>0
    for p in primes:
        assert prime(p)
        while z%p==0:z//=p
    assert z==1

def check():
    E={w:endpoints(w) for w in W}
    for mode,(a,b,f,g,k,P) in enumerate(CERT):
        assert trim(add(mul(a,f),mul(b,g)))==[k]
        smooth(k,P)
        for h,w in [(a,14),(b,16)]:
            H=E[w][mode]
            z=gcd(*H)
            smooth(z,[2,3,5,7,11,13])
            assert trim(H)==mul([z],mul(h,[0,0,0,-1,1] if mode else [1]))
        H=trim(E[26][mode])
        smooth(gcd(*H),[2,3,5,7,11,13,17,19,23])
        assert all(y==0 for y in H[::2])
        assert len(H)==(46 if mode else 34)
        for p in P:
            if p<29:continue
            v=fieldgcd(a,b,p)
            r=(-v[0])%p
            assert v==[(-r)%p,1] and (mode,p,r) in CASES
            t=horner(H,r)%p
            assert t or (p,r)==(29,28)
            print('common root',mode,p,r,'degree 11 scaled endpoint',t)
    # The lower-contact fallback must actually be available on each sign.
    cnt=near=small=large=0
    for p in range(29,308):
        if not prime(p):continue
        for r in range(p):
            for mode in (0,1):
                cnt+=1
                if r in (0,1,p-1):near+=1
                elif horner(E[26][mode],r)%p:large+=1
                else:
                    assert all(any(horner(E[w][mode],i)%p for w in [14,16])
                               for i in (r,-r))
                    small+=1
    print('selection full sweep p=29..307',cnt,'Hankel',near,
          '11 by 11',large,'15 by 15',small)

if __name__=='__main__':check()
