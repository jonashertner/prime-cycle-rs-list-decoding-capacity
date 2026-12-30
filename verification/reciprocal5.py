"""Ratio-jet test by graded partitions. Everything is over a prime field."""
from itertools import combinations, combinations_with_replacement
from collections import defaultdict
from math import comb, factorial
from pad5 import kernel

def groups(m,l):
    x=defaultdict(list)
    for I in combinations_with_replacement(range(1,m),l):
        x[sum(I)].append(I)
    return x

def column(I,r,h):
    out=defaultdict(int)
    for S in combinations(range(len(I)),h):
        coeff=1
        for j in S:
            coeff*=comb(r,I[j])
        out[0,tuple(z for i,z in enumerate(I) if i not in S)]+=coeff
    for k,i in enumerate(I):
        for j in range(1,i):
            out[1,tuple(sorted(I[:k]+I[k+1:]+(j,i-j)))]+=1
    return out

def ev(P,x,p):
    t=0
    for I,c in P.items():
        for i in I:
            c=c*x[i]%p
        t+=c
    return t%p

def trial(p,r,m,l,h):
    assert p>2*l and m<=p and m<=r+1 and r<p
    exp=[pow(factorial(i),-1,p) for i in range(m)]
    for w,rows in sorted(groups(m,l).items()):
        if w>=p:
            break
        for f in kernel((column(I,r,h) for I in rows),p):
            P={rows[i]:a for i,a in f.items()}
            if ev(P,exp,p):
                return w,P
    return 0,{}


def reciprocal(x,p):
    b=[pow(x[0],-1,p)]
    for i in range(1,len(x)):
        b.append(-b[0]*sum(x[j]*b[i-j] for j in range(1,i+1))%p)
    return b

def minwt(l,h):
    a,b=divmod(l,h-1)
    return (h-1-b)*a*a+b*(a+1)**2

def run():
    count=0
    for p in range(19,308):
        if any(p%d==0 for d in range(2,p)):
            continue
        for r in sorted({8,(p-1)//2}):
            w,P=trial(p,r,9,4,4)
            assert w==8 and len(P)>0,(p,r,w)
            for I in (tuple(range(1,10)),tuple((i*i+7)**3%p for i in range(9))):
                assert ev(P,reciprocal(I,p),p)*pow(I[0],8,p)%p==ev(P,I,p)
            assert not ev(P,[comb(r,i) for i in range(9)],p)
            count+=1
    print("graded ratio endpoint tests",count)
    w,P=trial(101,37,9,4,4)
    print("example F101",w,sorted(P.items()))
    assert w>minwt(4,4)
    # Verify minimum diagonal weight in the relaxed problem for small l.
    total=0
    for l in range(2,7):
        for h in range(2,l+1):
            m=2*((l+h-2)//(h-1))
            p,r=101,37
            cap=minwt(l,h)
            rows=defaultdict(list)
            def partition(k,j,left,I):
                if k==0:
                    rows[sum(I)].append(I)
                    return
                for i in range(j,min(m,left//k+1)):
                    partition(k-1,i,left-i,I+(i,))
            partition(l,1,cap,())
            for w,terms in sorted(rows.items()):
                ks=list(kernel(({i:v for i,v in column(I,r,h).items() if i[0]==0}
                                   for I in terms),p))
                assert len(ks)==int(w==cap)
                if ks:
                    pol={terms[i]:a for i,a in ks[0].items()}
                    assert ev(pol,[pow(factorial(i),-1,p) for i in range(m)],p)
                    assert ev(pol,[1]*m,p)
            assert cap in rows
            total+=1
    print("sharp relaxed weights",total)
if __name__=='__main__':
    run()
