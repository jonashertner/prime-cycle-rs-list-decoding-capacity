"""Finite-field verification of the differential incidence test."""
from itertools import combinations_with_replacement, product, combinations
from math import comb, factorial
from collections import defaultdict

def multiply(a,b,p):
    out=[0]*(len(a)+len(b)-1)
    for j,u in enumerate(a):
        for i,v in enumerate(b):
            out[i+j]+=u*v
    return [x%p for x in out]

def translate(a,v,p):
    return [sum(c*comb(j,i)*pow(v,j-i,p) for j,c in enumerate(a) if j>=i)%p
            for i in range(len(a))]

def jet(a,m,p):
    return [[u*pow(j,i,p)*pow(factorial(i),-1,p)%p for j,u in enumerate(a)]
            for i in range(m)]

def kernel(cols,p):
    # Column reduction with witnesses. Each emitted vector has a distinct last pivot.
    base={}
    for j,col in enumerate(cols):
        v={i:x%p for i,x in col.items() if x%p}
        w={j:1}
        while v:
            i=min(v)
            if i not in base:
                c=pow(v[i],-1,p)
                base[i]=tuple({i:x*c%p for i,x in u.items()} for u in (v,w))
                break
            c=v[i]
            for b,a in zip(base[i],(v,w)):
                for y,x in b.items():
                    a[y]=(a.get(y,0)-c*x)%p
                    if not a[y]:
                        del a[y]
        else:
            yield w

def rational(p,r,d,g):
    M=2*d+g
    L=[0]+[(-1)**(j-1)*pow(j,-1,p)%p for j in range(1,M)]
    G=[1]
    for _ in range(r):
        G=multiply(G,L,p)[:M]
    cols=[{j:G[j-i] for j in range(d+1,M)} for i in range(d+1)]
    for v in kernel(cols,p):
        if v.get(0):
            b=[v.get(i,0) for i in range(d+1)]
            a=multiply(b,G,p)[:M]
            assert not any(a[d+1:])
            return translate(a[:d+1],-1,p),translate(b,-1,p)
    raise AssertionError("no normalized Pade witness")

def constraints(I,J,r,h):
    # [v^h] by subsets in ordinary commutative monomials.
    out=defaultdict(int)
    for S in combinations(range(len(I)),h):
        U=tuple(x for i,x in enumerate(I) if i not in S)
        for ts in product(*(range(min(r,I[i])+1) for i in S)):
            W=tuple(sorted(J+tuple(I[i]-j for i,j in zip(S,ts))))
            k=1
            for j in ts:
                k*=comb(r,j)
            out[U,W,sum(ts)]+=k
    return out

def pair_value(P,a,b,p):
    ans=[]
    for (I,J),c in P.items():
        q=[c]
        for X,Y in ((I,a),(J,b)):
            for i in X:
                q=multiply(q,Y[i],p)
        ans += [0]*(len(q)-len(ans))
        for i,z in enumerate(q):
            ans[i]=(ans[i]+z)%p
    return ans

def exact(p,r,d,g,m,l,h):
    A,B=rational(p,r,d,g)
    cols=defaultdict(list)
    for I,J in product(combinations_with_replacement(range(m),l), repeat=2):
        cols[sum(I)+sum(J)].append((I,J))
    n=mapped=hits=0
    U,V=jet(A,m,p),jet(B,m,p)
    for group in cols.values():
        for row in kernel((constraints(I,J,r,h) for I,J in group),p):
            P={group[i]:c for i,c in row.items()}
            n+=1
            if n>24 and hits:
                continue
            for e in range(h,l+1):
                check=defaultdict(int)
                for (I,J),c in P.items():
                    for key,a in constraints(I,J,r,e).items():
                        check[key]+=a*c
                assert all(x%p==0 for x in check.values())
            val=pair_value(P,U,V,p)
            width=(l-h+1)*(2*d+g-m+1)
            assert not any(translate(val,1,p)[:width])
            mapped+=1
            hits+=int(any(val))
    assert n>0 and hits
    print("jets",p,r,d,g,m,l,h,"kernel",n,"checked",mapped,"nonzero",hits)

def counts():
    total=0
    for p in range(7,308):
        if any(p%i==0 for i in range(2,p)):
            continue
        for l in range(2,min(p,50)):
            for h in range(1,l+1):
                x=y=1
                for j in range(h):
                    num=(l-j)*(2*l+j)
                    den=(l+j+1)*(2*l-j-1)
                    assert den-num==(2*j+1)*(l-1)
                    assert 8*l*(den-num)>=(2*j+1)*den
                    x*=num
                    y*=den
                B=lambda i:comb(l+i-1,i)
                assert x*B(l)**2==y*B(l-h)*B(l+h)
                total+=1
    print("dimension profiles",total)
    for p in (65537,2130706433,2**61-1,2**127-1):
        t=(p-1).bit_length()
        lo=1
        hi=p
        while hi-lo>1:
            a=(lo+hi)//2
            if a**3*t<=p:
                lo=a
            else:
                hi=a
        K=lo
        m=l=K*K*t
        h=6*K*t
        assert K>=12 and K**3*t<=p<(K+1)**3*t
        assert h<=l<p<=2**t and 2**(t-1)<p
        assert (h*(m-1)+1)*p**2<=2**(4*t) and h*h>8*l*(4*t)
        assert 3**(t-1)<p*p and t<=m//2
        assert K*(h*p+l*m)<=7*l*p
        assert 7*(K+1)<=8*K
        print("conditional",p,t,K,l,h,(7*p-1)//K)

if __name__=="__main__":
    for a in ((23,4,8,4),(31,10,12,6),(89,11,17,7)):
        exact(*a,5,3,3)
    counts()

def endpoint(p,r,m,l,h,inv=True):
    # Add [v] P(a+vb,b) and test the exponential by graded column reduction.
    cols=defaultdict(list)
    for I,J in product(combinations_with_replacement(range(m),l),repeat=2):
        cols[sum(I)+sum(J)].append((I,J))
    n=0
    a=[[pow(factorial(i),-1,p)] for i in range(m)]
    b=[[int(i==0)] for i in range(m)]
    def both(I,J):
        u=constraints(I,J,r,h)
        if not inv:return u
        for (i,j,e),v in constraints(I,J,0,1).items():
            u[i,j,-1]=v
        return u
    for d,group in sorted(cols.items()):
        for row in kernel((both(I,J) for I,J in group),p):
            n+=1
            P={group[i]:c for i,c in row.items()}
            if not any(pair_value(P,a,b,p)):
                continue
            for e in range(1,l+1) if inv else ():
                f=defaultdict(int)
                for (I,J),c in P.items():
                    for j,v in constraints(I,J,0,e).items():
                        f[j]+=c*v
                assert not any(x%p for x in f.values())
            assert any(pair_value(P,[[v[0]*pow(2,i,p)%p] for i,v in enumerate(a)],b,p))
            return d,len(row)
    return -1,n

if __name__=="__main__":
    for p,r in ((23,4),(31,10),(89,11)):
        loose=endpoint(p,r,5,3,3,False)
        strict=endpoint(p,r,5,3,3)
        assert loose==(2,5) and strict==(-1,0)
        print("endpoint",p,r,"degree",loose[0],"invariant dimension",strict[1])
    assert endpoint(7,1,4,2,2)==(4,11)
    print("endpoint invariant 7 1 degree 4")
