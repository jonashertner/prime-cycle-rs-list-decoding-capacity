"""Repair the two length-13 residue cases with divided shear coefficients."""
from collections import defaultdict
from functools import cache
from itertools import combinations
from math import comb,prod,factorial


@cache
def parts(n,k,low=1):
    if k==0:
        return ((),) if n==0 else ()
    return tuple((i,)+t for i in range(low,min(11,n//k)+1) for t in parts(n-i,k-1,i))


@cache
def jet(i,k):
    return tuple((t,factorial(k)//prod(factorial(t.count(v)) for v in set(t)))
                 for t in parts(i,k))


@cache
def shear(I,t):
    if not I:
        return (((),1),) if not t else ()
    i=I[0]
    tot=defaultdict(int)
    for j in range(max(0,t-sum(I[1:])+len(I)-1),min(i-1,t)+1):
        for J,a in jet(i,j+1):
            for Q,b in shear(I[1:],t-j):
                tot[tuple(sorted(J+Q))]+=a*b
    return tuple(tot.items())


def column(I,r):
    a=defaultdict(int)
    for j,k in combinations(range(9),2):
        a[0,I[j],I[k]]+=prod(comb(r,i) for y,i in enumerate(I) if y!=j and y!=k)
    for t in (1,13):
        for J,v in shear(I,t):
            a[t,J]=v
    return {k:v%13 for k,v in a.items() if v%13}


def subtract(a,b,q):
    for k,v in b.items():
        t=(a.get(k,0)-q*v)%13
        if t:
            a[k]=t
        elif k in a:
            del a[k]


def solve(r):
    piv={}
    for I in parts(27,9):
        a=column(I,r)
        c={I:1}
        while a:
            k=max(a)
            if k not in piv:
                piv[k]=a,c
                break
            b,d=piv[k]
            q=a[k]*pow(b[k],-1,13)%13
            subtract(a,b,q)
            subtract(c,d,q)
        if not a:
            e=sum(v*pow(prod(map(factorial,I)),-1,13) for I,v in c.items())%13
            if e:
                test={}
                for I,v in c.items():
                    subtract(test,column(I,r),v)
                assert not test
                print('p=13 r',r,'terms',len(c),'endpoint',e)
                return c
    raise ValueError('no certificate')


if __name__=='__main__':
    for r in (6,7):
        solve(r)
