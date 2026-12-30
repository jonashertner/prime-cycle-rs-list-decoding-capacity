"""Exact polynomial identities, including all coefficients of the shift."""
from collections import defaultdict
from itertools import combinations
import json
from math import comb, factorial, prod


def val(poly, t):
    a = 0
    for c in reversed(poly):
        a = a*t + c
    return a


def read(l,w):
    if l == 4:
        return [([2,2,2,2],[24,-6]), ([1,1,3,3],[24,-6]),
                ([1,1,1,5],[-5,5]), ([1,1,2,4],[10,-10]),
                ([1,2,2,3],[-53,17])]
    with open(f'cert{l}_{w}.json') as f:
        return json.load(f)


def profiles():
    return [
        (4, 8, 1, 5040, [1]),
        (7, 17, 2, 247005158400, [23,13]),
        (7, 19, 2, 11732745024000, [-13023410,10709967,-1800396,67727]),
        (10, 26, 3, 4862213796375936000000, [60510139,-24435730,2436108,-65998,25]),
    ]


def symbolic(l,w,c,scale,D,rows=None):
    if rows is None:
        rows=read(l,w)
    u=max(len(b) for I,b in rows)
    idx=max(max(I) for I,b in rows)
    assert len({tuple(I) for I,b in rows})==len(rows)
    assert all(isinstance(x,int) for I,b in rows for x in I+b)
    assert all(len(I)==l and sum(I)==w and min(I)>0 and I==sorted(I) for I,b in rows)
    N=defaultdict(int)
    E=[0]*u
    A=defaultdict(int)
    for I,b in rows:
        fac=prod(map(factorial,I))
        assert factorial(w)%fac==0
        for k,v in enumerate(b):
            E[k]+=v*(factorial(w)//fac)
            for i,y in enumerate(I):
                for t in range(1,y):
                    N[k,tuple(sorted(I[:i]+I[i+1:]+[t,y-t]))]+=v
        for keep in combinations(range(l),c-1):
            J=tuple(I[j] for j in keep)
            Y=tuple(I[j] for j in range(l) if j not in keep)
            A[J,Y,tuple(b)]+=1
    assert not any(N.values())
    assert len(D)<=u and E==[scale*v for v in D]+[0]*(u-len(D)),E
    A=[(J,Y,k,v) for (J,Y,k),v in A.items()]
    bound=w-(c-1)+2*(u-1)
    for r in range(bound+1):
        C=[comb(r,i) for i in range(idx+1)]
        values={tuple(b):val(b,r*r) for I,b in rows}
        a=defaultdict(int)
        for J,Y,k,v in A:
            a[J]+=v*values[k]*prod(C[i] for i in Y)
        assert not any(a.values()),(l,w,r)
    t=scale
    for j in range(2,w+1):
        while t%j==0:
            t//=j
    assert t==1
    print('identity',l,w,'contact',c,'jet',idx,'terms',len(rows),
          'shear slots',len(N),'shift samples',bound+1,'endpoint',scale,D if len(D)<18 else ('degree',len(D)-1))


def census():
    for p in (41,641):
        assert pow(-23*pow(13,-1,p),(p-1)//2,p)==p-1
        assert all((13*r*r+23)%p for r in range(p))
    assert 83447431200==2**5*3**4*5**2*7**2*41*641
    a,b=profiles()[1:3]
    for z in range(4):
        assert 13**3*val(b[4],z)==val(a[4],z)*val([2384130410,-324517297,11445863],z)-83447431200
    count=backup=0
    opts=[read(t[0],t[1]) for t in [a,b]]
    for p in range(11,308):
        if any(p%i==0 for i in range(2,p)):
            continue
        for r in range(p):
            j=int(val(a[4],r*r)%p==0)
            E=0
            for I,poly in opts[j]:
                E+=val(poly,r*r)*pow(prod(map(factorial,I)),-1,p)
            assert E%p,(p,r)
            count+=1
            backup+=j
    print('uniform double endpoint primes 11..307, all residues',count,'second used',backup)


if __name__=='__main__':
    for profile in profiles():
        symbolic(*profile)
    census()
