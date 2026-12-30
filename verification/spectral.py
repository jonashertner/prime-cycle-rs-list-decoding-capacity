"""Positive spectral filters with exactly bounded Jackson coefficients."""
from fractions import Fraction as F
from math import comb
from search import arc

rows = (
    (2048,6,539,3*10**7,392),
    (4096,7,583,10**10,408),
    (3072,9,564,2*10**12,417),
    (16384,9,672,10**14,F(2122,5)),
)


def count(n,j):
    return comb(2*n-j+1,3)-4*comb(max(n-j+1,0),3)


def weight(n,j):
    a=4000*10**6*count(n,j)
    b=3141*j*count(n,0)
    return (a+b-1)//b


def verify():
    assert 16*arc(5,3)-4*arc(239,2)>F(3141,1000)
    for n in range(2,65):
        for j in range(2*n+1):
            assert count(n,j)==sum((n-abs(h))*max(0,n-abs(j-h)) for h in range(1-n,n))
    for n,m,c,T,target in rows:
        ub=sum(weight(n,j) for j in range(1,2*n,2))
        assert ub<c*10**4 and T*T>4*n*(m-1)
        moments=[F(1),0,0,F(2,15),0,0,F(1286,5775),0,0]
        est=F(4,T*T)+F(1,m)
        for k in range(1,m):
            delta=2*k*(F(6,n)+F(4,T*T)+F(c,100)**(2*k-2)*F(1,T))
            est+=F(2*(m-k),m*m)*(moments[k]+delta)
        assert est+F(2*target,1000)<1
        print('spectral n m ceilSum T rankPerThousand',n,m,ub,T,target)
    assert 392*18>7000 and 408*27>11000 and 417*12>5000
    assert F(4244,10000)-F(1,60)-F(1,10**28)-F(1,30*10**28)>F(11,27)


if __name__=='__main__':
    verify()
