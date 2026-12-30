"""Rational finite-window procedure. Exhaustive search is of theoretical interest only."""
from fractions import Fraction as F
from itertools import product, count, combinations_with_replacement
from math import factorial,ceil
from window import bound

def cosine(x,t):
    return sum((-1)**j*x**(2*j)*F(1,factorial(2*j)) for j in range(t+1))

def width(a,b):
    # a < r < b. Obtain rational lam strictly between 2-2cos(pi*r)
    # and 2-2cos(pi*b). Machin bounds for pi, alternating cosine bounds.
    assert 0<=a<b<=F(1,2)
    r=(a+b)*F(1,2)
    def arc(n,k):
        return sum(F((-1)**j,(2*j+1)*n**(2*j+1)) for j in range(k+1))
    for t in count(1):
        lower=16*arc(5,2*t+1)-4*arc(239,2*t)
        upper=16*arc(5,2*t)-4*arc(239,2*t+1)
        lo=2-2*cosine(upper*r,2*t+1)
        hi=2-2*cosine(lower*b,2*t)
        if 0<lo<hi:
            return r,(lo+hi)*F(1,2)

def bins(eta):
    assert type(eta) is F and 0<eta<=1
    M=ceil(4*F(eta.denominator,eta.numerator))
    for j in range(1,M+1):
        a=F(j,M)
        alpha=2*a+eta-F(2,M)
        if alpha<=1:
            yield a,alpha

def system(L,a,alpha):
    r,lam=width(a,alpha*F(1,2))
    words=list(product(range(4),repeat=2*L+1))
    rows=[[bound(w,lam)-(r-a) for w in words]]
    for k in range(1,L+1):
        for j in range(4):
            def term(w):
                freq=F(w[L:L+k].count(j),k)
                return F(1,k)-max(F(0),freq-(a if j else 1-alpha))**2
            rows.append(list(map(term,words)))
    def equality(X,Y):
        for tag in sorted(set(X)|set(Y)):
            row=[(u==tag)-(v==tag) for u,v in zip(X,Y,strict=True)]
            if any(row):
                rows.extend([row,[-t for t in row]])
    equality([w[:-1] for w in words],[w[1:] for w in words])
    for h in range(2,L+1):
        k=L//h
        equality([w[L-k:L+k+1] for w in words],
                 [tuple(w[L+h*j] for j in range(-k,k+1)) for w in words])
    return rows

def separate(rows,t):
    # Nonnegative integer multiplier vector of total weight t.
    for J in combinations_with_replacement(range(len(rows)),t):
        if all(sum(row)<0 for row in zip(*(rows[i] for i in J),strict=True)):
            return J
    return None

def search(a,alpha):
    # Dovetail over window radius L and multiplier weight t.
    for total in count(2):
        for L in range(1,total):
            result=separate(system(L,a,alpha),total-L)
            if result is not None:
                return L,result

def universal(eta):
    table=[(a,h,*search(a,h)) for a,h in bins(eta)]
    return 1+2*max(row[2] for row in table),table

def test():
    for eta in (F(1,9),F(1,12),F(1,30)):
        for a,h in bins(eta):
            r,lam=width(a,h*F(1,2))
            assert a<r<h*F(1,2) and 0<lam<2
    assert separate([[1,-2],[-2,1]],1) is None
    assert separate([[1,-2],[-2,1]],2)==(0,1)
    assert separate([[1,-1],[-1,1]],4) is None
    # Every constant color has large projection in this first window.
    rows=system(1,F(4,9),F(1))
    assert len(rows[0])==64 and separate(rows,1) is None
    print("Rational window search controls. No numerical asymptotic cutoff asserted.")

if __name__=="__main__": test()
