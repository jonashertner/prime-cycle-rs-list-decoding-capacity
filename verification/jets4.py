"""Coefficient-state falsification at every prime 7 through 307."""
from math import comb
from itertools import product
from harmonic4 import prime

def difference(p, a, h, delta):
    # For a fixed total degree l, row j multiplies u^j X^(l-j).
    d=len(h)
    mixed={}
    for l in range(1,d+1):
        for j in range(l):
            c=sum(t*y for t,y in zip(h[j],a[l]))*comb(l,j)
            for r in range(l-j):
                k=(r,l-r)
                mixed[k]=(mixed.get(k,0)+c*comb(l-j,r)*pow(delta,l-j-r,p))%p
    return {k:v for k,v in mixed.items() if v}

def expansion(p,a,x,u):
    d=len(a)-1
    return [tuple(sum(comb(l,j)*a[l][r]*pow(x,l-j,p)*pow(u,j,p)
                      for l in range(j,d+1))%p for r in range(len(a[0])))
            for j in range(d+1)]

def check():
    count=0
    zero=0
    for p in range(7,308):
        if not prime(p):
            continue
        for s in range(1,min(6,p-1)+1):
            for case in range(4):
                a=[(0,0)]+[(i**2+1,(2*(i**2+1) if i>case else i**3+case)) for i in range(1,s+1)]
                for delta in (1,2,p-1):
                    x,u=case+11,p-3
                    z=expansion(p,a,x,u)
                    shifted=expansion(p,a,x+delta*u,u)
                    assert all(shifted[j][r]==sum(z[l][r]*pow(delta,l-j,p)*comb(l,j)
                         for l in range(j,s+1))%p for r in range(2) for j in range(s+1))
                    for c in range(s+1):
                        h=[(-2,1) if j>=c else (j*c+2,j-1) for j in range(s)]
                        diff=difference(p,a,h,delta)
                        resonant=all(sum(t*v for t,v in zip(h[j],a[l]))%p==0
                                     for j in range(s) for l in range(j+1,s+1))
                        assert bool(diff)!=resonant
                        lhs=sum((shifted[j][r]-z[j][r])*h[j][r] for j in range(s) for r in range(2))
                        rhs=sum(v*pow(x,i,p)*pow(u,j,p) for (i,j),v in diff.items())
                        assert (lhs-rhs)%p==0
                        count+=1
                        zero+=int(resonant)
    # Adversarial failure if p<=s. A formal polynomial with zero shift difference as a function.
    for p in (2,3,5,7,11,13):
        assert all((x**p-x)%p==0 for x in range(p))
    print("coefficient state",count,"resonant",zero,"bad degree controls",6)
if __name__=='__main__':
    check()
