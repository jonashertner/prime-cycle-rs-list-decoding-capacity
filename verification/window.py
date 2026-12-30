"""Exact finite windows. Digits 1,2,3 impose F=0, G=0, F=G. 0 is blank."""
from itertools import product,combinations
from math import comb
from fractions import Fraction as F
from functools import lru_cache

@lru_cache(None)
def gram(L,lam):
    n=2*L+1
    Q=[[F(int(i==j)) for i in range(n)] for j in range(n)]
    for s in range(1,L+1):
        weight=F(1,s*(s+1))*lam**(-2*s)
        u=[(-1)**i*comb(2*s,i) for i in range(2*s+1)]
        for offset in range(n-2*s):
            for i,x in enumerate(u):
                for j,y in enumerate(u):
                    Q[i+offset][j+offset]+=weight*x*y
    return Q

@lru_cache(None)
def bound(word,lam):
    L=len(word)//2
    assert len(word)==2*L+1 and type(lam) is F and lam>0
    v=[((1,0),(0,1)),((0,1),),((1,0),),((1,1),)]
    basis=[(i,x,y) for i,c in enumerate(word) for x,y in v[c]]
    W=gram(L,lam)
    M=[[W[i][j]*(x*s+y*t) for j,s,t in basis]+[F(x*(i==L)),F(y*(i==L))]
       for i,x,y in basis]
    n=len(M)
    for i in range(n):
        assert M[i][i]>0
        M[i]=[x*F(M[i][i].denominator,M[i][i].numerator) for x in M[i]]
        for j in range(n):
            if j!=i and M[j][i]:
                M[j]=[x-M[j][i]*y for x,y in zip(M[j],M[i],strict=True)]
    B=[sum(row[t-2]*v[t+1] for row,v in zip(M,basis) if v[0]==L) for t in (0,1)]
    return min(1,2*B[0])+min(1,2*B[1])

def test():
    from generic import primes
    lam=F(17,9)
    vals=[bound(w,lam) for w in product(range(4),repeat=3)]
    assert all(0<=x<=2 for x in vals)
    # F=0 at the center leaves a single component. If G=0 on both
    # neighbors, the quadratic form on the center is 1+2/lam^2.
    assert bound((2,1,2),F(1))==F(2,3)
    assert bound((2,1,2),F(1,2))==F(2,9)
    assert bound((0,0,0),F(1))==2
    assert gram(2,F(1))[2][2]==1+F(1,2)*6+F(1,6)*36
    assert bound((2,2,1,2,2),F(1))==F(1,5)
    for p in primes():
        # Exact affine averages and second moments in each finite sample.
        col=[(i*i%p)%4 for i in range(p)]
        counts=[col.count(t) for t in range(4)]
        loss=[0]*4
        for a in range(1,p):
            for b in range(p):
                w=(col[(b-a)%p],col[b],col[(b+a)%p])
                for j in range(4):loss[j]+=(w.count(j)*p-3*counts[j])**2
        assert loss==[3*(p-3)*n*(p-n)*p for n in counts]
        # Single-color masks with blanks.
        # One constant direction survives at every site. Its projection has
        # center trace at least 1/p regardless of the spacings.
        for j in range(1,4):
            assert min(bound(w,lam) for w in product((0,j),repeat=3))*p>=1
    print("Finite-window Gram and affine variance controls",len(vals),len(primes()))

if __name__=="__main__": test()
