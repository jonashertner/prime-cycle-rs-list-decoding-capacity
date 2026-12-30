"""Exact truncated determinant tests."""
from math import comb,factorial
from fractions import Fraction as F
from itertools import combinations,permutations

def mult(A,B):
    C=[F(0)]*(len(A)+len(B)-1)
    for i,a in enumerate(A):
        for j,b in enumerate(B):
            C[i+j]+=a*b
    return C

def remainder(A,B):
    A=A[:]
    while len(A)>=len(B):
        d=A[-1]*F(1,B[-1])
        for i,b in enumerate(B):
            A[len(A)-len(B)+i]-=d*b
        while A and not A[-1]:
            A.pop()
    return A

def detpoly(A):
    out=[]
    for I in permutations(range(len(A))):
        v=[(-1)**sum(a>b for i,a in enumerate(I) for b in I[i+1:])]
        for j,i in enumerate(I):
            if not A[j][i]:
                break
            v=mult(v,A[j][i])
        else:
            out+=[0]*(len(v)-len(out))
            for j,c in enumerate(v):
                out[j]+=c
    return out

def rank(A,p):
    A=[v.copy() for v in A]
    k=0
    for j in range(len(A[0])):
        for i in range(k,len(A)):
            if not A[i][j]%p:
                continue
            A[i],A[k]=A[k],A[i]
            v=pow(A[k][j],-1,p)
            for a in range(k+1,len(A)):
                t=A[a][j]*v%p
                if t:
                    A[a]=[(u-t*b)%p for u,b in zip(A[a],A[k])]
            k+=1
            break
    return k

def motifs(P,Q,G,fac,rhs,cofactor,cross):
    a=len(P)
    size=2*a
    C=[[1]]
    for i in range(1,2*size):
        C.append(mult(C[-1],[F(1-i,i),F(1,i)]))
    A=[[C[j-i] if j>=i else [] for i in P] for j in Q]
    f=detpoly(A)
    prod=[fac]
    for w in rhs:
        prod=mult(prod,w)
    assert f==prod and not remainder(f,G)
    E=[[[F(1,factorial(j-i))] if j>=i else [] for i in P] for j in Q]
    assert detpoly(E)==[f[-1]]
    v=[detpoly([row[:i]+row[i+1:] for row in A[:-1]]) for i in range(a)]
    w=[detpoly([row[1:] for row in A[:i]+A[i+1:]]) for i in range(a)]
    assert remainder(v[0],G)==cofactor
    g=[]
    for i in range(a):
        for j in range(a):
            z=mult(mult(v[i],w[j]),C[size+Q[j]-P[i]])
            g+=[0]*(len(z)-len(g))
            for k,c in enumerate(z):
                g[k]+=(-1)**(i+j)*c
    assert remainder(g,G)==cross
    print("motif",size,"exp",f[-1],"cofactor",*cofactor,"coupling",*cross)
    ok=[]
    for p in range(7,308):
        if any(p%i==0 for i in range(2,p) if i*i<=p):
            continue
        for r in range(2*size,p-2*size+1):
            if sum(u*r**j for j,u in enumerate(G))%p:
                continue
            if any(u.numerator%p==0 or u.denominator%p==0 for u in (cross[-1],cofactor[-1],f[-1])):
                continue
            n=min(r,p-r)//size
            I=[i+size*b for b in range(n) for i in P]
            J=[j+size*b for b in range(n) for j in Q]
            base=[[comb(r,j-i)%p if j>=i else 0 for i in I] for j in J]
            exp=[[pow(factorial(j-i),-1,p) if j>=i else 0 for i in I] for j in J]
            assert rank(base,p)==n*a-1 and rank(exp,p)==n*a
            ok.append((p,r,n))
    print("finite couplings",size,len(ok),"first",ok[0],"longest",max(z for x,y,z in ok))

def pivots():
    tests=zero=0
    for p in range(7,308):
        if any(p%i==0 for i in range(2,p) if i*i<=p):
            continue
        for m in range(2,min(9,p//2)+1):
            for a in range(1,m):
                b=m-a
                L=list(combinations(range(m),a))
                pairs=[]
                if p<=37 and m<=6:
                    for P in L:
                        for Q in L:
                            if any(i>j for i,j in zip(P,Q)):
                                continue
                            exp=[[pow(factorial(j-i),-1,p) if j>=i else 0 for i in P] for j in Q]
                            if rank(exp,p)==a:
                                pairs.append((P,Q))
                else:
                    P=tuple(range(a))
                    pairs=[(P,tuple(range(b,m)))]
                for P,Q in pairs:
                    for r in sorted({m,p-m,p//2}):
                        k=rank([[comb(r,j-i)%p if j>=i else 0 for i in P] for j in Q],p)
                        defect=a-k
                        assert k>=sum(i<a for i in P)
                        assert b-defect>=b-sum(i<b for i in Q)
                        assert 2*defect<=max(a,b) and 3*defect<=a+b
                        tests+=1
                        zero+=int(defect>0)
    print("filtered pivot tests",tests,"positive defect",zero)

def obstruction():
    count=0
    m=7
    for e in range(1,5):
        for I in combinations(range(m),e):
            for J in combinations(range(m),e):
                scores=[]
                for P in permutations(I):
                    if all(i<=j for i,j in zip(P,J)):
                        scores.append((sum((j-i)*(2*m-j+i) for i,j in zip(P,J)),P))
                if all(i<=j for i,j in zip(I,J)):
                    top=max(scores)[0]
                    assert [P for v,P in scores if v==top]==[I]
                else:
                    assert not scores
                count+=1
    print("kernel pivot pairing tests",count)

if __name__=="__main__":
    obstruction()
    pivots()
    x=[0,1]
    motifs([0,1,3],[1,4,5],[9,7],F(1,240),
           [x,x,[-1,1],[-2,1],[1,1],[9,7]],[F(-9,7)],
           [F(155463624,96889010407)])
    motifs([0,1,3,5],[2,4,6,7],[-97,0,17],F(1,20160),
           [x,x,x,x,[-1,0,1],[-4,0,1],[-97,0,17]],[0,F(97,17)],
           [0,F(-5953107272711420,210161316140106903)])
