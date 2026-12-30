"""Exact divided-product and consecutive-root certificates, including M=p."""
from math import comb

def prime(p):
    return p >= 2 and all(p%i for i in range(2,p) if i*i<=p)

def evaluate(a,x,p):
    v=0
    for c in reversed(a):
        v=(v*x+c)%p
    return v

def multiply(a,b,p):
    c=[0]*(len(a)+len(b)-1)
    for j,u in enumerate(a):
        for i,v in enumerate(b):
            c[i+j]+=u*v
    return [v%p for v in c]

def product(roots,p):
    a=[1]
    for y in roots:
        a=multiply(a,[-y,1],p)
    return a

def pivots(matrix,p):
    basis={}
    for row in matrix:
        v=list(row)
        for i,a in enumerate(v):
            if a:
                if i not in basis:
                    t=pow(a,-1,p)
                    basis[i]=[b*t%p for b in v]
                    break
                v[i+1:]=[(w-a*z)%p for w,z in zip(v[i+1:],basis[i][i+1:])]
                v[i]=0
    return basis

def kernel(basis,n,p):
    for j in range(n):
        if j in basis:
            continue
        v=[int(i==j) for i in range(n)]
        for i in sorted(basis,reverse=True):
            v[i]=(-sum(x*y for x,y in zip(v,basis[i])))%p
        yield v

def divided(v,r,p):
    return [a*comb(j,r)%p for j,a in enumerate(v) if j>=r]

def translate(v,b,p):
    return [sum(v[j]*comb(j,i)*pow(b,j-i,p) for j in range(i,len(v)))%p
            for i in range(len(v))]

def test(p,r,d,g,checkjets):
    M=2*d+g
    assert 1<=r<=d and M<=p
    # Dual moment equations after factoring out the evaluation polynomial.
    v=product(range(d+1),p)
    matrix=[]
    for j in range(M-d-1):
        c=divided([0]*j+v,r,p)
        matrix.append([evaluate(c,i,p) for i in range(d+1)])
    a=pivots(matrix,p)
    # Independent common-root deficit on L(T)*Q(T).
    L=product(range(d+1,M),p)
    cols=[divided([0]*j+L,r,p) for j in range(d+1)]
    w=pivots([[evaluate(col,x,p) for col in cols] for x in range(d+1,M)],p)
    assert len(w)==len(a)
    if len(a)==d+1:
        return 0,0
    u=[product(range(1+i,M+i),p) for i in range(d+1)]
    jets=0
    for b in kernel(a,d+1,p):
        z=[sum(co*y[j] for co,y in zip(b,u))%p for j in range(M)]
        assert any(z)
        dz=divided(z,r,p)
        assert all(evaluate(z,x,p)==evaluate(dz,x,p)==0 for x in range(d+1,M))
        assert 3*g*g<=9*r*r+2*r*p-6*r-2*p or 6*(d-r)+3*g>p
        if not checkjets:
            continue
        for k in range(r,min(g+1,d+g)):
            assert (2*k-r+1)*(d+g-k)<=k*(M-k)
            for x in range(d+1,M-k+1):
                pv=pivots([translate(z,x+i,p) for i in range(k)],p)
                assert len(pv)==k
                assert not ({0,r}&set(pv))
                assert sum(pv)-k*(k-1)//2>=2*k-r+1
                jets+=1
    return d+1-len(a),jets

def main():
    tests=hits=jets=boundary=0
    for p in range(7,308):
        if not prime(p):
            continue
        for d in range(1,min(20,p//2)+1):
            for r in range(1,d+1):
                if p>43 and d>3:
                    continue
                for g in range(1,p-2*d+1):
                    a,j=test(p,r,d,g,p<=31)
                    tests+=1
                    hits+=a
                    jets+=j
                    boundary+=int(2*d+g==p)
                    if not a:
                        break
        if p>43:
            for r in (1,2,3):
                a,j=test(p,r,p//2,1,False) if p<=67 else test(p,r,4,p-8,False)
                tests+=1
                hits+=a
                jets+=j
                boundary+=1
    print("consecutive roots through 307: rectangles",tests,"kernel vectors",hits,
          "common jets",jets,"M=p",boundary)
    # v2 witness, the first failure of g<=4, and the larger v3 exception.
    for p,r,H,g in ((23,4,4,4),(31,10,2,6),(89,11,6,7)):
        assert test(p,r,H+r,g,False)[0]>0
    print("formal controls 23 31 89 pass")
    # Saturation of unramified case and exact Wronskian arithmetic.
    for p in range(7,308):
        if not prime(p):
            continue
        for r in range(1,p//2+1):
            for H in range(min((p-3)//6,p//2-r)+1):
                d=r+H
                for g in range(1,min(p-2*d,(p-6*H)//3)+1):
                    k=(g+r-1)//2
                    if g>r and (2*k-r+1)*(d+g-k)>k*(2*d+g-k):
                        continue
                    assert 3*g*g<=9*r*r+2*r*p-6*r-2*p
                    assert 24*r>p or 27*g<5*p
                    assert 50*r>p or 1000*g<121*p
    print("quadratic arithmetic all profiles through 307 pass")

if __name__=="__main__":
    main()
