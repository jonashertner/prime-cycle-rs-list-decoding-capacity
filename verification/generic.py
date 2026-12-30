"""Finite cyclotomic gap certificate, all primes and all active lengths.
The certificate polynomial at each normal index is tested by direct convolution.
All arithmetic uses integers. No numerical linear algebra is used.
"""
from math import isqrt
from hashlib import sha256
from functools import lru_cache

def primes():
    return [p for p in range(7,308) if all(p%d for d in range(2,isqrt(p)+1))]

def pack(a):
    return int.from_bytes(b''.join(v.to_bytes(4,'little') for v in a),'little')

def unpack(w,n,p):
    z=w.to_bytes(max(4*n,(w.bit_length()+7)//8),'little')
    return [int.from_bytes(z[4*i:4*i+4],'little')%p for i in range(n)]

def tails(p):
    # Up to p-1 factors per convolution coefficient. Packing does not carry.
    assert p**3 < (1<<32)
    m=p-1
    s=[1]
    log=[(-1)**i*pow(i+1,-1,p)%p for i in range(m)]
    for j in range(1,m):
        s.append(-sum(log[i]*s[j-i] for i in range(1,j+1))%p)
    base=pack(s)
    assert unpack(base*pack(log),m,p)==[1]+[0]*(m-1)
    a=s
    for r in range(1,(p-1)//2+1):
        if r>1:
            a=unpack(pack(a)*base,m,p)
        yield r,a[r+1:m]

def normal(s,p):
    # Construct monic orthogonal polynomials over F_p.
    n=len(s)
    data=pack(s)
    A=[1]
    previous=None
    while True:
        k=len(A)-1
        assert A[-1]==1 and all(0<=x<p for x in A)
        v=unpack((data*pack(A[::-1]))>>(32*k),n-k,p)
        assert not any(v[:k])
        t=next((i for i in range(k,n-k) if v[i]),n-k)
        # The new block has size ell. If t=n-k there is no new pivot.
        ell=t-k+1
        yield k,t,A
        j=t+1
        if t==n-k or 2*j>n:
            return
        # These operations are only the witness generator. In the next
        # iteration every required moment of B is checked from scratch.
        B=[0]*ell+A
        u=v[ell:ell+j]
        if k:
            old,oldv=previous
            c=u[k-1]*pow(oldv[k-1],-1,p)%p
            for i,x in enumerate(old):
                B[i]=(B[i]-c*x)%p
            for i in range(k-1,j):
                u[i]=(u[i]-c*oldv[i])%p
        inv=pow(v[t],-1,p)
        for shift in reversed(range(ell)):
            c=u[t-shift]*inv%p
            if c:
                for i,x in enumerate(A):
                    B[shift+i]=(B[shift+i]-c*x)%p
                for i in range(t-shift,j):
                    u[i]=(u[i]-c*v[i+shift])%p
        previous=(A,v)
        A=B

def direct(s,H,g,p):
    """Independent small rectangular check. Returns true for a kernel."""
    basis={}
    for i in range(H+g-1):
        v=s[i:i+H+1]
        assert len(v)==H+1
        for j,x in enumerate(v):
            if not x:continue
            if j not in basis:
                u=pow(x,-1,p)
                basis[j]=[u*y%p for y in v[j:]]
                break
            v[j:]=[(y-x*z)%p for y,z in zip(v[j:],basis[j],strict=True)]
    return len(basis)<=H

@lru_cache(None)
def profile(p):
    unrestricted=full=1
    rows=blocks=0
    digest=sha256()
    for r,s in tails(p):
        through=-1
        for k,t,A in normal(s,p):
            blocks+=1
            digest.update(pack(A).to_bytes(4*len(A),'little'))
            assert k==through+1
            for H in range(k,min(t,(p-1)//2-r)+1):
                through=H
                rows+=1
                # In the tail, row degrees are 0..H+g-2.
                x=t-H+1
                if p<=43:
                    for g in range(1,p-2*(H+r)+1):
                        assert direct(s,H,g,p)==(g<=x)
                # g<=p-2(H+r) from D>=H+r.
                # g<=floor((p-6H)/3) from n<=3(D-H).
                x=min(x,p-2*(H+r),(p-6*H)//3)
                if x>unrestricted:
                    unrestricted=x
                if x%2==0:
                    x-=1
                full=max(full,x)
            if through==(p-1)//2-r:break
        assert through==(p-1)//2-r
    assert rows==((p-1)//2)*((p+1)//2)//2
    low=(p-full)//2
    assert 27*low>11*p
    assert unrestricted<=7
    return p,unrestricted,full,low,rows,blocks,digest.hexdigest()

def cap(p):
    return profile(p)[1]

def main():
    print('p,max_gap,max_full_gap,min_full_D,profiles,normal_witnesses,certificate_digest')
    for p in primes():
        print(*profile(p),sep=',',flush=True)

if __name__=='__main__':
    main()
