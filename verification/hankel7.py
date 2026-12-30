"""Direct Hankel checks. Finite-field Gaussian elimination."""
from math import comb, factorial, isqrt
from contact7 import prime

def rank(mat,p):
    M=[row[:] for row in mat]
    i=0
    for j in range(len(mat[0])):
        k=next((h for h in range(i,len(M)) if M[h][j]%p),None)
        if k is None: continue
        M[i],M[k]=M[k],M[i]
        v=pow(M[i][j],-1,p)
        for h in range(i+1,len(M)):
            if M[h][j]%p:
                a=M[h][j]*v%p
                M[h]=[(x-a*y)%p for x,y in zip(M[h],M[i])]
        i+=1
    return i

if __name__=='__main__':
    n=z=0
    for p in range(7,308):
        if not prime(p): continue
        for j in range(1,min(9,p//2)+1):
            e=[pow(factorial(i),-1,p) for i in range(2*j)]
            assert rank([e[a+1:a+1+j] for a in range(j)],p)==j
            for r in range(p):
                t=min(r,p-r)
                g=[comb(r,i)%p for i in range(2*j)]
                h=rank([g[a+1:a+1+j] for a in range(j)],p)
                assert h<=min(t,j)
                if t<j: assert h==t
                n+=1
        for t in range(1,p//2+1):
            j=isqrt(t*p-1)+1
            if 2*j<=p:
                assert (j-1)**2<t*p<=j*j and t<j
                z+=1
    print('Hankel rank checks',n,'near-one parameter checks',z)
