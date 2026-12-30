"""Separate falsification sweeps, never used to infer a uniform statement."""
from itertools import combinations
from overlap import prime,primes,finite

def reduced_degree(p, z, sites):
    # z primitive at p (field characteristic), sites list (exponent, row)
    d=len(sites[0][1])
    values=[[int(a==b) for b in range(d)] for a in range(d)]
    polys=[[[x] for x in t] for t in values]
    def test(col,h,x):
        return sum(c*eval1(f,x) for c,f in zip(h,col))%p
    def eval1(f,x):
        y=0
        for a in reversed(f):
            y=(x*y+a)%p
        return y
    degrees=[0]*d
    for i,h in sites:
        x=pow(z,i,p)
        e=[test(c,h,x) for c in polys]
        j=min((j for j,t in enumerate(e) if t),key=lambda j: degrees[j])
        inv=pow(e[j],-1,p)
        for l in range(d):
            if j==l or not e[l]:continue
            t=e[l]*inv%p
            for a,b in zip(polys[l],polys[j]):
                for u,y in enumerate(b):
                    a[u]=(a[u]-t*y)%p
        polys[j]=[[(-x*a[0])%p]+[(u-x*v)%p for u,v in zip(a,a[1:])]+[a[-1]]
                  for a in polys[j]]
        degrees[j]+=1
    assert sum(degrees)==len(sites)
    c=polys[degrees.index(min(degrees))]
    assert all(test(c,h,pow(z,i,p))==0 for i,h in sites)
    return sorted(degrees)

def masks():
    for p in primes():
        q=next(p*i+1 for i in range(6,2000,6) if prime(p*i+1))
        g=next(i for i in range(2,p) if len({pow(i,x,p) for x in range(p-1)})==p-1)
        w=next(pow(i,(q-1)//p,q) for i in range(2,q) if pow(i,(q-1)//p,q)!=1)
        c={pow(g,j,p):j%3 for j in range(p-1)}
        c[0]=0
        out=[p,q]
        for u in [0,7*p//72,p//5,p//3,p//2]:
            R=sorted(range(p),key=lambda i:(i*i%p,c[i]))[u:]
            d=(len(R)-2)//2
            ds=reduced_degree(q,w,[(x,[(1,0),(0,1),(1,1)][c[x]]) for x in R])
            out.append(sum(max(0,d+1-e) for e in ds))
        yield out

def high():
    for p in primes():
        q,z=finite(p)
        out=[p,q]
        for size in (4,5):
            pairs=list(combinations(range(size),2))
            order=sorted(range(p),key=lambda x:(x*x%p,x))
            marks=[]
            for j,i in enumerate(order):
                a,b=pairs[j%len(pairs)]
                h=tuple(int(a==l)-int(b==l) for l in range(1,size))
                marks.append((i,h))
            ds=reduced_degree(q,z,marks)
            out.extend([ds[0],ds[-1]])
        yield out

if __name__=='__main__':
    from sys import argv
    for row in (high() if '--high' in argv else masks()):print(*row,flush=True)
