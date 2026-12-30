"""Construct the real-subfield quotient over a finite field. No factorization oracle."""
from itertools import combinations
from math import isqrt,comb

def prime(n):
    return n>=2 and all(n%i for i in range(2,isqrt(n)+1))

class Field:
    # Encoded vectors in base ell, least significant coefficient first.
    def __init__(self,ell,r):
        q=ell**r
        self.q,self.ell,self.r=q,ell,r
        def add(x,y):
            if ell==2:
                return x^y
            if r==1:
                return (x+y)%q
            z=0
            for j in range(r):
                z+=((x+y)%ell)*ell**j
                x,y=x//ell,y//ell
            return z
        self.add=add
        self.neg=[sum((-(i//ell**j)%ell)*ell**j for j in range(r)) for i in range(q)]
        for red in range(1,q):
            if red%ell==0:
                continue
            v=0
            vtab=[0]
            for _ in range(ell-1):
                v=add(v,red)
                vtab.append(v)
            x=1
            powers=[]
            while True:
                powers.append(x)
                x=add(x*ell%q,vtab[x*ell//q])
                if x==1:
                    break
            if len(powers)==q-1:
                break
        assert len(powers)==len(set(powers))==q-1
        self.reduction=red
        self.L=[0]*q
        for i,a in enumerate(powers):
            self.L[a]=i
        self.exp=powers+powers
        self.zech=[self.L[add(z,1)] if add(z,1) else -1 for z in powers]
    def mul(self,a,b):
        return self.exp[self.L[a]+self.L[b]] if a and b else 0
    def div(self,a,b):
        assert b
        return self.exp[self.L[a]+self.q-1-self.L[b]] if a else 0
    def sub(self,a,b):
        return self.add(a,self.neg[b])
    def values(self,p):
        for t in range(self.q):
            u=[2%self.ell,t]
            if t==u[0]:
                continue
            for i in range(2,p+1):
                u.append(self.sub(self.mul(t,u[-1]),u[-2]))
            if u[p]==u[0]:
                assert all(u[j]==u[-1-j] for j in range(p))
                assert len(set(u))==(p+1)//2
                return u[:p]
        raise AssertionError
    def product(self,seq):
        c=[1]
        for a in seq:
            c=[self.sub(y,self.mul(x,a)) for x,y in zip(c+[0],[0]+c)]
        return c
    def evaluate(self,c,z):
        v=0
        for a in reversed(c):
            v=self.add(a,self.mul(v,z))
        return v

def find(f,u,e,budget):
    # Equal projective directions from fixed anchor, in coefficient space
    S=list(combinations(range(1,len(u)//2+1),e))
    pol=[f.product(u[i] for i in s)[:-1] for s in S]
    mask=[sum(1<<i for i in s) for s in S]
    sub,log,n=f.sub,f.L,f.q-1
    visits=0
    for j,P in enumerate(pol):
        seen={}
        for k in range(j+1,len(S)):
            if mask[j]&mask[k]:
                continue
            visits+=1
            if visits>budget:
                return None
            diff=[sub(a,b) for a,b in zip(pol[k],P)]
            base=log[next(t for t in diff if t)]
            key=tuple((log[t]-base)%n if t else -1 for t in diff)
            if key in seen:
                l=seen[key]
                assert not mask[l]&mask[k]
                return (S[j],S[l],S[k])
            seen[key]=k
    return None

def fields():
    for p in range(11,104):
        if not prime(p):
            continue
        for ell in range(2,4*p+2):
            if ell==p or not prime(ell):
                continue
            h=next(i for i in range(1,p) if pow(ell,i,p)==1)
            r=h if h%2 else h//2
            if h>1 and p*p<=ell**h<=p**4 and ell**r<=5000:
                yield p,ell,h,r

def params(p):
    k=(p-3)//2
    for e in range(2,p//6+1):
        d=2*e
        A=min((p+2*k+d)//3,(2*p+k-d)//3)
        if d<=k and A*A>k*p:
            return e,A
    return None
def check3(f,p,h,u,triplet,k):
    e=len(triplet[0])
    polys=[f.product(u[i] for i in part) for part in triplet]
    assert len({i for part in triplet for i in part})==3*e
    x,y,z=polys
    # f(X) - c g(X) = (1-c) z(X)
    c=next(f.div(f.sub(a,d),f.sub(b,d)) for a,b,d in zip(x,y,z) if b!=d)
    assert c not in (0,1)
    assert all(f.sub(a,f.mul(c,b))==f.mul(f.sub(1,c),d) for a,b,d in zip(x,y,z))
    zeta=(0,1)
    if h%2:
        zeta=next((a,0) for a in range(f.q) if f.mul(f.sub(u[1],a),a)==1)
    else:
        assert not any(f.mul(f.sub(u[1],a),a)==1 for a in range(f.q))
    def mul(v,w):
        a,b=v; i,j=w
        return (f.sub(f.mul(a,i),f.mul(b,j)),
                f.add(f.mul(a,j),f.mul(b,f.add(i,f.mul(j,u[1])))))
    def minus(v,w):
        return tuple(f.sub(a,b) for a,b in zip(v,w))
    group=[(1,0)]
    for _ in range(p):
        group.append(mul(group[-1],zeta))
    assert group.pop()==(1,0) and len(set(group))==p
    marked={t%p for row in triplet for i in row for t in (i,-i)}
    extra=[j for j in range(p) if j not in marked][:k-2*e]
    assert len(extra)==k-2*e
    singleton=-1
    counts=[0,0,0]
    for j,a in enumerate(group):
        assert minus((u[j],0),a)==group[-j]
        scale=group[e*j%p]
        for i in extra:
            scale=mul(scale,minus(a,group[i]))
        vals=[(0,0),mul(scale,(f.evaluate(x,u[j]),0)),mul(scale,(f.mul(c,f.evaluate(y,u[j])),0))]
        if len(set(vals))==3:
            singleton=(singleton+1)%3
            pick=vals[singleton]
        else:
            pick=max(vals,key=vals.count)
        assert vals.count(pick)==1+(j in marked)+2*(j in extra)
        for i,v in enumerate(vals):
            counts[i]+=int(v==pick)
    assert min(counts)==(p+2*k+2*e)//3 and min(counts)**2>k*p
    return counts,c

def run():
    # Search budgets count tested disjoint pairs, never used for an exclusion.
    tried=hit=0
    for p,ell,h,r in fields():
        f=Field(ell,r)
        u=f.values(p)
        tried+=1
        if not params(p):
            print("extension",p,ell,h,"outside-parameters")
            continue
        e,A=params(p)
        M=comb(p//2,e)
        if M>30000:
            print("extension",p,ell,h,"unsearched",M)
            continue
        s=find(f,u,e,120000)
        if not s:
            print("extension",p,ell,h,"no-witness-within-budget")
            continue
        hit+=1
        k=(p-3)//2
        cnt,c=check3(f,p,h,u,s,k)
        assert min(cnt)==A
        print("extension",p,ell,h,ell**h,"red",f.reduction,"trace",u[1],s,c,k,cnt)
        if 4*e+(k+1)<=p and ((p+2*(k+1)+2*e)//3)**2>(k+1)*p:
            cnt,c=check3(f,p,h,u,s,k+1)
            print("extension-extra",p,ell,h,k+1,cnt,"dimension-margin",min(cnt)**2-p*(k+2))
    print("extension census",tried,hit)
if __name__=="__main__":
    run()
