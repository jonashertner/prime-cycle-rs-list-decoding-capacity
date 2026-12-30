"""Support branching without root extraction on a one-parameter family."""
from math import isqrt
from itertools import count

def prime(x):
    return x>=2 and all(x%i for i in range(2,isqrt(x)+1))

def rem(a,b,q):
    a=list(a)
    while len(a)>=len(b):
        z=a[-1]*pow(b[-1],-1,q)%q
        for i,y in enumerate(reversed(b)):
            a[-1-i]=(a[-1-i]-z*y)%q
        assert a.pop()==0
    while a and a[-1]==0:
        a.pop()
    return a

def gcd(a,b,q):
    while b:
        a,b=b,rem(a,b,q)
    return [(x*pow(a[-1],-1,q))%q for x in a]

def addmul(a,b,c,q):
    z=list(a)+[0]*(max(0,len(b)+len(c)-1-len(a)))
    for i,x in enumerate(b):
        for j,y in enumerate(c):
            z[i+j]=(z[i+j]+x*y)%q
    while z and not z[-1]:
        z.pop()
    return z

def split(p,q):
    assert prime(p) and prime(q) and (q-1)%p==0
    r=next(t for v in count(2) if (t:=pow(v,(q-1)//p,q))!=1)
    xs=[pow(r,i,q) for i in range(p)]
    assert len(set(xs))==p
    a=30
    g=[1]
    for x in xs[:2*a-p]:
        g=addmul([],g,[-x,1],q)
    def ev(f,x):
        z=0
        for c in reversed(f):
            z=(z*x+c)%q
        return z
    # f_t = t G + (t^2-t). The word is zero through position a-1,
    # then G. Candidate t=0,1 have exactly a hits.
    diffs=[]
    for i,x in enumerate(xs):
        v=ev(g,x)
        diffs.append([0 if i<a else (-v)%q,(v-1)%q,1])
    prod=[[1]]+[[] for _ in range(a-1)]
    for di in diffs:
        prod=[addmul(prod[j-1] if j else [],prod[j],di,q) for j in range(a)]
    target=[]
    for e in prod:
        target=gcd(target,e,q)
    assert target
    answers=set()
    def walk(i,hits,eq,ne):
        # Radical membership in the univariate equality ideal.
        if len(eq)<2:
            return
        z=[1]
        for _ in range(len(eq)-1):
            z=rem(addmul([],z,ne,q),eq,q)
        if not z:
            return
        if i==p:
            assert len(hits)>=a
            answers.add(hits)
            return
        walk(i+1,hits+(i,),gcd(eq,diffs[i],q),ne)
        walk(i+1,hits,eq,addmul([],ne,diffs[i],q))
    walk(0,(),target,[1])
    assert answers=={tuple(range(a)),tuple(range(2*a-p))+tuple(range(a,p))}
    return len(target)-1,len(answers)

def main():
    q=next(43*i+1 for i in count(10**8) if prime(43*i+1))
    for ell in (173,q):
        d,n=split(43,ell)
        print('root-free support control H43',ell,'gcd degree',d,'supports',n)
    # Radical power is essential on a repeated root.
    assert rem([0,1],[0,0,1],173) and not rem([0,0,1],[0,0,1],173)
if __name__=='__main__':
    main()
