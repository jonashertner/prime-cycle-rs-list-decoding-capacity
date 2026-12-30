"""Treat all remaining prime divisors simultaneously over one finite ring."""
from collections import defaultdict
from itertools import combinations
from math import factorial,prod,gcd
import json
from witness6 import profiles,read,symbolic


def resultant(f,g):
    a,b=len(f)-1,len(g)-1
    A=[[0]*i+f+[0]*(b-1-i) for i in range(b)]
    A+=[[0]*i+g+[0]*(a-1-i) for i in range(a)]
    last=1
    while len(A)>1:
        assert A[0][0]
        B=[]
        for row in A[1:]:
            differences=[x*A[0][0]-row[0]*y for x,y in zip(row[1:],A[0][1:])]
            assert all(x%last==0 for x in differences)
            B.append([x//last for x in differences])
        last,A=A[0][0],B
    return abs(A[0][0])


def linear(a,b,m):
    u,v=b[:],a[:]
    while v:
        assert gcd(v[-1],m)==1
        while len(u)>=len(v):
            k=u[-1]*pow(v[-1],-1,m)%m
            for i,x in enumerate(reversed(v)):
                u[-1-i]=(u[-1-i]-k*x)%m
            while u and not u[-1]:
                u.pop()
        u,v=v,u
    assert len(u)==2
    return -u[0]*pow(u[1],-1,m)%m


def check():
    with open('patch.json') as f:
        modulus,z0,rows=json.load(f)
    assert all(len(I)==10 and sum(I)==28 and 1<=min(I)<=max(I)<=12 for I,v in rows)
    assert len({tuple(I) for I,v in rows})==len(rows)
    profile=profiles()[-1]
    a=profile[-1]
    data=read(10,28)
    w=28
    E=[0]*max(len(b) for I,b in data)
    for I,b in data:
        for j,x in enumerate(b):
            E[j]+=x*(factorial(w)//prod(map(factorial,I)))
    while E and not E[-1]:
        E.pop()
    s=gcd(*E)
    b=[x//s for x in E]
    symbolic(10,w,3,s,b)
    R=resultant(a,b)
    for j in range(2,29):
        while R%j==0:
            R//=j
    assert R==modulus and R>1 and linear(a,b,R)==z0
    print('residual modulus',R,'square',z0)
    def mul(x,y):
        a,b=x
        c,d=y
        return (a*c+z0*b*d)%R,(a*d+b*c)%R
    C=[(1,0)]
    for i in range(1,13):
        k=pow(i,-1,R)
        C.append(mul(C[-1],((1-i)*k,k)))
    shear=defaultdict(int)
    shift=defaultdict(int)
    exp=0
    for I,v in rows:
        exp+=v*(factorial(w)//prod(map(factorial,I)))
        for j,i in enumerate(I):
            for u in range(1,i):
                shear[tuple(sorted(I[:j]+I[j+1:]+[u,i-u]))]+=v
        for j,k in combinations(range(10),2):
            t=(v,0)
            for a,y in enumerate(I):
                if a!=j and a!=k:
                    t=mul(t,C[y])
            for i in range(2):
                shift[I[j],I[k],i]+=t[i]
    assert exp%R==1
    assert not any(v%R for v in shear.values())
    assert not any(v%R for v in shift.values())
    print('residual terms',len(rows),'largest index',max(max(I) for I,v in rows),'endpoint',exp%R)


if __name__=='__main__':
    check()
