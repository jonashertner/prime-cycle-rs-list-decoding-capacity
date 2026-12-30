"""Reproducible instances with exact agreement at the requested threshold."""
import json
from decode import normalize,scale,shift,plus,sub,ceval,residue,evaluate

def threshold(p):
    return (13*p+19)//20

def pair(p,collision=False):
    k=(p-1)//2
    A=threshold(p)
    r=2*A-p
    q,z=residue(p)
    c=normalize([1,1]+[0]*(p-2))
    null=(0,)*p
    f=[]
    for i in range(k+1):
        j=min(i,k-i)
        real=plus(scale(c,3+j*(k-j)),plus(shift(c,j+2),shift(c,-j-2)))
        f.append(real)
    def factor(poly,s,sign):
        return [sub(a,scale(shift(b,s),sign)) for a,b in zip([null]+poly,poly+[null])]
    gap=[scale(c,q if collision else 1)]
    for s in range(-(r//2),r//2+1):
        gap=factor(gap,s,1)
    if r<k:
        gap=factor(gap,0,1)
    while len(gap)<k+1:
        gap=factor(gap,0,-1)
    g=[plus(a,b) for a,b in zip(f,gap)]
    assert len(gap)==k+1 and r<k
    w=[ceval(f if i<=k else g,i) for i in range(p)]
    for i,row in enumerate(w):
        conj=normalize([row[-j] for j in range(p)])
        assert shift(conj,k*i)==shift(row,-1)
    for h in (f,g):
        assert sum(ceval(h,i)==row for i,row in enumerate(w))==A
    return dict(field='cyclotomic',p=p,k=k,A=A,q=q,root=z,
                word=[list(r[:-1]) for r in w]),{tuple(a[:-1] for a in h) for h in (f,g)}

def split(p):
    k=(p-1)//2
    A=threshold(p)
    q,z=residue(p)
    xs=[pow(z,i,q) for i in range(p)]
    def mix(x):
        return ((x+17)**11+37*(x+5)**7+17*(x+1)**3+3*x+13)%q
    f=tuple(mix(i) for i in range(k+1))
    order=sorted(range(p),key=lambda i:(mix(p+i),i))
    h=set(order[:A])
    w=[(evaluate(f,x,q)+(0 if i in h else 1+mix(2*p+i)%(q-1)))%q for i,x in enumerate(xs)]
    return dict(field='split',p=p,k=k,A=A,q=q,root=z,word=w),f

def examples():
    yield split(43)[0]
    yield pair(43)[0]
    yield pair(19,True)[0]

if __name__=='__main__':
    for data in examples():
        print(json.dumps(data,separators=(',',':')))
