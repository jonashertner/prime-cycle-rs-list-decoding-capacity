"""Prime-cycle list recovery. JSON input and output. See decoder5.md."""
from math import gcd, isqrt
from pathlib import Path
import argparse
import json
import subprocess
import sys

def prime(x):
    return 2<=x<=2147483647 and all(x%j for j in range(2,isqrt(x)+1))

def require(cond,msg):
    if not cond:
        raise ValueError(msg)

def residue(p,q=None,z=None):
    if q is None:
        q=next(i for i in range(p+1,2147483648,p) if prime(i))
    require(prime(q) and (q-1)%p==0,'q must be a split prime <= 2147483647')
    if z is None:
        z=next(a for i in range(2,q) if (a:=pow(i,(q-1)//p,q))!=1)
    require(1<z<q and pow(z,p,q)==1,'root must have order p')
    return q,z

class Engine:
    def __init__(self,exe):
        self.solver=subprocess.Popen([str(Path(exe).resolve())],stdin=subprocess.PIPE,
                                     stdout=subprocess.PIPE,text=True)
    def __enter__(self):
        return self
    def __exit__(self,*_):
        self.solver.stdin.close()
        self.solver.stdout.close()
        if self.solver.wait():
            raise RuntimeError('cycle solver failed')
    def call(self,x,w,k,A,q):
        n=len(x)
        require(len(w)==n and k>=0 and k<A<=n<=512,'invalid dimensions')
        request=[n,k,A,q,*x,*(y%q for y in w)]
        self.solver.stdin.write(' '.join(map(str,request))+'\n')
        self.solver.stdin.flush()
        count,nodes,pencils,ratios,unbalanced,verifications=map(int,self.solver.stdout.readline().split())
        polys=[tuple(map(int,self.solver.stdout.readline().split())) for _ in range(count)]
        return polys,dict(n=n,nodes=nodes,pencils=pencils,ratios=ratios,unbalanced=unbalanced,
                          verifications=verifications,count=count)

def evaluate(f,x,q):
    v=0
    for a in reversed(f):
        v=(v*x+a)%q
    return v

def normalize(v):
    return tuple(x-v[-1] for x in v)

def shift(a,i):
    j=i%len(a)
    return normalize(a[-j:]+a[:-j])

def sub(a,b):
    return tuple(x-y for x,y in zip(a,b))

def plus(a,b):
    return tuple(x+y for x,y in zip(a,b))

def scale(a,n):
    return tuple(x*n for x in a)

def divide(a,i,j):
    # p*a/(z^i-z^j), via a single cycle of differences.
    p=len(a)
    total=sum(a)
    c=[0]*p
    h=0
    for _ in range(1,p):
        nxt=(h+j-i)%p
        c[nxt]=c[h]+p*a[(h+j)%p]-total
        h=nxt
    return normalize(c)

def interpolate(word,idx,k):
    # The divided difference of order j is stored times p^j.
    p=len(word)
    d=[word[i] for i in idx[:k+1]]
    for j in range(1,k+1):
        for i in range(k,j-1,-1):
            d[i]=divide(sub(d[i],d[i-1]),idx[i],idx[i-j])
    poly=[d[k]]
    for j in range(k-1,-1,-1):
        poly=[sub(scale(d[j],p**(k-j)),shift(poly[0],idx[j]))]+[
              sub(poly[l-1],shift(poly[l],idx[j])) for l in range(1,len(poly))]+[poly[-1]]
    return tuple(poly)

def ceval(poly,i):
    v=poly[-1]
    for a in reversed(poly[:-1]):
        v=plus(shift(v,i),a)
    return v

def reduce_node(p,errors,q,z):
    modulus=q
    valuation=0
    while True:
        v=[evaluate(row,z,modulus) for row in errors]
        if any(v):
            power=modulus//q
            require(all(x%power==0 for x in v),'bad valuation')
            return valuation,[x//power for x in v]
        delta=(pow(z,p,q*modulus)-1)//modulus
        z+=modulus*((-delta*pow(p*pow(z,p-1,q),-1,q))%q)
        modulus*=q
        require(pow(z,p,modulus)==1,'incorrect residue lift')
        valuation+=1

def solve(engine,data):
    p,k,A=(data[t] for t in ('p','k','A'))
    require(prime(p) and 0<=k<A<=p<=512,'expected prime length <=512 and 0<=k<A<=p')
    word=data['word']
    require(len(word)==p,'wrong number of symbols')
    q,z=residue(p,data.get('q'),data.get('root'))
    x=[pow(z,i,q) for i in range(p)]
    kind=data['field']
    report=dict(p=p,k=k,A=A,field=kind,q=q,root=z,answers=[],calls=[])
    if kind=='split':
        require(all(type(v) is int for v in word),'split values must be integers')
        got,stats=engine.call(x,word,k,A,q)
        report['calls'].append(stats)
        for f in got:
            hits=[i for i in range(p) if evaluate(f,x[i],q)==word[i]%q]
            require(len(hits)>=A,'invalid candidate')
            report['answers'].append(dict(hits=hits,coefficients=f))
        return report
    require(kind=='cyclotomic','field must be split or cyclotomic')
    den=data.get('denominator',1)
    require(type(den) is int and den>0,'denominator must be a positive integer')
    require(all(len(v)<=p and all(type(a) is int for a in v) for v in word),'bad power basis')
    word=[normalize(list(v)+[0]*(p-len(v))) for v in word]
    scaled=[scale(v,p**k) for v in word]
    found=set()
    stack=[list(range(p))]
    while stack:
        idx=stack.pop()
        poly=interpolate(word,idx,k)
        errors=[sub(scaled[i],ceval(poly,i)) for i in idx]
        require(all(not any(v) for v in errors[:k+1]),'interpolation failed')
        if all(not any(v) for v in errors):
            found.add(poly)
            continue
        val,rs=reduce_node(p,errors,q,z)
        xs=[x[i] for i in idx]
        got,stats=engine.call(xs,rs,k,A,q)
        stats['valuation']=val
        report['calls'].append(stats)
        for f in got:
            support=[i for i,t,v in zip(idx,xs,rs) if evaluate(f,t,q)==v]
            require(A<=len(support)<len(idx),'support must shrink')
            stack.append(support)
    for f in sorted(found):
        hits=[i for i,v in enumerate(scaled) if ceval(f,i)==v]
        require(len(hits)>=A,'bad cyclotomic output')
        div=den*p**k
        g=gcd(div,*(c for row in f for c in row))
        report['answers'].append(dict(hits=hits,denominator=div//g,
            coefficients=[[c//g for c in a[:-1]] for a in f]))
    return report

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--solver',default=str(Path(__file__).resolve().with_name('cycle')))
    args=parser.parse_args()
    with Engine(args.solver) as eng:
        for line in sys.stdin:
            if line.strip():
                print(json.dumps(solve(eng,json.loads(line)),separators=(',',':')),flush=True)
