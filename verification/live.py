"""Exact replay of split and cyclotomic decoding, optional separate integer timing."""
import argparse
import sys
from time import monotonic_ns
from math import comb
from itertools import combinations, product
from decode import Engine, solve, evaluate, divide, sub, scale, normalize, shift, residue
from cases import pair, split, threshold

def prefixes(n,e,l):
    # Count allowed prefixes before any imbalance.
    row=[1]*n
    for j in range(1,l+1):
        cap=(j-1)*n//e
        acc=0
        nxt=[]
        for i,v in enumerate(row):
            nxt.append(acc)
            if i<=cap:
                acc+=v
        row=nxt
    return n*row[-1]

def run(eng,p,kind,timing):
    is_split=kind=='split'
    word,f=split(p) if is_split else pair(p,kind=='collision')
    start=monotonic_ns()
    res=solve(eng,word)
    ms=(monotonic_ns()-start)//1000000
    results=res['answers']
    if is_split:
        assert [a['coefficients'] for a in results]==[f]
    else:
        assert {tuple(map(tuple,a['coefficients'])) for a in results}==f
        assert all(a['denominator']==1 for a in results)
        if kind=='collision':
            assert res['calls'][0]['valuation']>0
    k=word['k']
    A=word['A']
    e=p-A
    assert A*A<k*p
    assert all(len(a['hits'])==A for a in results)
    assert len(res['calls'])==1
    info=res['calls'][0]
    assert info['pencils']<=prefixes(p,e,2*e+k-p)
    fields=[kind,p,word['q'],k,A,len(results),info['nodes'],info['pencils'],info['ratios'],info['verifications']]
    print(*fields,*([ms] if timing else []),sep=',',flush=True)

def small(eng):
    # Exhaust every received word over F5 at n=5. Compare all degree-1 messages.
    words=0
    x=(2,4,1,3,0)
    msgs={f:tuple(evaluate(f,v,5) for v in x) for f in product(range(5),repeat=2)}
    for w in product(range(5),repeat=5):
        by={f:sum(a==b for a,b in zip(ws,w)) for f,ws in msgs.items()}
        for A in (2,3,4,5):
            got,_=eng.call(x,w,1,A,5)
            assert set(got)=={f for f,t in by.items() if t>=A}
            words+=1
    print("F5 complete tables",words)
    T=0
    for p in (7,11,13,17):
        for i in range(p):
            for j in range(p):
                if i!=j:
                    a=normalize([x**3-2*x+i*j for x in range(p)])
                    t=divide(a,i,j)
                    assert sub(shift(t,i),shift(t,j))==scale(a,p)
                    T+=1
    print("cyclotomic division identities",T)
    # Each of these arbitrary subsets includes positions outside the cycle test.
    checks=0
    for q in (11,107,32749,65537,1000000007,2147483647):
        n=10
        x=[(i**3+5*i+3)%q for i in range(n)]
        if len(set(x))<n:
            x=list(range(n))
        for k in range(5):
            for trial in range(4):
                w=[(pow(i+7,trial+3,q)+i*17+42)%q for i in range(n)]
                if trial==1:
                    for i in range(7):
                        w[i]=evaluate(tuple(range(k+1)),x[i],q)
                # Get every possible polynomial by Lagrange interpolation at k+1 hits.
                expected={}
                for I in combinations(range(n),k+1):
                    f=[0]*(k+1)
                    for i in I:
                        t=[1]
                        for j in I:
                            if i==j:
                                continue
                            t=[(r-x[j]*s)%q for r,s in zip([0]+t,t+[0])]
                        s=w[i]*pow(evaluate(t,x[i],q),-1,q)%q
                        f=[(u+s*v)%q for u,v in zip(f,t)]
                    expected[tuple(f)]=sum(evaluate(f,a,q)==b for a,b in zip(x,w))
                for A in range(k+1,n+1):
                    got,_=eng.call(x,w,k,A,q)
                    assert set(got)=={f for f,t in expected.items() if t>=A}
                    checks+=1
    print("independent subset interpolation checks",checks)
    rotations=0
    for n in range(3,15):
        for e in range(1,n):
            for I in combinations(range(n),e):
                assert any(all(v*e<=n*(j-1) for j,v in enumerate(sorted((i-a)%n for i in I),1)) for a in I)
                rotations+=1
    print('cyclic prefix controls',rotations)
    p,k,A=43,21,28
    assert prefixes(p,p-A,8)==916674<comb(p,8)
    # Boundaries of the fast modular path.
    for q in (2,3,5,11,173,709,32749,32768):
        for a in (0,1,q-1,q,2*q*q-1):
            recip=(1<<32)//q
            v=a-q*((a*recip)>>32)
            assert 0<=v<2*q and v%q==a%q

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('solver')
    parser.add_argument('--bench',action='store_true')
    parser.add_argument('--extended',action='store_true')
    args=parser.parse_args()
    with Engine(args.solver) as eng:
        if not args.bench:
            small(eng)
        print('case,p,q,k,A,answers,nodes,pencils,ratios,verified'+(',elapsed_ms' if args.bench else ''),flush=True)
        for p,kind in [(19,'collision'),(43,'split'),(43,'chirp'),(47,'split'),(53,'chirp')]:
            run(eng,p,kind,args.bench)
        if args.extended:
            for p,kind in [(59,'split'),(61,'chirp')]:
                run(eng,p,kind,args.bench)

if __name__=='__main__':
    main()
