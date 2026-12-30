"""Three exact fits. Two coincide at the first residue level."""
from decode import Engine,solve,normalize,sub,scale,shift,ceval,residue,evaluate
from cases import threshold
import sys

def triple():
    p=43
    k=(p-1)//2
    A=threshold(p)
    q,z=residue(p)
    v=(0,)*p
    H=[normalize([1,1]+[0]*(p-2))]
    for s in range(-10,11):
        H=[sub(a,shift(b,s)) for a,b in zip([v]+H,H+[v])]
    w=[]
    factors=[0]*7+[1]*7+[q]*7+[2]
    for i in range(p):
        a=ceval(H,i)
        w.append(scale(a,factors[i-11] if 11<=i<=32 else 0))
        assert shift(normalize([w[-1][-j] for j in range(p)]),k*i)==scale(shift(w[-1],-1),-1)
    assert all(sum(row==scale(ceval(H,i),b) for i,row in enumerate(w))==A for b in (0,1,q))
    return dict(field='cyclotomic',p=p,k=k,A=A,q=q,root=z,word=w),H

if __name__=='__main__':
    word,H=triple()
    with Engine(sys.argv[1]) as eng:
        res=solve(eng,word)
        print([(i['n'],i['valuation'],i['count']) for i in res['calls']], [len(a['hits']) for a in res['answers']])
        p,q,z=word['p'],word['q'],word['root']
        assert [(x['n'],x['valuation'],x['count']) for x in res['calls']]==[(43,0,2),(35,1,2)]
        assert all(a['denominator']==1 and len(a['hits'])==28 for a in res['answers'])
        assert {tuple(map(tuple,a['coefficients'])) for a in res['answers']}=={
            tuple(scale(v[:-1],c) for v in H) for c in (0,1,q)}
        h=tuple(evaluate(v,z,q) for v in H)
        w=[evaluate(v,z,q) for v in word['word']]
        for i in range(25,32):
            w[i]=3*evaluate(h,pow(z,i,q),q)%q
        split=solve(eng,dict(word,field='split',word=w))
        assert {a['coefficients'] for a in split['answers']}=={tuple(c*i%q for i in h) for c in (0,1,3)}
        assert all(len(a['hits'])==28 for a in split['answers'])
        print("split p=43",q,"hits",*[len(a['hits']) for a in split['answers']])
