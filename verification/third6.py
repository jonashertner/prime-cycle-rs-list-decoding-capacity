"""Uniform degree-nine certificate. The three forms have no common endpoint loss."""
from math import prod,factorial,gcd
from witness6 import symbolic,read,val
from patch6 import resultant
from pathlib import Path
from math import comb
import json


def endpoint(w,rows):
    F=[0]*max(len(b) for I,b in rows)
    for I,b in rows:
        k=factorial(w)//prod(map(factorial,I))
        for i,x in enumerate(b):
            F[i]+=k*x
    while F and not F[-1]:
        F.pop()
    g=gcd(*F)
    D=[x//g for x in F]
    assert max(max(I) for I,b in rows)==11
    symbolic(9,w,3,g,D,rows)
    return D


def run():
    with open('alt9_31.json') as f:
        forms=[read(9,29),read(9,31),json.load(f)]
    a,b,c=[endpoint(w,t) for w,t in zip((29,31,31),forms)]
    assert list(map(len,(a,b,c)))==[23,33,33]
    m,n=resultant(a,b),resultant(a,c)
    assert m and n
    code=Path('Result6.lean').read_text().splitlines()
    for name,value in [('D1',m),('D2',n)]:
        assert f'def {name} : Nat := {value}' in code
    g=gcd(m,n)
    assert g==2**597*3**728*5**326*7**258*11**25*13**2
    h=g
    factors=[]
    for i in range(2,32):
        e=0
        while h%i==0:
            h//=i
            e+=1
        if e:
            factors.append((i,e))
    assert h==1
    print('Sylvester determinant bits',m.bit_length(),n.bit_length(),'gcd factors',factors)
    # Check that the certified lower bound on contact can be sharp.
    for t in forms:
        r=37
        row=0
        end=0
        for I,f in t:
            end+=val(f,r*r)*pow(prod(map(factorial,I)),-1,101)
            k=I.count(1)
            if k>=3:
                row+=val(f,r*r)*comb(k,3)*prod(comb(r,i) for i in I[3:])
        print('p=101 r=37 endpoint',end%101,'third-order coefficient',row%101)
        assert end%101 and row%101
    # Recompute the unscaled endpoints at every small prime.
    checks=0
    for p in (13,17,19,23,29,31):
        V=[]
        for rows in forms:
            t=[0]*max(len(b) for I,b in rows)
            for I,b in rows:
                s=pow(prod(map(factorial,I)),-1,p)
                for i,y in enumerate(b):
                    t[i]=(t[i]+s*y)%p
            V.append(t)
        losses=[r for r in range(p) if all(val(t,r*r)%p==0 for t in V)]
        assert losses==([6,7] if p==13 else [])
        checks+=p-len(losses)
    print('small field successes',checks,'exception for these forms only',13,[6,7])


if __name__=='__main__':
    run()
