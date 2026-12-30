"""Emit closed arithmetic certificates for both endpoint selection tests."""
from contact7 import CASES,CERT,W,add,trim,mul,endpoints,horner,gcd

def egcd(a,b,p):
    def red(u):return trim([z%p for z in u])
    u,v,U,V=[1],[],[],[1]
    a,b=red(a),red(b)
    while b:
        while len(a)>=len(b):
            c=[0]*(len(a)-len(b))+[-a[-1]*pow(b[-1],-1,p)%p]
            a=red(add(a,mul(c,b)))
            u=red(add(u,mul(c,U)))
            v=red(add(v,mul(c,V)))
        a,b,u,v,U,V=b,a,U,V,u,v
    def norm(t):return red(mul(t,[pow(a[-1],-1,p)]))
    return norm(a),norm(u),norm(v)

def expr(t):
    return '('+' + '.join(t or ['0'])+')'

def relation(products,answer,p=0):
    # Products of signed integer polynomials, indexed coefficient by coefficient.
    d=max([len(answer)]+[len(a)+len(b)-1 for a,b in products])
    plus=[[] for _ in range(d)]
    minus=[[] for _ in range(d)]
    for a,b in [*products,([-1],answer)]:
        for i,x in enumerate(a):
            for j,y in enumerate(b):
                if x*y:
                    (plus if x*y>0 else minus)[i+j].append(f'{abs(x)} * {abs(y)}')
    return [(expr(x),expr(y),p) for x,y in zip(plus,minus)]

def report(name,rows):
    def side(i):
        return '[\n  '+',\n  '.join(r[i]+(' % '+str(r[2]) if r[2] else '') for r in rows)+']'
    print(f'theorem {name} :\n  ({side(0)} : List Nat) = {side(1)} := by rfl')
    print('#print axioms',name)
    print()

def main():
    print('import Std\nset_option maxHeartbeats 0\nset_option maxRecDepth 65536\nnamespace Endpoint7\n')
    E={w:endpoints(w) for w in W}
    for mode,(a,b,f,g,k,P) in enumerate(CERT):
        rows=relation([(a,f),(b,g)],[k])
        factors=[]
        t=k
        for l in P:
            while t%l==0:
                t//=l
                factors.append(str(l))
        assert t==1
        rows.append((' * '.join(factors),str(k),0))
        for w,h in [(14,a),(16,b)]:
            H=trim(E[w][mode])
            z=gcd(*H)
            scale=[0,0,0,-z,z] if mode else [z]
            rows.extend(relation([(scale,h)],H))
        report('bezout'+str(mode),rows)
        for typ,p,r in CASES:
            if mode!=typ: continue
            d,u,v=egcd(a,b,p)
            assert d==[p-r,1]
            rows=relation([(a,u),(b,v)],d,p)
            for H in (a,b,E[26][mode]):
                # Evaluate the unmodified integer coefficients at the given r.
                tails=[]
                for sign in (1,-1):
                    terms=[f'{sign*z} * Nat.pow {r} {i}' for i,z in enumerate(H) if sign*z>0]
                    tails.append(expr(terms))
                value=horner(H,r)%p
                rows.append((tails[0],tails[1]+' + '+str(value),p))
            report('root'+str(p),[(x,'('+y+')',z) for x,y,z in rows])
    print('end Endpoint7')
if __name__=='__main__':main()
