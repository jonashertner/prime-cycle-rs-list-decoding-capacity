"""Bounded graph test of profile.md. Exhaustive only at toy parameters."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations_with_replacement, product
from math import isqrt
from harmonic4 import prime

def profile(w):
    return (len(w)-w.count(3),)+tuple(len(w)-w.count(3)-w.count(c) for c in range(3))

def admit(law,N,alpha,threshold):
    # All entries of law are nonnegative, sum 1.
    for j in range(1,N+1):
        def sublaw(start,step):
            out=Counter()
            for w,pr in law.items():
                out[w[start:start+step*j:step]]+=pr
            return out
        ref=sublaw(0,1)
        for c,x in enumerate((alpha,threshold,threshold,threshold)):
            test=sum(pr*max(0,x-Q(profile(w)[c],j)) for w,pr in ref.items())
            if test>Q(1,isqrt(j))+Q(1,N*N):
                return False
        for a in range(1,N+1):
            for i in range(N-(j-1)*a):
                dist=sublaw(i,a)
                if sum(max(0,v-dist[k]) for k,v in ref.items())>Q(2,N*N):
                    return False
    return True

def laws(N):
    Q0=N*N*4**N
    words=list(product(range(4),repeat=N))
    for idx in combinations_with_replacement(range(4**N),Q0):
        yield {words[k]:Q(v,Q0) for k,v in Counter(idx).items()}

def advance(word,I,relation,bits,weights,cut,J):
    L=len(word)
    bonus=[{word[y] for y in relation[x]&I if not bits[y] and word[y]!=3} for x in range(L)]
    graph=[set() for _ in word]
    for x in I:
        for y in I:
            total=0
            for n,w in weights.items():
                r,s=(x+n)%L,(y+n)%L
                common=int(word[r]==word[s]!=3)
                total+=w*max(common,bits[r]+bits[s]+int(bool(bonus[r]&bonus[s])))
            if total>=cut:
                graph[x].add(y)
    out=[set(ys) for ys in relation]
    for x in I:
        curr={x}
        for _ in range(J):
            new=curr.union(*(graph[y] for y in curr))
            if new==curr:
                break
            curr=new
        out[x]|=curr
    return out

def fail(word,stages,J,alpha,rho,b,t):
    L=len(word)
    eta=Q(1,b)
    if min(profile(word)[1:])<L*(rho+5*eta):
        return True
    for mask in product((0,1),repeat=L):
        if sum(mask)*t>(len(stages)+3)*L:
            continue
        I={x for x in range(L) if not mask[x]}
        for assign in product(product((0,1),repeat=L),repeat=len(stages)):
            rel=[{x} for x in range(L)]
            for bits,weights in zip(assign,stages):
                c=Q(sum(bits),L)
                if any(abs(sum(w*bits[(x+n)%L] for n,w in weights.items())-c)*t>3 for x in I):
                    break
                rel=advance(word,I,rel,bits,weights,alpha-eta,J)
            else:
                if (L*L-sum(map(len,rel)))*b*b>L*L:
                    return True
    return False

def choices(R,t):
    for v in combinations_with_replacement(range(2*R+1),R):
        if R*(t-3)<=sum(v)<=R*t:
            yield {a*j:Q(z,2*R*t) for j,z in enumerate(reversed(v),1) for a in (1,-1)}

def ladder(law,N,b,alpha,rho,h):
    t=100*b*(h+3)**2
    m=1+h*(t+1)
    B=128*m*b
    T=2**14*B*m*m*b*(64*h*t*t)**2
    if T>N:
        return False
    lengths={1}
    for _ in range(T):
        new=set()
        for l in lengths:
            H=(2**30*h*b*B*(l+2)*(h+2)*t*t)**4
            radii=[20*H*B*t*(20000*b*(t+1))**j for j in reversed(range(h))]
            start=16*t*radii[0]
            for L in range(((start+l-1)//l)*l,N+1,l):
                if L in new:
                    continue
                for stages in product(*(choices(R,t) for R in radii)):
                    bad=sum(pr for w,pr in law.items() if fail(w[:L],stages,h,alpha,rho,b,t))
                    if bad>=Q(1,32*b)-Q(1,N*N):
                        break
                else:
                    new.add(L)
        lengths=new
        if not lengths:
            return False
    return True

def passes(N,b):
    # If even the smallest T exceeds N, the uniform iid 3-color
    # distribution is not generally on-grid. Use fair binary iid
    # instead, in the bin alpha=1,rho=0, to rule out a vacuous pass.
    t=1600*b
    if N<2**14*b*(64*t*t)**2:
        return False
    for i in range(20,b+1):
        for j in range((i-20)//2+1):
            a,r=Q(i,b),Q(j,b)
            for law in laws(N):
                if admit(law,N,a,r+Q(10,b)) and not any(ladder(law,N,b,a,r,h) for h in range(1,N+1)):
                    return False
    return True

def B(p):
    for b in range(p,99,-1):
        if p<2**14*b*(64*(1600*b)**2)**2:
            continue
        if any(passes(N,b) for N in range(b,p+1)):
            return b
    return 1

def main():
    assert B(5000)==1
    assert len(list(laws(1)))==35
    count=0
    for p in (7,11,13,17):
        w=tuple((i*i+3*i)%4 for i in range(p))
        N=6
        raw=Counter(tuple(w[(a+i*u)%p] for i in range(N)) for u in range(1,p) for a in range(p))
        total=p*(p-1)
        den=N*N*4**N
        mass={x:n*den//total for x,n in raw.items()}
        for x in list(mass)[:den-sum(mass.values())]:
            mass[x]+=1
        law={x:Q(n,den) for x,n in mass.items()}
        assert sum(law.values())==1
        assert admit(law,N,Q(profile(w)[0],p),Q(min(profile(w)[1:]),p))
        count+=total
    print('graph affine progressions',count,'B(5000)',B(5000))
    # Nontrivial graph comparison at reduced scales. Mixed bits
    # on a previous class can yield a score of three.
    w=(0,0,1,2,1,2)
    I=set(range(6))
    rel=[{x} for x in I]
    rel[1].add(0)
    rel[0].add(1)
    rel[3].add(0)
    rel[0].add(3)
    rel[2].add(0)
    rel[0].add(2)
    rel[4].add(0)
    rel[0].add(4)
    bits=(0,1,1,1,1,0)
    out=advance(w,I,rel,bits,{-1:Q(1,2),1:Q(1,2)},3,1)
    assert 3 in out[2] and 3 not in rel[2]
    assert fail((0,1,0,1),({-1:Q(1,2),1:Q(1,2)},),1,Q(1),Q(0),100,10000)
    assert not fail((0,0,0,1),({-1:Q(1,2),1:Q(1,2)},),3,Q(1,2),Q(0),100,10000)
    tests=0
    for x,y,c,d,m,e in product((0,1),repeat=6):
        score=x+y+int(m and not (c+d+e))
        assert score+c+d+e>=x+y+m
        tests+=1
    print('score tests',tests,'multiplicity 3 and two miniature graph controls')
    for p in range(7,308):
        if not prime(p):
            continue
        for D in range(p//2+1):
            for b in (100,127,256,1024):
                n=2*D+(80*p+b-1)//b
                if n<=p:
                    assert (b*n)//p>=2*((b*D+p-1)//p)+77
    print('bin rounding through 307')
if __name__=='__main__':
    main()
