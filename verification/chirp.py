"""Exact interpolation counts, split decoder, single-prime support recursion."""
from itertools import accumulate, combinations, permutations, product
from fractions import Fraction
import decoder as dec

def count(m,r,c,b):
    table=[[0]*(m+c+1) for _ in range(b+1)]
    table[0][0]=1
    for i in range(r+1):
        for d in range(1,b+1):
            prev=table[d-1]
            cur=table[d]
            for j in range(i,m+c+1):
                cur[j]+=prev[j-i]
    R=C=B=0
    for d in range(b+1):
        v=list(accumulate(table[d]))
        t=min(c,r*d)
        C+=v[t]
        B+=d*v[t]
        for l in range(d-t,m):
            out=v[m-l-1]
            inp=v[t]-(v[d-l-1] if d>l else 0)
            R+=min(inp,out)
    return C,B,R,Fraction(2*R+B,2*C*m)

def cyclo(u):
    return tuple(x-u[-1] for x in u[:-1])+(0,)

def shift(u,j):
    return cyclo([u[(i-j)%len(u)] for i in range(len(u))])

def conj(u):
    return cyclo([u[-i] for i in range(len(u))])

def minor(w,I,k):
    p=len(w)
    res=[0]*p
    for s in permutations(range(k+2)):
        coeff=(-1)**sum(i>j for i,j in combinations(s,2))
        off=sum(a*I[s[a]] for a in range(k+1))
        for i,c in enumerate(w[I[s[-1]]]):
            res[(i+off)%p]+=coeff*c
    return cyclo(res)

def support_test(v):
    return not any(v)

def split_residual(w,sites,k,ell,z):
    # Signed residuals of the interpolant on the first k+1 sites.
    vectors=[minor(w,sites[:k+1]+(j,),k) for j in sites]
    if all(support_test(v) for v in vectors):
        return None
    power=ell
    val=0
    p=len(w)
    while True:
        rs=[sum(c*pow(z,j,power) for j,c in enumerate(v))%power for v in vectors]
        if any(rs):
            assert all(a%(power//ell)==0 for a in rs)
            return val,[a//(power//ell) for a in rs]
        assert (pow(z,p,power)-1)%power==0
        err=(pow(z,p,power*ell)-1)//power
        z+=(-err*pow(p*pow(z,p-1,ell),-1,ell)%ell)*power
        power*=ell
        val+=1

def solve_chirp(dec):
    p=13
    ell=53
    k=2
    A=5
    xs=dec.cycle(p,ell)
    # Each value is (1+zeta) times a palindromic polynomial value.
    f=[(3,7,3),(3+2*ell,7+3*ell,3+2*ell)]
    def encode(a,i):
        v=[0]*p
        for j,c in enumerate(a):
            for j0 in [0,1]:
                v[(i*j+j0)%p]+=c
        return cyclo(v)
    w=[encode(f[int(i>=6)] if i<12 else (5,2,5),i) for i in range(p)]
    assert all(shift(conj(y),k*i)==shift(y,-1) for i,y in enumerate(w))
    assert A*A<k*p and A>k
    ans=set()
    def tree(sites):
        res=split_residual(w,sites,k,ell,xs[1])
        if res is None:
            ans.add(sites)
            return
        val,rs=res
        sub=[xs[j] for j in sites]
        got,stats=dec.decode(sub,rs,ell,k,A,4,2,10)
        def hits(g):
            return tuple(j for j,t,v in zip(sites,sub,rs) if dec.at(g,t,ell)==v)
        assert got=={g for g in product(range(ell),repeat=k+1) if len(hits(g))>=A}
        print("single-prime",sites,"valuation",val,"matrix",stats,"lifts",len(got))
        for g in sorted(got):
            h=hits(g)
            assert len(h)<len(sites)
            if len(got)>1:
                assert len(h)<=len(sites)-A+k
            tree(h)
    tree(tuple(range(p)))
    assert ans=={tuple(range(6)),tuple(range(6,12))}
    for a in f:
        assert tuple(i for i,y in enumerate(w) if encode(a,i)==y) in ans
    print("chirp-real exact hits",*sorted(ans))

def solve_split(dec):
    p=17
    ell=103
    k=3
    A=7
    assert A*A<k*p
    xs=dec.cycle(p,ell)
    fs=[(2,9,3,1),(7,6,4,5)]
    w=[dec.at(fs[int(i>=8)],x,ell) for i,x in enumerate(xs)]
    got,stats=dec.decode(xs,w,ell,k,A,5,2,12)
    # Exhaust all 4-hit interpolation sets for an independent check.
    exact=set()
    for subset in combinations(range(p),k+1):
        mat=[[pow(xs[i],j,ell) for j in range(k+1)]+[w[i]] for i in subset]
        piv=dec.eliminate(mat,ell)
        row=[0]*(k+1)
        for i in range(k,-1,-1):
            row[i]=(piv[i][-1]-sum(a*b for a,b in zip(piv[i],row)))%ell
        if sum(dec.at(row,x,ell)==v for x,v in zip(xs,w))>=A:
            exact.add(tuple(row))
    assert got==exact and set(fs)<=got
    print("split prime 17 103 matrix",stats,"answers",*sorted(got))

def main():
    assert count(9,1,2,12)[:3]==(36,233,113)
    solve_chirp(dec)
    solve_split(dec)
    for m in range(1,7):
        for c in range(1,6):
            for b in range(1,6):
                assert count(m,1,c,b)[:3]==dec.counts(m,c,b)
    for params,rate in [((22,2,7,30),Fraction(111,160)),
                        ((23,3,10,31),Fraction(69,100)),
                        ((31,4,16,42),Fraction(137,200)),
                        ((128,8,151,167),Fraction(2,3)),
                        ((80,20,165,103),Fraction(53,80)),
                        ((240,32,800,300),Fraction(13,20))]:
        a=count(*params)
        print("interpolation",params,*a)
        assert a[-1] < rate

if __name__=='__main__':
    main()
