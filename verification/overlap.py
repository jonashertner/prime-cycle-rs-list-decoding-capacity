"""Exact padé and triple-overlap certificates. No external dependencies."""
from math import isqrt
from collections import Counter
from csv import writer
from io import StringIO

def prime(a):
    return a>=2 and all(a%i for i in range(2,isqrt(a)+1))

def primes():
    return [p for p in range(7,308) if prime(p)]

def rank(A,p):
    pivots={}
    for v in A:
        for i,x in enumerate(v):
            if x==0: continue
            if i not in pivots:
                inv=pow(x,-1,p)
                pivots[i]=[y*inv%p for y in v[i:]]
                break
            v[i:]=[(y-x*z)%p for y,z in zip(v[i:],pivots[i])]
    return len(pivots)

def fails_pade(p,r,h,j):
    """True means the necessary Padé condition is impossible."""
    assert 1<=r and 0<=h and 0<=j<=p-1+r
    # y^r A = log(1+y)^r B mod y^j
    if j<2*h+2*r+2: return False
    m=j-r
    log=[(-1)**i*pow(i+1,-1,p)%p for i in range(m)]
    v=log
    for _ in range(1,r):
        v=[sum(v[i]*log[k-i] for i in range(k+1))%p for k in range(m)]
    rows=[[v[k-i] if i<=k else 0 for i in range(h+r+1)] for k in range(h+1,m)]
    return rank(rows,p)==h+r+1

def finite(p):
    ell=p+1
    while not prime(ell):
        ell+=p
    z=next(x for a in range(2,ell) if (x:=pow(a,(ell-1)//p,ell))!=1)
    assert pow(z,p,ell)==1
    return ell,z

def labels(p):
    # Two families, both unramified in the exponent variable at infinity.
    if p%3==1:
        d=(p-1)//3
        return d,{i:pow(i*pow(i-1,-1,p),d,p) for i in range(2,p)}
    v=next(i for i in range(2,p) if pow(i,(p-1)//2,p)==p-1)
    d=(p+1)//3
    def color(i):
        a,b=1,0
        for _ in range(d):
            a,b=(i*a-v*b)%p,(i*b-a)%p
        # (a+b theta)/(a-b theta), where theta^2=v.
        w=pow((a*a-v*b*b)%p,-1,p)
        return ((a*a+v*b*b)*w%p,2*a*b*w%p)
    return d,{i:color(i) for i in range(p)}

def dim(p,st,col,d):
    colors=[c for c,_ in Counter(col.values()).most_common()]
    assert len(colors)==3
    sets=[[st[i] for i in col if col[i]==c] for c in colors]
    a,b,c=sets
    h=max(0,d+1-len(a))
    j=max(0,d+1-len(b))
    def block(x,S,h):
        t=1
        for y in S: t=t*(x-y)%p
        out=[]
        for _ in range(h):
            out.append(t)
            t=t*x%p
        return out
    rows=[block(x,a,h)+block(x,b,j) for x in c]
    return h+j-rank(rows,p)

def controls():
    # False strengthening of the general-r Pade bound.
    p=23
    v=[1]
    for _ in range(4):
        a=[(-1)**i*pow(i+1,-1,p)%p for i in range(16)]
        v=[sum(v[i]*a[k-i] for i in range(min(len(v),k+1)))%p for k in range(16)]
    b=[4,16,12,3,12,7,19,21,1]
    assert [sum(v[k-i]*b[i] for i in range(min(len(b),k+1)))%p for k in range(16)]==[4,8,22,18,12]+[0]*11
    p=307
    ell,z=finite(p)
    assert (ell,z)==(1229,16)
    d,col=labels(p)
    active={i:c for c in sorted(set(col.values())) for i in [j for j in col if col[j]==c][:91]}
    assert d==102 and sorted(Counter(active.values()).values())==[91]*3
    assert dim(p,range(p),active,d)==1
    exps=[pow(z,i,ell) for i in range(p)]
    assert dim(ell,exps,active,135)==0 and dim(ell,exps,active,136)==1
    assert len(active)==273 and p-len(active)==34
    assert 72*34>7*p and 216**2<152*p and 152-34==118
    assert 34+2*91==216
    print('Balanced partial example',p,'n=273 s=34 A=216 k=152 Dmin=136 split',ell,z)

def split_counterexample():
    p=53
    ell,z=finite(p)
    assert (ell,z)==(107,4)
    d,col=labels(p)
    assert d==18 and pow(2,26,p)==p-1
    col.pop(5)
    col.pop(48)
    assert sorted(Counter(col.values()).values())==[17,17,17]
    X=[pow(z,i,ell) for i in range(p)]
    assert dim(ell,X,col,22)==0 and dim(ell,X,col,23)==1
    assert dim(p,range(p),col,18)==1
    a=[88,60,38,11,91,12,46,7,54,56,63,31,76,44,51,53,100,61,95,16,96,69,47,19]
    b=[89,20,106,10,89,93,37,19,67,22,90,38,7,27,73,13,12,98,81,105,106,68,67,1]
    colors=sorted(set(col.values()))
    assert colors==[(1,0),(26,24),(26,29)]
    hits=[0,0,0]
    for i,x in enumerate(X):
        u,v=(sum(t*pow(x,j,ell) for j,t in enumerate(co))%ell for co in (a,b))
        w=(x-X[5])*(x-X[48])%ell
        if w:
            c=colors.index(col[i])
            assert [j for j,k in enumerate((u,v,(u-v)%ell)) if k==0]==[c]
        ys=[0,u*w%ell,v*w%ell]
        majority=next(y for y in ys if ys.count(y)>1)
        hits=[n+int(y==majority) for n,y in zip(hits,ys)]
    assert hits==[36]*3 and 36**2<25*p
    print('Split counterexample p=53 ell=107 degree 25 actual hits',hits)

def all_overlap(p,k,A):
    # ranks of the reversed-column matrix for all feasible r,H
    g=3*A-p-2*k
    M=p+k-2*A
    D=2*p-3*A+k
    if g<2 or M<0:
        return 0,0
    n=g+M+D
    assert n<=p-1 and g==D-3*M
    log=[(-1)**i*pow(i+1,-1,p)%p for i in range(n)]
    inv=[1]
    for i in range(1,n):
        inv.append(-sum(log[i-j]*inv[j] for j in range(i))%p)
    val=[1]+[0]*(n-1)
    tested=bad=0
    for r in range(1,D+1):
        val=[sum(val[j]*inv[i-j] for j in range(i+1))%p for i in range(n)]
        z=min(M,D-r)
        rows=g+z-1
        pivots={}
        for h in range(z+1):
            v=val[r+1+h:r+1+h+rows]
            assert len(v)==rows
            for i,x in enumerate(v):
                if not x: continue
                if i not in pivots:
                    t=pow(x,-1,p)
                    pivots[i]=[v0*t%p for v0 in v[i:]]
                    break
                v[i:]=[(a-x*b)%p for a,b in zip(v[i:],pivots[i])]
            full=sum(i<g+h-1 for i in pivots)==h+1
            if p<=47 or (p==307 and r in (1,4,D) and h in (0,z)):
                j=g+2*h+r
                assert full==fails_pade(p,r,h,j+r)
            tested+=1
            bad+=int(not full)
    assert tested==(M+1)*D-M*(M+1)//2
    return tested,bad

def run():
    hist=[0]*5
    witnesses=[None]*5
    for p in primes():
        for r in range(1,9):
            for h in range(8):
                for i in range(5):
                    j=2*h+2*r+2+i
                    if j>p-1: break
                    if fails_pade(p,r,h,j): break
                    assert r>1 and j<=3*(h+r)
                    hist[i]+=1
                    if witnesses[i] is None: witnesses[i]=(p,r,h,j)
                for j in {3*(h+r)+1,2*h+4 if r==1 else 3*(h+r)+1}:
                    if j<=p-1: assert fails_pade(p,r,h,j)
    controls()
    split_counterexample()
    assert hist==[930,34,12,0,0]
    print('Small-order naive cut counterexamples',hist,witnesses)
    data=StringIO()
    out=writer(data,lineterminator='\n')
    out.writerow(['p','K','A_strict','gap','Hmax','pairs_tested','surviving_pairs','all_overlaps_excluded','ell','zeta','constructed_n','d','Dtest','mod_ell_nullity'])
    count=0
    for p in primes():
        K=p//2
        k=K-1
        A=isqrt(k*p-1)
        g=3*A-p-2*k
        h=p+k-2*A
        assert A*A<k*p<=(A+1)**2
        tested,bad=all_overlap(p,k,A)
        passed=int(tested>0 and not bad)
        assert passed==int(p==37 or p>=43)
        count+=passed
        ell,z=finite(p)
        sites=[pow(z,i,ell) for i in range(p)]
        d,col=labels(p)
        n=len(col)
        assert max(Counter(col.values()).values())==d
        assert dim(p,range(p),col,d)==1
        D=n//2-1 if n%2==0 else (n-3)//2
        kernel=dim(ell,sites,col,D)
        assert kernel==int(p==53) and 2*D+1<n
        out.writerow([p,K,A,g,h,tested,bad,passed,ell,z,n,d,D,kernel])
        # r=2 is realized by reciprocal pairs, char zero and finite.
        pairs={x:i for i in (1,2,3) for x in (i,p-i)}
        assert dim(p,range(p),pairs,2)==dim(ell,sites,pairs,2)==1
        for s in range(k+1):
            n0=max(0,3*A-p-2*s)
            if n0>p-s: continue
            D=k-s
            assert n0-2*D>=g and D-n0//3-(n0%3!=0)<=h
    assert count==51
    print('All-overlap strict threshold rows with every r excluded',count)
    return data.getvalue()

if __name__=='__main__':
    from pathlib import Path
    s=run()
    target=Path(__file__).with_name('overlap.csv')
    assert target.read_bytes()==s.encode('ascii')
    print('OVERLAP_OK')
