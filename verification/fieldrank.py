"""Simultaneous finite-field lower bounds for cubic Hankel rank."""
from math import gcd,isqrt
from character import rank_prime

def digits(p):
    a=[pow(i,2*((p-1)//3),p) for i in range(1,p)]
    w=next(x for x in a if x!=1)
    log={1:0,w:1,w*w%p:2}
    return [log[t] for t in a]

def minors(d):
    # Fraction-free elimination over Eisenstein integers.
    m=len(d)//2
    t=[(1,0),(0,1),(-1,-1)]
    rows=[[t[y] for y in d[i:i+m]] for i in range(m)]
    u,v=1,0
    for j in range(m):
        k=next((k for k in range(j,m) if rows[k][j]!=(0,0)),None)
        if k is None:
            break
        rows[j],rows[k]=rows[k],rows[j]
        p=rows[j]
        a,b=p[j]
        norm=a*a+b*b-a*b
        yield j+1,norm
        den=u*u+v*v-u*v
        av=u-v
        for y in rows[j+1:]:
            c,e=y[j]
            for i in range(j+1,m):
                x,h=y[i]
                l,k=p[i]
                s=a*x-b*h-c*l+e*k
                z=(a-b)*h+b*x-(c-e)*k-e*l
                x,ra=divmod(s*av+z*v,den)
                h,rb=divmod(z*u-s*v,den)
                assert not ra and not rb
                y[i]=(x,h)
        u,v=a,b

def strip(d,p):
    if not d: return 0
    for v in [3,p]:
        while d%v==0:
            d//=v
    return d

def census():
    for p in range(7,308,6):
        if any(p%i==0 for i in range(2,isqrt(p)+1)):
            continue
        m=(p-1)//2
        r=11*p//27+1
        g=h=0
        for j,N in minors(digits(p)):
            if j>=r:
                g=gcd(g,N)
            if j>=r+1:
                h=gcd(h,N)
            if strip(h,p)==1:
                break
        yield p,m,r,strip(g,p),strip(h,p)

def moddet(rows,q):
    M=len(rows)
    d=1
    for i in range(M):
        for j in range(i,M):
            if rows[j][i]: break
        else:return 0
        if i!=j:
            rows[i],rows[j]=rows[j],rows[i]
            d=-d
        d=d*rows[i][i]%q
        rec=pow(rows[i][i],-1,q)
        for j in range(i+1,M):
            if rows[j][i]:
                t=rows[j][i]*rec%q
                rows[j][i:]=[(x-t*y)%q for x,y in zip(rows[j][i:],rows[i][i:])]
    return d%q

def det(rows):
    M=len(rows)
    s=1
    den=1
    for i in range(M):
        for j in range(i,M):
            if rows[j][i]:break
        else:return 0
        if j!=i:
            rows[j],rows[i]=rows[i],rows[j]
            s=-s
        for j in range(i+1,M):
            a=rows[j][i]
            for k in range(i+1,M):
                x=rows[j][k]*rows[i][i]-a*rows[i][k]
                rows[j][k],r=divmod(x,den)
                assert not r
        den=rows[i][i]
    return s*den

def moduli(p,m):
    k=10**8//p
    bound=4*m**(m//2)
    product=1
    while product<=bound:
        k+=1
        q=k*p+1
        if not any(q%i==0 for i in range(2,isqrt(q)+1)):
            root=next(pow(i,k,q) for i in range(2,q) if pow(i,k,q)!=1)
            assert root!=1 and pow(root,p,q)==1
            yield q,root
            product*=q

def mindata(p,S):
    m=len(S)
    r=m//2
    colors=[0]+digits(p)
    basis=[(1,0),(0,1),(1,-1)]
    out=[0]*(p-1)
    prod=1
    for q,root in moduli(p,m):
        powers=[pow(root,i,q) for i in range(p)]
        def specialize(t):
            res=[]
            for x in S:
                a,b=basis[colors[x]]
                row=[powers[t*x*j%p] for j in range(r)]
                res.append([a*h for h in row]+[b*h%q for h in row])
            return moddet(res,q)
        vals=[specialize(j) for j in range(1,p)]
        for i in range(p-1):
            a=sum(v*(powers[-i*j%p]-powers[j]) for j,v in enumerate(vals,1))*pow(p,-1,q)%q
            out[i]+=prod*((a-out[i])*pow(prod,-1,q)%q)
        prod*=q
    v=[t-prod if 2*t>prod else t for t in out]+[0]
    assert max(map(abs,v))<=2*m**r
    norm=abs(det([[v[(i-j)%p]-v[p-1-j] for i in range(p-1)] for j in range(p-1)]))
    return v,norm

def mul(a,b):
    c=0
    while b:
        if b&1:c^=a
        a=(a<<1)^(37 if a&16 else 0)
        b>>=1
    return c

def pw(x,k):
    y=1
    for _ in range(k):y=mul(x,y)
    return y

def solve(rows):
    basis={}
    for row in rows:
        row=row[:]
        for j,a in enumerate(row):
            if not a:continue
            if j not in basis:
                basis[j]=[mul(x,pw(a,30)) for x in row]
                break
            row[:]=[x^mul(y,a) for x,y in zip(row,basis[j],strict=True)]
    ans=[]
    for j in range(len(rows[0])):
        if j not in basis:
            v=[int(i==j) for i in range(len(rows[0]))]
            for k in sorted(basis,reverse=True):
                for l in range(k+1,len(v)):v[k]^=mul(basis[k][l],v[l])
            for row in rows:
                h=0
                for x,y in zip(row,v,strict=True):h^=mul(x,y)
                assert not h
            ans.append(v)
    return ans

def rank31(t,r):
    C=[0]+digits(31)
    B=[(1,0),(0,1),(1,1)]
    rows=[[mul(b,pw(2,t*x*j%31)) for b in B[C[x]] for j in range(r)] for x in range(31)]
    return solve(rows)

def short():
    for p,v,h in ((7,6,1),(13,36,1),(19,64,1),(31,180,1<<20)):
        M=2*(11*p//27+1)
        g=gcd(*(mindata(p,list(range(t,t+M)))[1] for t in (0,1)))
        assert g==p**v*h
        print('cyclotomic',p,'valuation',v,'cofactor',h)
    assert sorted(pw(2,t) for t in range(31))==list(range(1,32))
    assert pw(2,31)==1
    witness=[1,0,1,0,1,1,0,1,1,0,1,0,1]+[1,1,0,0,0,0,1,0,0,0,0,1,1]
    bad=[]
    for t in range(1,31):
        v=rank31(t,13)
        if v:
            bad.append(t)
            assert v==[witness] and not rank31(t,12)
            for x in range(31):
                u=h=0
                for j in range(13):
                    a=pw(2,t*x*j%31)
                    if witness[j]:u^=a
                    if witness[13+j]:h^=a
                assert u or h
    assert bad==[5,9,10,11,13,18,20,21,22,26]
    assert 27*12<11*31
    print('char2 p=31 D=12 exponents',*bad)

def main():
    short()
    print('p m threshold stripped_minor_gcd log_rank_mod3')
    count=0
    for p,m,r,g,h in census():
        l=rank_prime(digits(p),3,m)
        if p>31:
            assert h==1 and l>=r+1
        print(p,m,r,h,l)
        count+=1
    assert count==29
    assert (52*48*27-11*125*49)*10**28>125*49*27
    print('p>=10^28 ell>=p^49 strict transfer verified')

if __name__=='__main__':
    main()
