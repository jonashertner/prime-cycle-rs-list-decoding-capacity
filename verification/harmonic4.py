"""Strip margins and quadratic phase falsification. Standard library only."""
from fractions import Fraction as Q
from math import isqrt
from itertools import count, product

def prime(x):
    return x>1 and all(x%j for j in range(2,isqrt(x)+1))

def full_rank(a,p):
    if not a:
        return False
    if len(a)<len(a[0]):
        return False
    for j in range(len(a[0])):
        piv=next((r for r in range(j,len(a)) if a[r][j]),None)
        if piv is None:
            return False
        a[piv],a[j]=a[j],a[piv]
        inv=pow(a[j][j],-1,p)
        for i in range(j+1,len(a)):
            h=-a[i][j]*inv%p
            if h:
                a[i]=[(x+h*y)%p for x,y in zip(a[i],a[j])]
    return True

def phase_test(p,variant):
    colors=[[],[],[]]
    for i in range(p):
        if variant==0:
            c=3*(i*i%p)//p
        elif variant==1:
            c=((4*(i*i%p)//p)+(4*((7*i*i+i)%p)//p))%4
        else:
            c=(5*((3*i*i+2*i+1)%p)//p)%4
        if c<3:
            colors[c].append(i)
    colors.sort(key=len,reverse=True)
    n=sum(map(len,colors))
    upper=min(n//2,n-len(colors[0]))
    if upper<2:
        return upper,upper
    def test(d,ell):
        z=next(r for r in range(2,ell) if pow(r,p,ell)==1)
        sets=[[pow(z,i,ell) for i in a] for a in colors]
        def vec(x,roots):
            t=1
            for r in roots:
                t=t*(x-r)%ell
            return [t*pow(x,j,ell)%ell for j in range(d+1-len(roots))]
        if all(d<len(x) for x in sets[:2]):
            return True
        return full_rank([vec(x,sets[0])+vec(x,sets[1]) for x in sets[2]],ell)
    ells=[]
    for i in count(1):
        if prime(i*p+1):
            ells.append(i*p+1)
        if len(ells)==3:
            break
    for d in range(upper-1,-1,-1):
        if any(test(d,ell) for ell in ells):
            return upper,d+1
    raise AssertionError(p)

def sweep():
    ps=[p for p in range(7,308) if prime(p)]
    assert len(ps)==60
    for v in range(3):
        bounds=[phase_test(p,v) for p in ps]
        losses=[m-d for m,d in bounds]
        print('quadratic phase variant',v,'count',len(ps),'histogram',[(j,losses.count(j)) for j in sorted(set(losses))])
        assert [(p,x) for p,x in zip(ps,losses) if x]==([(29,1)] if v==2 else [])

def resonance():
    # Exact squared Gauss sums as identities in the integral group ring.
    ps=[p for p in range(7,308) if prime(p)]
    tests=0
    for p in ps:
        for a,b in ((0,1),(1,0),(2,1),(3,4)):
            g=[0]*p
            for x in range(p):
                g[(a*x*x+b*x)%p]+=1
            for t in range(p):
                u=sum(g[j]*g[(j+t)%p] for j in range(p))
                assert u==(p-1+p*int(t==0) if a else p)
            tests+=1
    # Short annihilators of four resonant phases. The two explicit
    # basis columns have an identity submatrix, so saturation is exact.
    hits=0
    for p in ps:
        if p<43:
            continue
        for a,b,c,d in product(range(-3,4),repeat=4):
            u,v=a+2*c+d,b+3*c+d
            assert (u%p==v%p==0)==(u==v==0)
            if u==v==0:
                assert (a,b,c,d)==(-2*c-d,-3*c-d,c,d)
                hits+=1
    print('Gauss group ring checks',tests,'small annihilators',hits)

def margins():
    for e in (100,1024,65536):
        for m,h in ((1,1),(3,4),(13,9)):
            eta=Q(1,e)
            tau=eta*Q(1,100)
            B=128*m*e
            q0=tau**2*Q(1,64*h)
            T=2**14*B*m*m*(eta*q0**2)**(-1)
            bad=Q(m,B)+32*B*m*m*(T*q0*q0)**(-1)+eta*Q(1,64)
            assert eta*Q(1,8)-bad>eta*Q(1,32)
            assert 16*m*6*(20*B*tau**(-1))**(-3)<eta*tau**2*Q(1,2**12)
            assert 8*(Q(1,2**12)+Q(1,2**16))<Q(1,64)
            assert Q(1,8)+Q(1,2)+Q(8,64)<1
            assert Q(2,3)+Q(1,10)<1
    assert Q(1,8)*Q(1,8)*64==1
    assert 2*256*4<64**2
    assert 3*17-2>20 and 20*3>4*2*4
    for s in (16,17,20,32,60):
        n=1<<s
        for d in (1,2,4,9,16,100):
            b=n**(16*d)+1
            H=n**(24*d)
            R=20*n*H
            assert (2*R)**2<=n**(52*d)
            assert (128*H*H*b).bit_length()<=n**d
            assert (b*4*(128*H*H*b).bit_length()+3*b)*256*n**3 < H
            assert 3+20*s*d<=n*n
            assert 8*(16*d*s+4)*n**(15*d)<b-2
            assert 3*d*n**(5*d) < n**(6*d)
            assert (10*d+10)*n**(3*d)<n**(5*d)
            assert 16*d*n**3<n**(4*d)
            assert (3+14*s*n)**2<=n**3
            assert 12*16*12*16<n
            assert 2*(3*d+1)<n**d
            assert 160*d*d>=2*(60*d*d+20*d*d)
            assert 4*(8*n**2+2)<n**3
    print('strip interpolation and plateau constants checked')

def verify():
    sweep()
    resonance()
    margins()

if __name__=='__main__':
    verify()
