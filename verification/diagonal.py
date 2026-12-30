"""Auxiliary logarithmic diagonal checks. Generic module from the pinned archive."""
from collections import Counter
from math import comb
from generic import primes, normal, tails, pack, unpack
from pade2 import rank


def prod(a,b,p):
    if not a or not b:
        return []
    return unpack(pack(a)*pack(b),len(a)+len(b)-1,p)


def sub(a,b,p):
    return [((a[i] if i<len(a) else 0)-(b[i] if i<len(b) else 0))%p
            for i in range(max(len(a),len(b)))]


def derive(a,p):
    return [(j*c)%p for j,c in enumerate(a) if j]


def theta(a,p):
    return prod(derive(a,p),[1,1],p)


def normalized(a,b,r,j,p):
    # C/(y^(r+j) A^(j+1)) is the normalized jth derivative.
    c=b
    for i in range(j):
        s=prod(c,a,p)
        v=prod([1,1],s,p)
        z=sub(prod(a,theta(c,p),p),[(i+1)*x for x in prod(c,theta(a,p),p)],p)
        c=[x*pow(r+i,-1,p)%p for x in sub([(r+i)*x for x in v],[0]+z,p)]
    return c


def inverse(a,n,p):
    b=[pow(a[0],-1,p)]
    for i in range(1,n):
        b.append(-sum(a[j]*b[i-j] for j in range(1,min(i+1,len(a))))*b[0]%p)
    return b


def exercise():
    stats=Counter()
    for p in primes():
        S=inverse([(-1)**i*pow(i+1,-1,p)%p for i in range(p-1)],p-1,p)
        V=[[1]+[0]*(p-2)]
        for i in range((p-1)//2+4):
            V.append(prod(V[-1],S,p)[:p-1])
        for r,s in tails(p):
            assert s==V[r][r+1:]
            for h,t,U in normal(s,p):
                if h+r>(p-1)//2:
                    break
                stats['blocks']+=1
                g=min(t-h+1,p-2*(h+r),(p-6*h)//3)
                if g<1:
                    continue
                for m in range(1,min(12,(p-r)//2)+1):
                    assert m*(g-m+1)<=r+(m*m+1)*h
                    stats['hankel']+=1
                if g<3 and h>0 and p>53:
                    continue
                a=U[::-1]
                assert a[0]==1
                J=2*h+r+g
                b=prod(a,V[r],p)
                assert not any(b[r+h+1:J])
                b=b[:r+h+1]
                for j in (2,3):
                    if r+j>=p:
                        continue
                    C=normalized(a,b,r,j,p)
                    tmp=V[r+j]
                    for _ in range(j+1):
                        tmp=prod(tmp,a,p)[:J]
                    assert not any(sub(C,tmp,p)[:J])
                    stats['differential']+=1
                    # B_j - V[r]*A_j = V[r+j]*A modulo y^J.
                    if g<j+1:
                        continue
                    rhs=prod(V[r+j],a,p)
                    mat=[[V[r][l-i] for i in range(h+j+1)] for l in range(h+r+j+1,J)]
                    aug=[row+[rhs[l]] for l,row in enumerate(mat,h+r+j+1)]
                    ok=rank(aug,p)==rank(mat,p)
                    stats['solvable' if ok else 'excluded']+=1
                    if g>(j-1)*h+j:
                        # Differential identity would imply C divisible by A^(j-1).
                        rem=C[:]
                        for _ in range(j-1):
                            q=[0]*(len(rem)-h)
                            for i in reversed(range(len(q))):
                                q[i]=rem[i+h]*pow(a[h],-1,p)%p
                                for t0,u in enumerate(a):
                                    rem[t0+i]=(rem[t0+i]-q[i]*u)%p
                            assert not ok or not any(rem)
                            rem=q
                        stats['exact_range']+=1
                        if not ok:
                            stats['strict_cut']+=1
                            print('formal failed diagonal p r h g j',p,r,h,g,j)
        if p%3==1:
            # For a planted pure coloring check all affine multipliers,
            # and the propagation despite bounded erasures or changed marks.
            d=(p-1)//3
            colors=[pow(i,d,p) for i in range(p)]
            err=(p-2)//13
            kept=set(range(1+err,p))
            for u in range(1,p):
                assert all(colors[u*i%p]==colors[u]*colors[i]%p for i in range(1,p))
                assert len(kept.intersection({u*i%p for i in kept}))>=p-1-2*err
                stats['affine']+=1
        if p>=13:
            # Exact centering check for every power r. Gap 2 or 3 survives.
            for r in range(1,(p+1)//2):
                for j in (2,3):
                    b=(r*r+7)%p
                    c=r+1
                    a=[((-1)**i*comb(r+i-1,i)*b**i+(c if i==j else 0))%p
                       for i in range(j+1)]
                    shift=a[1]*pow(r,-1,p)%p
                    assert shift==(-b)%p
                    new=[sum(a[l]*(-shift)**(i-l)*comb(r+i-1,i-l)
                             for l in range(i+1))%p for i in range(j+1)]
                    assert new==[1]+[0]*(j-1)+[c]
                    stats['centered']+=1
    print('diagonal',sorted(stats.items()))


if __name__=='__main__':
    exercise()
