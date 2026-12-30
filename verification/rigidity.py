"""Exact reduced-field identities. Polynomials in ascending degree."""
from generic import primes

def trim(a):
    while a and not a[-1]:
        a.pop()
    return a

def add(*a):
    return trim([sum(v[i] for v in a if i<len(v)) % p
                 for i in range(max(map(len,a)))])

def mul(*a):
    z=[1]
    for v in a:
        if isinstance(v,int):
            z=[x*v%p for x in z]
            continue
        out=[0]*(len(v)+len(z)-1)
        for i,x in enumerate(z):
            for j,y in enumerate(v):
                out[i+j]=(out[i+j]+x*y)%p
        z=out
    return trim(z)

def deriv(v):
    return trim([i*x%p for i,x in enumerate(v) if i])

def qr(v,w):
    a=v.copy()
    b=[0]*max(0,len(v)-len(w)+1)
    inv=pow(w[-1],-1,p)
    while len(a)>=len(w):
        i=len(a)-len(w)
        b[i]=a[-1]*inv%p
        for j,x in enumerate(w):
            a[i+j]=(a[i+j]-x*b[i])%p
        trim(a)
    return trim(b),a

def gcd(v,w):
    while w:
        v,w=w,qr(v,w)[1]
    return mul(v,pow(v[-1],-1,p))

def check(f,g,a,b,miss):
    d=len(f)-1
    r=d-len(g)+1
    j=len(miss)
    assert 1<=r<=d and 2*d+j<p and 2*d<p-1 and gcd(f,g)==[1]
    assert sum((x**3+a*x+b)%p==0 for x in range(p))==3
    H=add(mul(f,f,f),mul(a,f,g,g),mul(b,g,g,g))
    J=mul(*[[-x%p,1] for x in miss])
    Z=[0,p-1]+[0]*(p-2)+[1]
    U,rem=qr(mul(J,H),Z)
    assert not rem and len(U)==3*d+j-p+1 and gcd(U,g)==[1]
    def weighted(v):
        return add(mul(3,deriv(v),J,U),mul(v,deriv(J),U),mul(-1,v,J,deriv(U)))
    A,B=weighted(f),weighted(g)
    assert not add(mul(add(mul(3,f,f),mul(a,g,g)),A),
                   mul(add(mul(2*a,f,g),mul(3*b,g,g)),B),mul(3,U,U))
    if not A:
        assert not a and (d,r)==((p-1)//3,(p-1)//3)
        assert len(g)==1 and (f[-1]**3+b*g[0]**3)%p==0
        assert any(f==mul(f[-1],*([[-z%p,1]]*d)) for z in miss)
        return "pure"
    assert len(A)==4*d+2*j-p-(2 if a else 3)*r
    if a:
        h=3*b*pow(2*a,-1,p)%p
        R=add(mul(3*h*h+a,g,g,A),mul(3,U,U))
        assert not qr(R,add(f,mul(h,g)))[1]
        if 2*d+2*j<=p and 5*d+2*j<2*p:
            assert R and 4*r<=5*d+2*j-p-1
        return "other"
    return "equilateral"

def main():
    global p
    count=0
    for p in primes():
        # Distinct centered roots from 0,1,3 in every characteristic tested.
        c=4*pow(3,-1,p)%p
        a,b=(3-3*c*c)%p,(c*(c-1)*(c-3))%p
        check([-c%p,1],[1],a,b,[x for x in range(p) if x not in (0,1,3)])
        if p%3==1:
            d=(p-1)//3
            z=p//5
            f=mul(*([[-z%p,1]]*d))
            assert check(f,[1],0,p-1,[z])=="pure"
            count+=1
    p=13
    assert check([0,10,7,12,4],[7,10,11],4,0,[9])=="other"
    assert 4*2==5*4+2-13-1
    assert check([5,9,8,6,9],[6,11,1,2],0,12,[2])=="equilateral"
    print("rigidity primes",len(primes()),"pure cubes",count,"degree-four controls",2)

if __name__=="__main__":
    main()
