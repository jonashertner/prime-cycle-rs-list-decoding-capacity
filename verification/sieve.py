"""Simultaneous characteristic sieve. No real logarithms."""
from math import comb,isqrt,lcm
from generic import primes


def prime(n):
    return n>1 and all(n%i for i in range(2,isqrt(n)+1))


def mersenne(h):
    assert prime(h)
    p=(1<<h)-1
    u=4
    for _ in range(h-2):
        u=(u*u-2)%p
    assert not u
    return p


def order(ell,p,divisors):
    v=p-1
    for d in divisors:
        while v%d==0 and pow(ell,v//d,p)==1:
            v//=d
    assert pow(ell,v,p)==1
    assert all(pow(ell,v//d,p)!=1 for d in divisors if v%d==0)
    return v


def factors(n):
    out=[]
    d=2
    while d*d<=n:
        if n%d==0:
            out.append(d)
            while n%d==0:
                n//=d
        d+=1
    if n!=1:out.append(n)
    return out


def controls():
    tests=0
    for p in primes():
        fac=factors(p-1)
        buckets={}
        for ell in range(2,p):
            if not prime(ell):continue
            d=order(ell,p,fac)
            assert len({pow(ell,i,p) for i in range(d)})==d
            b=lcm(2,d)
            assert len({x for x in range(1,p) if pow(x,b,p)==1})==b
            buckets.setdefault(b,[]).append(ell)
        for k in range(1,9):
            for b,P in buckets.items():
                a=sum(x**k<p for x in P)
                assert comb(a+k-1,k)<=b
                tests+=1
    print('subgroup multiset checks',tests)


def table():
    for h in [19,31,61]:
        p=mersenne(h)
        fac=factors(p-1)
        ps=[l for l in range(2,65537) if prime(l)]
        costs=sorted((lcm(2,order(l,p,fac))*(l.bit_length()-1),l) for l in ps)
        assert costs[0][0]<=2*h and h%2
        for den in (20,100):
            budget=den*(p*h+4*(p-1))
            used=0
            count=0
            for b,l in costs:
                if 4*(used+b)>budget:break
                used+=b
                count+=1
            assert 4*used<=budget and count<len(costs)
            assert 4*(used+costs[count][0])>budget
            print('sieve p denominator primes badAtMost goodAtLeast',p,den,len(costs),count,len(costs)-count)
            yield ['marked',p,'loss_den_'+str(den),len(costs),count,len(costs)-count]
    p=mersenne(127)
    assert p%3==1 and p>=10**28
    ps=[l for l in range(2,65537) if prime(l)]
    R=1
    k=0
    for l in ps:
        if l==3:continue
        if R*l>p**10:break
        k+=1
        R*=l
    assert R<=p**10<R*l
    print('cubic p primes badAtMost including3 goodAtLeast',p,len(ps),k+1,len(ps)-k-1)
    yield ['cubic',p,'11_over_27',len(ps),k+1,len(ps)-k-1]


if __name__=='__main__':
    controls()
    list(table())
