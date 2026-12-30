"""Half-contact differential form and diagonal weight checks in prime fields."""
from itertools import permutations
from math import comb, prod


def det(M, p):
    A = [v[:] for v in M]
    z = 1
    for j, row in enumerate(A):
        i = next((t for t in range(j, len(A)) if A[t][j] % p), None)
        if i is None:
            return 0
        if i != j:
            A[j], A[i] = A[i], A[j]
            z = -z
        row = A[j]
        z = z * row[j] % p
        inv = pow(row[j], -1, p)
        for i in range(j + 1, len(A)):
            b = inv * A[i][j] % p
            A[i] = [(x - b * y) % p for x, y in zip(A[i], row)]
    return z


def block(k, r, p):
    mu = [pow(comb(r, i), -1, p) for i in range(2*k)]
    for i in range(2*k-1):
        assert ((i+1)*mu[i]+(i-r)*mu[i+1]) % p == 0
    M = [[mu[i+j] for j in range(k)] for i in range(k)]
    M1 = [[mu[i+j+int(j == k-1)] for j in range(k)] for i in range(k)]
    n, d = det(M1, p), det(M, p)
    assert d and ((r-2*k+2)*n-k*k*d) % p == 0
    return n*pow(k*d, -1, p) % p


def form(a, b, r, p):
    x, y, z = a
    u, v, w = b
    return (2*r*x*(z*u*u-y*u*v+x*(v*v-u*w))+(1-r)*(y*u-x*v)**2) % p


def sweep():
    n = nb = 0
    for p in range(7, 308):
        if any(p % d == 0 for d in range(2,p)):
            continue
        for r in range(1,p):
            assert form([1,1,(p+1)//2], [1,0,0], r, p) == 1
            assert form([1,0,1], [1,0,0], r, p) != form([0,0,1], [1,0,0], r, p)
            for T in [0,1,r,p-1]:
                a, b = [r*T+1, r+5, T**2+3], [r, T+2, T-1]
                C = [1, r*T, comb(r,2)*T*T]
                c = [sum(C[j]*b[i-j] for j in range(i+1)) for i in range(3)]
                y = [form([u+s*v for u,v in zip(a,c)], b,r,p) for s in range(3)]
                assert (y[0]-2*y[1]+y[2]) % p == 0 and form(c,b,r,p)==0
            for k in [1, -1, p//2, r]:
                # A monomial or a constant plus the same monomial.
                assert form([1,k,k*k*((p+1)//2)], [1,0,0], r,p) == k*k % p
                y = [form([1+t,t*k,t*k*k*((p+1)//2)], [1,0,0],r,p) for t in [1,-1]]
                assert (y[0]-y[1]-2*r*k*k)%p == 0
            n += 1
            if r in {p//2,p//3,p-4} or p < 32:
                prev = None
                for k in range(1, min(10,r//2+1,p-r-1)):
                    v = block(k,r,p)
                    if prev is not None:
                        assert (v-prev)*(r-2*k+2)*(r-2*k+4)%p == (r+2)%p
                        assert v != prev
                    prev = v
                    nb += 1
    print("jet7 prime-residue sweeps", n, "moment determinants", nb)


def cluster():
    cnt = 0
    for l in range(2,9):
        for s in range(1,l):
            a,b = divmod(l,s)
            inputs = [i//s+1 for i in range(l)]
            blocks = [a+int(i<b) for i in range(s)]
            assert sum(k*(k-1) for k in blocks)==2*sum(max(0,l-s*i) for i in range(1,l+1))
            n=0
            expected=prod((j-i)**(2*s if j<=a else 2*b)
                          for j in range(1,a+2) for i in range(1,j))
            for t in set(permutations(inputs)):
                start=0
                w=1
                for k in blocks:
                    u=t[start:start+k]
                    start+=k
                    w*=prod((x-y)**2 for i,x in enumerate(u) for y in u[:i])
                if w:
                    assert w==expected
                    n+=1
                    start=0
                    for k in blocks:
                        assert sorted(t[start:start+k])==list(range(1,k+1))
                        start+=k
            assert n==prod(prod(range(1,k+1)) for k in blocks)
            cnt+=1
    print("jet7 balanced cluster restrictions",cnt)


if __name__ == "__main__":
    sweep()
    cluster()
