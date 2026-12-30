"""Generate explicit two-vector finite Hankel certificates."""
from generic import primes,pack
from pathlib import Path

def solve(p,k):
    h=[pow(i,2*((p-1)//3),p) for i in range(1,2*k)]
    a=[h[i:i+k]+[int(i==0),int(i==k-1)] for i in range(k)]
    for j in range(k):
        l=next(i for i in range(j,k) if a[i][j])
        a[l],a[j]=a[j],a[l]
        t=pow(a[j][j],-1,p)
        b=a[j]=[t*v%p for v in a[j][j:]]
        for i in range(k):
            if i<=j:
                continue
            t=a[i][j]
            if t:
                a[i][j:]=[(u-t*v)%p for u,v in zip(a[i][j:],b,strict=True)]
    def one(j):
        x=[0]*k
        for i in reversed(range(k)):
            x[i]=(a[i][j]-sum(c*v for c,v in zip(a[i][1:],x[i+1:])) )%p
        for i in range(k):
            assert sum(x[t]*h[i+t] for t in range(k))%p==int(i==(0 if j==-2 else k-1))
        return x
    return one(-2),one(-1)

def generate():
    body=Path(__file__).with_name("preamble.txt").read_text()
    for p in primes():
        if p%3!=1 or p==7:continue
        k=(p-1)//2-2*(p==31)
        x,y=solve(p,k)
        assert y[-1]
        body+=f'\ntheorem rankData{p} : verifyPair {p} {k}\n    {pack(x)}\n    {pack(y)} = true := by decide +kernel\n#print axioms rankData{p}\n'
    return body

if __name__=="__main__":
    print(generate(),end="")
