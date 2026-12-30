from itertools import product,combinations
from random import Random
def rank(mat,ell):
    piv={}
    for v in mat:
        for i,x in enumerate(v):
            if x:
                if i in piv:
                    v=[(y-x*z)%ell for y,z in zip(v,piv[i])]
                else:
                    piv[i]=[(y*pow(x,-1,ell))%ell for y in v]
                    break
    return len(piv)
def test(p,ell,gen):
    rng=Random(5)
    cases=0
    for m in (2,3,4):
        for _ in range(36):
            k=rng.randint(1,p-2)
            word=[rng.randrange(1<<(m+1)) for _ in range(rng.randrange(1,4))]
            word=[word[min(len(word)-1,i*len(word)//p)] for i in range(p)]
            for _ in range(2):
                word[rng.randrange(p)]=rng.randrange(1<<(m+1))
            t=sum(x!=y for x,y in zip(word,word[1:]+word[:1]))
            dup=sum(max(0,w.bit_count()-1) for w in word)
            if dup<=m*k+m*(m-1)//2*t:
                continue
            row=lambda a,b,x:[((int(a==j)-int(b==j))*pow(x,d,ell))%ell for j in range(1,m+1) for d in range(k+1)]
            mat=[]
            for i,w in enumerate(word):
                ids=[a for a in range(m+1) if w>>a&1]
                mat.extend([row(ids[0],j,pow(gen,i,ell)) for j in ids[1:]])
            cases+=1
            r=rank(mat,ell)
            assert any(rank(mat+[row(a,b,x) for x in range(k+1)],ell)==r for a,b in combinations(range(m+1),2))
    print("proper sublist detected",p,ell,cases)
for p,ell in [(7,29),(11,23),(13,53),(17,103),(19,191),(23,47),(29,59),(31,311),(43,173)]:
    g=next(x for x in range(2,ell) if pow(x,p,ell)==1)
    assert all(ell%i for i in range(2,ell))
    test(p,ell,g)
print('ok')
