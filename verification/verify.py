"""Exact controls and deterministic ledger. Run from the package root."""
import ast
from csv import reader,writer
from io import StringIO
from math import isqrt
from itertools import combinations,product
from pathlib import Path
import cutoff,window,generic,character,overlap,fieldrank,makelean,sample,rigidity
from contextlib import redirect_stdout

def check_sources():
    assert __debug__, "Assertions required"
    for path in sorted(Path('.').iterdir()):
        if not path.is_file():continue
        content=path.read_text()
        assert not set(content).intersection(map(chr,(8211,8212)))
        if path.suffix!='.py':continue
        for node in ast.walk(ast.parse(content)):
            assert not isinstance(node,ast.Div)
            if isinstance(node,ast.Constant):
                assert not isinstance(node.value,(float,complex))
            if isinstance(node,ast.Call) and isinstance(node.func,ast.Name):
                assert node.func.id not in ('float','complex','eval','exec')
    assert makelean.generate()==Path("Certificates.lean").read_text()
    print("Python syntax guard passed. Exact Lean source regeneration passed.")

def lines(rows):
    return ''.join(' '.join(map(str,row))+'\n' for row in rows)

def check_samples():
    a=list(sample.masks())
    b=list(sample.high())
    assert lines(a)==Path("samples.txt").read_text()
    assert lines(b)==Path("high.txt").read_text()
    assert [v[0] for v in a]==[v[0] for v in b]==generic.primes()
    print("Affine mask attempts",5*len(a),"positive kernel cases",sum(x>0 for row in a for x in row[2:]))
    for p,q,x,y,z,t in b:
        assert (x,y,z,t)==(p//3,p//3+1,p//4,p//4+1)
    print("Four and five member tests",2*len(b),"balanced bases",2*len(b))
    # Finite verification of all one-site bin comparisons through five members.
    count=0
    for n in range(2,6):
        for b in product(range(n),repeat=n):
            if len(set(b))!=max(b)+1:continue
            for i in range(1<<n):
                selected=[b[j] for j in range(n) if i>>j&1]
                loss=sum(max(0,selected.count(k)-1) for k in set(b))
                assert max(0,len(selected)-1)-loss==max(0,len(set(selected))-1)
                count+=1
    print("One-site duplicate-count identities",count)
    # Exact convolution identity at the heart of shifted-grid division.
    count=0
    for p in generic.primes():
        for width in range(2,p):
            phase=3
            g=[(i*i+5*i+1)%p for i in range(width-1)]+[0]
            f=[(g[i-1]-phase*g[i])%p for i in range(width)]
            assert sum(pow(phase,i,p)*t for i,t in enumerate(f))%p==0
            rec=0
            for i,t in enumerate(f):
                rec=(rec-t)*pow(phase,-1,p)%p
                assert rec==g[i]
            count+=1
    print("Grid division coefficient cycles",count)

def table(rows):
    f=StringIO()
    writer(f,lineterminator='\n').writerows(rows)
    return f.getvalue()

def audit():
    check_sources()
    check_samples()
    window.test()
    cutoff.test()
    char=list(character.ranks())
    assert len(char)==29
    assert [r[0] for r in char if r[1]!=r[2]]==[31]
    print("Character matrices",len(char),"exception",31)
    print("Spectral moments",*character.moment())
    print("Effective constants",*character.effective())
    P=10**28
    assert 27*(52*120*P-125*(P+2)-120*125)>11*125*120*P
    assert 27*5>11*12 and 2*7**2<10**2 and 2*2**2<3**2
    print("Strengthened effective cubic transfer p >= 10^28 and ell >= p^20")
    print("Finite-field norm checks")
    output=StringIO()
    with redirect_stdout(output):fieldrank.main()
    assert output.getvalue()==Path("fieldcheck.txt").read_text()
    print(output.getvalue().splitlines()[4])
    for p,x in [(7,6),(13,36),(19,64),(31,180)]:
        d=11*p//27+1
        assert x>=d*(d-1)
    # All cubic reduction losses respect the double embedding estimate.
    for p,m,R,r4,r7,s7,r13,s13 in char:
        for ell,r in ((2,r4),(7,max(r7,s7)),(13,max(r13,s13))):
            if p!=ell:
                assert ell**(6*(R-r))<=p**(p+2)
    assert overlap.run()==Path("overlap.csv").read_text()
    rigidity.main()
    rows=[generic.profile(p) for p in generic.primes()]
    assert len(rows)==60 and sum(r[4] for r in rows)==211572
    assert sum(r[5] for r in rows)==158550
    assert {r[0]:r[1] for r in rows if r[1]>4}=={31:6,89:7,239:5,283:5}
    assert all(31*r[3]>=13*r[0] for r in rows)
    assert table([['p','max_gap','max_full_gap','min_full_D','profiles','normal_witnesses','certificate_digest']]+rows)==Path('generic.csv').read_text()
    print('All markings and overlaps, 60 primes, 211572 profiles, 158550 orthogonal polynomials')
    print('Worst certified full lower fraction 13/31')
    c={p:t for p,*t in char}
    data=[['p','all_gap_bound','full_gap_bound','D_lower','K','A_strict','three_excluded_at_A','m','rankQ','rank4','rank7a','rank7b','rank13a','rank13b']]
    for a,b in zip(rows,list(reader(Path("overlap.csv").read_text().splitlines()))[1:],strict=True):
        assert a[0]==int(b[0])
        data.append([*a[:4],b[1],b[2],b[7],*c.get(a[0],['']*7)])
    return table(data)

if __name__=='__main__':
    from sys import argv
    out=audit()
    if argv[1:]==['--emit']:
        Path('totals.csv').write_text(out)
    else:
        assert not argv[1:]
        assert Path('totals.csv').read_bytes()==out.encode('ascii')
    print("EXACT_CONTROLS_PASS")
