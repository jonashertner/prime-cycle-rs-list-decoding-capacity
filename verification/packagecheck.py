"""Build the comparison table, check arithmetic and audit the sources."""
from fractions import Fraction as F
from pathlib import Path
from math import isqrt
import ast,csv,sys,io
import sieve, spectral, small


def audit():
    for f in sorted(Path('.').iterdir()):
        if f.suffix not in {'.md','.lean','.py','.txt','.sh','.csv','.log','.json'}:
            continue
        data=f.read_text()
        assert all(ord(s) not in (8211,8212) for s in data), f
        if f.suffix=='.py':
            for v in ast.walk(ast.parse(data)):
                assert not isinstance(v,ast.Div)
                if isinstance(v,ast.Constant):
                    assert not isinstance(v.value,(float,complex))
                if isinstance(v,ast.Call) and isinstance(v.func,ast.Name):
                    assert v.func.id not in ('eval','exec','float','complex')
    print('Source audit passed')


def numbers():
    p0=5000
    assert 200*2340<(141*2880-200*2029)*p0
    assert p0*(119*p0-116400)>80000
    assert 392*18>7000 and (392*18-7000)*9*10**14>15000
    assert 408*27>11000 and (408*27-11000)*10**20>27000
    assert 417*12>5000
    assert 11*12<5*27 and 11*27==(5*27-11*12)*99
    for p in (5003,10007,524287,2**31-1,2**61-1,2**127-1):
        k=(p-3)//2
        cap=(2029*p+2340)//2880
        assert 200*cap<141*p and cap<isqrt(k*p-1)
        g=3*(cap+1)-p-2*k
        assert 8*g>k+49*(p//120)+45
        yield 'half_rate_H_le_p_over_120',p,'three_hits_at_most',cap,'threshold',isqrt(k*p-1)
    for n,m,c,T,target in spectral.rows:
        yield 'cubic_rank',T*T,'above_per_10000',int(target*10),'filter_length',m
    for p in [8191,65537,131071,524287]:
        d=(p+1)//4 if p!=65537 else (p-2)//3
        D=(p+2)//3 if p!=65537 else (p+4)//3
        yield 'finite_witness',p,'full_degree',D,'separate_hits',small.hits(p,d)
    for tag,p,goal,total,bad,good in sieve.table():
        assert total==6542 and bad+good==total
        yield 'sieve_'+tag,p,goal,bad,'good_at_least',good


def main():
    audit()
    out=io.StringIO()
    w=csv.writer(out,lineterminator='\n')
    w.writerow(('model','p_or_cutoff','quantity','value','comparison','other_value'))
    w.writerows(numbers())
    target=Path('comparisons.csv') if Path('comparisons.csv').exists() else Path('totals.csv')
    if sys.argv[1:]==['--write']:
        target.write_bytes(out.getvalue().encode())
    assert target.read_bytes()==out.getvalue().encode()
    print('Arithmetic and table passed')


if __name__=='__main__':main()
