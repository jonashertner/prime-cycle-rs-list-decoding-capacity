"""Exact separate ledgers. No timings enter the arithmetic."""
import csv
import sys
from math import isqrt,comb
from pathlib import Path
from finite5 import CASES
from live import prefixes

def main():
    out=csv.writer(sys.stdout,lineterminator='\n')
    out.writerow(['model','scope','p','q','k','A','metric','value'])
    with open("extended.csv") as f:
        for entry in csv.DictReader(f):
            mode=entry.pop('case')
            p,q,k,A,num,nodes,pencils,ratios,verified=map(int,entry.values())
            assert 20*A>=13*p>20*(A-1) and A*A<k*p
            base=[mode,'instance',p,q if mode=='split' else 'cyclotomic',k,A]
            l=2*(p-A)+k-p
            for metric,value in [
                ('residue_prime',q),('answers',num),('nodes',nodes),('pencils',pencils),
                ('prefix_cap',prefixes(p,p-A,l)),('unrestricted_prefixes',comb(p,l)),
                ('k_times_p_minus_A_squared',k*p-A*A)]:
                out.writerow(base+[metric,value])
    for name,q in [('chirp_triple','cyclotomic'),('split_triple',173)]:
        out.writerow([name,'instance',43,q,21,28,'answers',3])
    for p,v,j,b,w in CASES:
        q=2**(8*v)
        k=(p-3)//2
        E=isqrt(p)+1
        A=(p+2*k+182*p//256-8*w-5*E)//3
        for metric,value in [('excess_3A_minus_p_minus_2k',3*A-p-2*k),
                             ('A_squared_minus_dimension_times_p',A*A-(k+1)*p),
                             ('floor_q_over_p_squared',q//(p*p))]:
            out.writerow(['minimal_binary','existential_triple',p,q,k,A,metric,value])
        out.writerow(['minimal_binary','separate_full_marking',p,q,'','','degree_upper',5*w+p-226*p//256+4*E])
    out.writerow(['minimal_binary','live_triple',257,2**16,127,189,'minimum_hits',189])
    for p in [65537,2130706433,2**61-1,2**127-1]:
        t=(p-1).bit_length()
        K=1
        while (2*K)**3*t<=p:
            K*=2
        step=K
        while step>1:
            step//=2
            if (K+step)**3*t<=p:
                K+=step
        assert K**3*t<=p<(K+1)**3*t
        out.writerow(['characteristic_zero','outside_jet_locus',p,'','','','n_minus_2D_max',(7*p-1)//K])
        out.writerow(['characteristic_zero','outside_jet_locus',p,'','','','full_density_D_min_lower',(p-(7*p-1)//K+1)//2])

if __name__=='__main__':
    main()
