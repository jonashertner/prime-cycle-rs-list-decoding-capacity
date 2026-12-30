"""One row per result and hypothesis. An empty field makes no assertion."""
import csv
import sys
from math import isqrt
from field7 import CASES
from contact7 import data
out=csv.writer(sys.stdout,lineterminator='\n')
out.writerow(['category','scope','p','q','jet_length','bidegree','weight','min_contact','D_upper','k_inclusive','list_lower','hits_each_lower','note'])
def entry(cat,scope,p,q='',m='',l='',w='',c='',D='',k='',L='',A='',note=''):
    out.writerow([cat,scope,p,q,m,l,w,c,D,k,L,A,note])
entry('contact','all residues and both endpoints','>=29',m=11,l=165,c=88,note='power to common bidegree in W')
entry('contact','r=0 or +/-1','>=7',m=6,l=3,c=2,note='Hankel')
entry('contact','successful degree 11 endpoint test','>=29',m=11,l=11,w=26,c=6,note=str(len(data(26)))+' monomials')
entry('contact','remaining cases','>=29',m=11,l=15,w='28 or 30 or 32',c=8,note='two opposite-residue tests')
entry('contact','t=min(r,p-r)<j and 2j<=p','prime',m='2j',l='j',c='j-t',note='Hankel in W0')
entry('analytic','conditional on uniform inverse bound','>F_(b+7)(b)',note='b>=65536 and full markings imply D/p>1/2-40/b')
entry('marking','live',257,65536,D=92)
entry('list','live',257,65536,k=127,L=4,A=189,note='different word')
for p,v,j,B,W in CASES:
    q=2**(8*v)
    E=isqrt(p)+1
    c=p//256-E
    n=15*p//256-E
    D=6*W-5*c
    entry('marking','finite existence by moments',p,q,D=D,
          note='172D<65p-70' if 172*D<65*p-70 else '1000D<381p')
    k=(p-3)//2
    s=k-8*(W-c)
    if s>=0:
        assert s<=n
        entry('list','finite existence by moments',p,q,k=k,L=4,A=12*n+s+(n-s)//4,note='different word')
