"""Independent row accounting. Nothing is summed across words or fields."""
from math import isqrt,comb
from finite6 import CASES,BINARY,SMALL,orbit
import csv
import sys


def main():
    out=csv.writer(sys.stdout,lineterminator='\n')
    out.writerow(['test','scope','p','q','k_inclusive','M','A_floor','MA_minus_p_minus_Mm1k','metric','value'])

    def fits(name,mode,p,q,M,A):
        k=(p-3)//2
        d=M*A-p-(M-1)*k
        assert d>0
        out.writerow([name,mode,p,q,k,M,A,d,'A_squared_minus_kp',A*A-k*p])

    for p,v,j,left,W in CASES:
        q=2**(8*v)
        a=p//256-isqrt(p)-1
        b=15*p//256-isqrt(p)-1
        t=(p-3)//2-7*W+6*a
        fits('projective','existence',p,q,comb(17,8),a+8*b+9*(t//17))
        fits('finite','existence',p,q,comb(16,8),a+8*b+min(t,b))
        fits('zero_sum','existence',p,q,comb(16,9)//16,a+9*b+min(t,b))
        if 8*(W-a)<=(p-3)//2:
            fits('cancel','existence',p,q,comb(17,9),9*b)
    p,m,j=SMALL
    _,W=orbit(p,m,j,4)
    a=p//16-isqrt(p)-1
    b=3*p//16-isqrt(p)-1
    fits('finite','existence',p,2**m,6,a+2*b+min((p-3)//2-W,b))
    p,m,j=BINARY
    _,W=orbit(p,m,j,2)
    u=W-(p-3)//2
    fits('binary','existence',p,2**m,32896,p*257//512-256*(isqrt(p)+1)-u)
    fits('vectorial','existence',p,2**m,1024,p*1055//2048-64*(isqrt(p)+1)-u)
    fits('zero_sum','constructed',257,65536,715,143)
    for m in (3,5,7,13,17,19):
        h=2**((m-1)//2)
        p=2**m-1
        fits('one_exception','constructed' if m<13 else 'formula',p,p+1,h*(h+1)//2,h*h+h-2)
    for l,w,c,m,p in [(4,'8',1,6,11),(7,'17 or 19',2,10,11),
                       (9,'27 or 29 or 31',3,12,13),(10,'26 or 28',3,12,29)]:
        out.writerow(['exponential_endpoint',f'all residues, jets={m}, l={l}, w={w}',f'>={p}','','','','','','contact_at_least',c])
    for v in (70,95,5):
        out.writerow(['contact_control','r=37, l=9',101,'','','','','','third_order_coefficient',v])


if __name__=='__main__':
    main()
