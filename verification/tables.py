"""Regenerate all finite comparisons. Constructions and sufficient tests are separate."""
import csv
import sys
import finite4 as f
from chirp import count

def write(handle):
    w=csv.writer(handle,lineterminator='\n')
    w.writerow(('comparison','p','characteristic','field_degree','k','hits','fits','excess','johnson_square_delta_k','detail'))
    for t,cases,func,ell in [(4,f.FOUR,f.four_bound,2),(3,f.THREE,f.three_bound,3)]:
        for p,m,j in cases:
            width,k,a=func(p,m,j)
            assert a*a<p*k
            w.writerow(('trace_bound',p,ell,m,k,a,3,3*a-p-2*k,a*a-p*k,f't={t} j={j} W={width}'))
    for p,m,j in f.TWO:
        for r in range(2,m):
            if p//(1<<r)<max(0,f.width(p,2,m,2,j)-(p-3)//2):
                break
            width,k,a,space=f.binary_bound(p,m,j,r)
            L=(1<<r)-1
            excess=L*a-p-(L-1)*k
            if excess<=0:
                break
            w.writerow(('binary_bound',p,2,m,k,a,L,excess,a*a-p*k,f'r={r} j={j} W={width} spacing={space}'))
    for params,x,y in [((22,2,7,30),111,160),((23,3,10,31),69,100),
                        ((31,4,16,42),137,200),((128,8,151,167),2,3),
                        ((80,20,165,103),53,80),((240,32,800,300),13,20)]:
        C,B,R,_=count(*params)
        gain=2*C*params[0]*x-y*(2*R+B)
        assert gain>0
        w.writerow(('sufficient_decoder','any','see chirp.md','','2k<p',f'{y}A>={x}p','','','',
                  f'm r c b={params} C={C} B={B} R={R} surplus_numerator={gain}'))
    for p,ell,k,a in [(13,0,2,5),(17,103,3,7),(43,173,21,30),(43,0,21,30)]:
        w.writerow(('live_decoder',p,ell,p-1 if not ell else 1,k,a,'','','' if not k else a*a-p*k,'threshold, not minimum observed hits'))
    w.writerow(('general_coloring','any',0,'','','','','','','D>min(n/2,n-v)-40p/B(p), B(5000)=1'))
    w.writerow(('quadratic_phases','M^(160d^2) or larger',0,'','','','','','','D/p>min(alpha/2,alpha-v)-20/M'))
    w.writerow(('polynomial_phases','2^(2^(b^(10000(d+s)))) or larger',0,'','','','','','','D/p>min(alpha/2,alpha-v)-40/b'))
if __name__=='__main__':
    write(sys.stdout)
