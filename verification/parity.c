/* Exact centered Padé obstruction over F_p. All modular products fit in uint64. */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <assert.h>
#include <string.h>
typedef uint32_t U;
typedef uint64_t W;
enum { MAXP=6000, MAXG=36 };
static int prime(int n) {
    for (int i=2;i*i<=n;++i) if (!(n%i)) return 0;
    return n>=2;
}
/* Prefix linear complexities. C[0]=1. B saved before last jump. */
static void bm(const U *s,int n,int *l,U p,const U *inv) {
    U a[MAXP],b[MAXP],tmp[MAXP];
    U *C=a,*B=b;
    memset(a,0,(n+1)*sizeof(U));memset(b,0,(n+1)*sizeof(U));
    C[0]=B[0]=1;
    int m=1,L=0,t=0;
    U invlast=1,mu=(U)(((W)1<<32)/p);
    l[0]=0;
    for (int i=0;i<n;i++) {
        W acc=0;
        for(int j=0;j<=L;j++) acc+=(W)C[j]*s[i-j];
        U d=(U)(acc%p);
        if (d==0) {++m;l[i+1]=L;continue;}
        U c=(U)((W)(p-d)*invlast%p);
        int jump=(2*L<=i);
        if(jump) memcpy(tmp,C,(L+1)*sizeof(U));
        assert(t+m<=n);
        for (int j=0;j<=t;j++){
            U v=C[j+m]+c*B[j];
            /* subtract floor(v * floor(2^32/p) / 2^32) * p, remainder < 2p */
            C[j+m]=v-(U)(((W)v*mu)>>32)*p;
        }
        if(jump){
            memcpy(B,tmp,(L+1)*sizeof(U));
            t=L;L=i+1-L;invlast=inv[d];m=1;
        } else ++m;
        l[i+1]=L;
    }
}
static int one(int p) {
    U inv[MAXP+2],u[MAXP+2];int lin[2][MAXP+2];
    inv[1]=1;
    for (int i=2;i<p;++i) inv[i]=p-p/i*inv[p%i]%p;
    int top=(p-3)/2;
    u[0]=1;
    for (int i=1;i<=top;i++){
        W acc=0;
        for (int j=1;j<=i;j++) acc+=(W)inv[2*j+1]*u[i-j];
        u[i]=(p-acc%p)%p;
    }
    int best=1,br=1,bh=0,bi=0,bfull=1;
    long long checked=0;
    for(int r=1;r<=(p-1)/2;r++){
        if(r>1) {
            for (int j=top;j>=1;j--) {
                U hi=(p+1-(U)(2*j)*inv[r-1]%p)*u[j]%p;
                U lo=(p+1-(U)(2*j-2)*inv[r-1]%p)*u[j-1]%p;
                u[j]=(p+hi-lo)%p;
            }
        }
        int Hlim=(p-3)/6;
        if (Hlim>(p-1)/2-r) Hlim=(p-1)/2-r;
        int off=r/2;
        /* For each allowed parity, seek all g up to MAXG. */
        for(int j=0;j<=r%2;j++) {
            int n=top-off-j;
            if(n>Hlim+MAXG/2+1)n=Hlim+MAXG/2+1;
            bm(u+off+j+1,n,lin[j],p,inv);
        }
        for (int H=0;H<=Hlim;H++) {
            int G=(p-6*H)/3;
            if(G>p-2*(H+r))G=p-2*(H+r);
            for(int i=0;i<=1&&i<=H;i++){
                int a=(H-i)/2, j=(H+r-i)/2-a-off;
                int n=(2*H+r-i)/2-off-j;
                int limit=(2*H+r-i+(G<MAXG?G:MAXG)-1)/2-off-j;
                assert(limit<=top-off-j && limit<=Hlim+MAXG/2+1);
                while(n<=limit && lin[j][n]<=a) ++n;
                int g=2*(n+off+j)-(2*H+r-i);
                if (g>G)g=G;
                if (g>=MAXG) {
                    fprintf(stderr,"increase MAXG at %d %d %d\n",p,r,H);
                    return 1;
                }
                if(g>best){best=g;br=r;bh=H;bi=i;}
                if(g>0 && (g-1+g%2)>bfull)bfull=g-1+g%2;
                ++checked;
            }
        }
    }
    printf("%d,%d,%d,%d,%d,%d,%lld\n",p,best,bfull,br,bh,bi,checked);
    return 0;
}
int main(int argc,char **argv){
    int lo=argc>1?atoi(argv[1]):7,hi=argc>2?atoi(argv[2]):5000;
    if(lo<7 || lo>hi || hi>MAXP)return 1;
    for(int p=lo;p<=hi;p++)if(prime(p)&&one(p))return 1;
    return 0;
}
