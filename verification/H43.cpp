// c++ -std=c++17 -O3 -Wall -Wextra H43.cpp -o /tmp/rs43
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdio>
#include <set>
#include <vector>
using namespace std;
constexpr int F=173,n=43,k=21,A=30,m=9,b=12,C=36,M=270;
constexpr int L=m*(b+1)*(b+1);
int mod(int a){ a%=F;return a<0?a+F:a;}
int mul(int a,int b){return a*b%F;}
int pw(int a,int j){int v=1;for(;j;j--)v=mul(v,a);return v;}
int inv(int a){assert(a>0);return pw(a,F-2);}
using msg=array<int,k+1>;
struct Poly{int c[C][M];};
struct Jets{int c[L];};
int col[b+1][3],y[C],z[C],wt[C],xs[n],ws[n],bc[M][M],order[C];
Poly basis[C];
Jets jet[C],mono[C];
int eval(const msg &a,int x){
 int v=0;for(int h=k;h>=0;--h)v=mod(v*x+a[h]);return v;
}
int key(int h,int u,int v){return (h*(b+1)+u)*(b+1)+v;}
vector<int> active;
void prepare(int w){
 active.clear();
 for(int j=0;j<C;j++){
  mono[j]={};
  for(int a=0;a<=y[j];a++) for(int v=0;v<=a && a+v<m;v++){
   int i=key(a+v,a-v+z[j],v);
   mono[j].c[i]=mul(mul(bc[y[j]][a],pw(w,y[j]-a)),bc[a][v]);
  }
 }
 for(int i=0;i<L;i++) for(int j=0;j<C;j++) if(mono[j].c[i]){
  for(int h=i;h<L;h+=(b+1)*(b+1))active.push_back(h);
  break;
 }
 sort(active.begin(),active.end());
 active.erase(unique(active.begin(),active.end()),active.end());
}
void local(const Poly &P,int x,Jets &out){
 out={};
 for(int j=0;j<C;j++){
  int t[m]={};
  for(int a=M-1;a>=0;a--){
   for(int h=m-1;h>0;h--)t[h]=(t[h]*x+t[h-1])%F;
   t[0]=(t[0]*x+P.c[j][a])%F;
  }
  for(int i:active) if(mono[j].c[i])
   for(int h=0, a=i; a<L;h++,a+=(b+1)*(b+1))
    out.c[a]=(out.c[a]+t[h]*mono[j].c[i])%F;
 }
}
Poly interpolate(){
 for(auto &a:basis)a={};
 int rank=0;
 for(int i=0;i<C;i++){ basis[i].c[i][0]=1;order[i]=wt[i]; }
 for(int a=0;a<n;a++){
  int x=xs[a];
  prepare(ws[a]);
  for(int i=0;i<C;i++)local(basis[i],x,jet[i]);
  for(int ii:active){
   int q=-1;
   for(int i=0;i<C;i++) if(order[i]<M && jet[i].c[ii] && (q<0||order[i]<order[q]))q=i;
   if(q<0) continue;
   rank++;
   int s=inv(jet[q].c[ii]);
   for(int i=0;i<C;i++) if(i!=q && order[i]<M && jet[i].c[ii]){
    int u=F-mul(s,jet[i].c[ii]);
    for(int j=0;j<C;j++)for(int h=0;h<=order[q]-wt[j];h++)
     basis[i].c[j][h]=(basis[i].c[j][h]+u*basis[q].c[j][h])%F;
    for(int j:active) jet[i].c[j]=(jet[i].c[j]+u*jet[q].c[j])%F;
   }
   ++order[q];if(order[q]==M)continue;
   for(int j=0;j<C;j++)for(int h=order[q]-wt[j];h>=0;--h){
    auto &v=basis[q].c[j];v[h]=mod((h?v[h-1]:0)-x*v[h]);
   }
   for(int j=L-1;j>=0;j--)jet[q].c[j]=j>=(b+1)*(b+1)?jet[q].c[j-(b+1)*(b+1)]:0;
  }
 }
 assert(rank<=n*113);
 int q=int(min_element(order,order+C)-order);
 Poly result=basis[q];
 int W=-1;
 for(int j=0;j<C;j++)for(int a=0;a<M;a++)if(result.c[j][a])W=max(W,wt[j]+a);
 assert(W>=0 && W<M && W<=order[q]);
 for(int a=0;a<n;a++){
  prepare(ws[a]);Jets r;local(result,xs[a],r);
  for(int u:r.c)assert(!u);
 }
 printf("H43 interpolation pivots %d weight %d\n",rank,W);
 return result;
}
int weight(const Poly &P){
 int w=-1;
 for(int i=0;i<C;i++)for(int a=0;a<M;a++)if(P.c[i][a])w=max(w,a+wt[i]);
 return w;
}
Poly derivative(const Poly &P,int s){
 Poly R={};
 for(int i=0;i<C;i++)if(s?z[i]:y[i]){
  int j=col[y[i]-(1-s)][z[i]-s];
  for(int a=0;a<M;a++)R.c[j][a]=mul(P.c[i][a],s?z[i]:y[i]);
 }
 return R;
}
int t[C][k+1];
int part(int a,int b0,int s){
 int Y[b+1],Z[3]={1,b0,mul(b0,b0)};
 Y[0]=1;for(int j=1;j<=b;j++)Y[j]=mul(Y[j-1],a);
 int val=0;
 for(int j=0;j<C;j++){
  int r=t[j][0];
  if(s==0)r=y[j]?mul(r,y[j]):0;
  if(s==1)r=z[j]?mul(r,z[j]):0;
  if(r)val+=mul(mul(r,Y[y[j]-(s==0)]),Z[z[j]-(s==1)]);
 }
 return val%F;
}
msg lift(int s,int a,int b0,int jac){
 msg q={};
 q[0]=a;if(s)q[1]=b0;
 int powers[b+1][k+1]={},dx[3][k+1]={},T[3][k+1]={};
 powers[0][0]=dx[0][0]=1;
 for(int h=0;h<=k-s;h++){
  for(int r=0;r<=(h>0);r++){
   for(int i=1;i<=b;i++){
    int v=0;for(int j=0;j<=h;j++)v+=q[j]*powers[i-1][h-j];
    powers[i][h]=v%F;
   }
   if(s){
    dx[1][h]=mul(h+1,q[h+1]);
    int v=0;for(int j=0;j<=h;j++)v+=dx[1][j]*dx[1][h-j];
    dx[2][h]=v%F;
   }
   for(int j=0;j<3;j++)T[j][h]=0;
   for(int i=0;i<C;i++){
    int v=0;for(int j=0;j<=h;j++)v+=t[i][j]*powers[y[i]][h-j];
    T[z[i]][h]=(T[z[i]][h]+v)%F;
   }
   int total=0;
   for(int j=0;j<3;j++)for(int i=0;i<=h;i++)total+=dx[j][i]*T[j][h-i];
   if(h && !r)q[h+s]=mul(mod(-total),inv(mul(s?h+1:1,jac)));
   else assert(total%F==0);
  }
 }
 return q;
}
set<msg> recover(Poly P){
 set<msg> out;
 int width=m;
 for(;;){
  Poly H=derivative(P,1);int s=1;
  if(weight(H)<0){H=derivative(P,0);s=0;}
  int W=weight(H);
  if(W<0)break;
  width=max(0,width-1);
  int off=max(0,W-width*A+1);
  int cnt=off<=F-n?off:W+1;
  assert(cnt<=90 && cnt==off);
  int anchors=0,nseed=0;
  for(int x=0;x<F && anchors<cnt;x++){
   if(off<=F-n && find(xs,xs+n,x)!=xs+n)continue;
   anchors++;
   for(int i=0;i<C;i++){
    for(int j=0;j<=k;j++)t[i][j]=0;
    for(int a=M-1;a>=0;--a){
     for(int j=k;j>0;--j)t[i][j]=(t[i][j]*x+t[i][j-1])%F;
     t[i][0]=(t[i][0]*x+P.c[i][a])%F;
    }
   }
   for(int a=0;a<F;a++)for(int b0=0;b0<(s?F:1);b0++){
    if(part(a,b0,-1))continue;
    int jac=part(a,b0,s);if(!jac)continue;
    nseed++;
    msg q=lift(s,a,b0,jac);
    int hits=0;for(int j=0;j<n;j++)hits+=(eval(q,xs[j]-x)==ws[j]);
    if(hits<A)continue;
    msg f={};
    for(int i=0;i<=k;i++)for(int j=i;j<=k;j++)
     f[i]=mod(f[i]+bc[j][i]*q[j]*pw(mod(-x),j-i));
    out.insert(f);
   }
  }
  assert(anchors==cnt);
  printf("layer %d weight %d contact %d anchors %d seeds %d\n",s,W,width,anchors,nseed);
  P=H;
 }
 return out;
}
int main(){
 int idx=0,sizes=0;
 for(int d=0;d<=b;d++)for(int v=0;v<=min(2,d);v++){
  wt[idx]=k*d-v;y[idx]=d-v;z[idx]=v;col[d-v][v]=idx++;
  sizes+=M-k*d+v;
 }
 assert(idx==C && sizes==4861 && A*A<k*n);
 for(int i=0;i<M;i++){
  bc[i][0]=1;
  for(int j=1;j<=i;j++)bc[i][j]=(bc[i-1][j]+bc[i-1][j-1])%F;
 }
 for(int i=0;i<n;i++)xs[i]=pw(16,i);
 assert(pw(16,n)==1 && set<int>(xs,xs+n).size()==n);
 msg f={},g={};
 for(int i=0;i<=k;i++)f[i]=mod(2*i*i+11*i+1);
 g[0]=1;
 for(int i=0;i<17;i++)for(int j=k;j>=0;j--)g[j]=mod((j?g[j-1]:0)-xs[i]*g[j]);
 for(int i=0;i<=k;i++)g[i]=mod(g[i]+f[i]);
 for(int i=0;i<n;i++)ws[i]=eval(i<30?f:g,xs[i]);
 auto out=recover(interpolate());
 printf("answers %zu\n",out.size());
 for(auto q:out){
  int hits=0;for(int i=0;i<n;i++)hits+=eval(q,xs[i])==ws[i];
  printf("hits %d coefficients",hits);for(int v:q)printf(" %d",v);puts("");
 }
 assert(out.size()==2&&out.count(f)&&out.count(g));
 // Reciprocal pair on the cyclotomic cycle, reduced at zeta=16.
 puts("H43 reciprocal control");
 for(int i=0;i<=k;i++) f[i]=mod(1+i*(k-i));
 g={};g[0]=1;
 auto factor=[&](int root){
  for(int j=k;j>=0;--j)g[j]=mod((j?g[j-1]:0)-root*g[j]);
 };
 for(int i=-8;i<=8;i++)factor(xs[(n+i)%n]);
 factor(1);
 for(int i=0;i<3;i++)factor(-1);
 for(int i=0;i<=k;i++)g[i]=mod(g[i]+f[i]);
 for(int i=0;i<=k;i++)assert(f[i]==f[k-i] && g[i]==g[k-i]);
 for(int i=0;i<n;i++){
  ws[i]=eval(i<22?f:g,xs[i]);
  assert((eval(g,xs[i])==eval(f,xs[i]))==(i<=8||i>=35));
 }
 out=recover(interpolate());
 assert(out.size()==2&&out.count(f)&&out.count(g));
 for(auto q:out){
  int hits=0;for(int i=0;i<n;i++)hits+=(eval(q,xs[i])==ws[i]);
  assert(hits==30);
  printf("reciprocal hits %d coefficients",hits);for(int v:q)printf(" %d",v);puts("");
 }
}
