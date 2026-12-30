// Complete list recovery at distinct sites in prime fields. See decoder5.md.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <set>
#include <stdexcept>
#include <vector>
using namespace std;
using U = uint32_t;
using W = uint64_t;
static constexpr int MAXN = 512;
using Row = array<U,MAXN>;
static void need(bool ok) { if (!ok) throw invalid_argument("invalid input or violated invariant"); }

struct Solver {
    int n,k,A,e;
    U q,reciprocal;
    inline U fast(U x) const {
        U y=x-q*U((W(x)*reciprocal)>>32);
        return y>=q?y-q:y;
    }
    Row X{},Y{};
    W nodes=0,pencils=0,ratios=0,unbalanced=0,verifications=0;
    vector<Row> lo,hi;
    set<vector<U>> answers;
    int offset=0;
    int pos[MAXN+1]{}, deadline[MAXN+1]{};
    vector<U> inverse;
    U sub(U a,U b) const {return a>=b?a-b:a+q-b;}
    U add(U a,U b) const {return a+b>=q?a+b-q:a+b;}
    U mul(U a,U b) const {return U((W(a)*b)%q);}
    U inv(U a) const {
        need(a!=0);
        if (!inverse.empty()) return inverse[a];
        U v=1;
        for (U j=q-2;j;j>>=1,a=mul(a,a)) if (j&1U) v=mul(v,a);
        return v;
    }
    int index(int j) const {int a=j+offset;return a>=n?a-n:a;}
    void output(const Row &u,const Row &v,U c,U d){
        ++verifications;
        vector<U> f(k+1),b(k+2);
        b[0]=1;
        int hits=0;
        for(int j=0;j<n && hits<=k;j++){
            if(mul(c,u[j])==mul(d,v[j]))continue;
            U a=X[index(j)],g=0,w=1;
            for(int r=hits-1;r>=0;r--)g=add(mul(g,a),f[r]);
            for(int r=hits-1;r>=0;r--)w=add(mul(w,a),b[r]);
            U r=mul(sub(Y[index(j)],g),inv(w));
            for(int i=0;i<=hits;i++) f[i]=add(f[i],mul(r,b[i]));
            for(int i=hits+1;i>=0;i--) b[i]=sub(i?b[i-1]:0,mul(a,b[i]));
            ++hits;
        }
        need(hits==k+1);
        int t=0;
        for(int j=0;j<n;j++){
            U v0=0;
            for(int i=k;i>=0;i--)v0=add(mul(v0,X[j]),f[i]);
            t+=v0==Y[j];
        }
        need(t>=A);
        answers.insert(f);
    }
    // At equal degree e, the surviving exact-e locator has a unique
    // projective direction determined by its next error position.
    template<bool Small>
    inline bool match(U x,U y,U a,U b) const {
        if constexpr(Small) return fast(x*b + q*q-y*a)==0;
        return mul(x,b)==mul(y,a);
    }
    template<bool Small>
    void visit(int l,int start,int a,int b){
        ++nodes;
        const Row &u=lo[l],&v=hi[l];
        if(a>e || b>e){
            ++unbalanced;
            if(min(a,b)>e) return;
            const Row &w=a<=e?u:v;
            int roots=0;
            for(int j=0;j<n;j++)roots+=(w[j]==0);
            if(roots==min(a,b))output(w,w,1,0);
            return;
        }
        if(a==e && b==e){
            ++pencils;
            if(l==e){ // dimension k+1 equal to A
                output(u,v,1,0);
                return;
            }
            int end=deadline[l+1];
            for(int z=start;z<=end;z++){
                U x=u[z],y=v[z];
                ++ratios;
                int r=l+1;
                for(int j=z+1;r<e && j<=deadline[r+1];j++){
                    r+=match<Small>(x,y,u[j],v[j]);
                }
                if(r==e)output(u,v,y,x);
            }
            return;
        }
        need(l<e);
        for(int z=start;z<=deadline[l+1];z++){
            bool swaprows=u[z]==0 || (v[z]!=0 && b<a);
            const auto &pivot=swaprows?v:u;
            const auto &other=swaprows?u:v;
            U factor=mul(other[z],inv(pivot[z]));
            U at=pos[z];
            Row &l1=lo[l+1],&l2=hi[l+1];
            // A balanced final pair is only needed through its last
            // possible next positions. Materialize the rest on demand.
            int finish=(l+2==2*e+k+1-n && (swaprows?b:a)==e-1);
            int prefix=finish ? min(n,deadline[min(e,l+4)]+1) : n;
            int first=finish ? z+1 : 0;
            for(int j=first;j<prefix;j++){
                U scale=sub(pos[j],at);
                if constexpr(Small){
                    l1[j]=fast(scale*pivot[j]);
                    l2[j]=fast(other[j]+q*q-factor*pivot[j]);
                }else{
                    l1[j]=mul(scale,pivot[j]);
                    l2[j]=sub(other[j],mul(factor,pivot[j]));
                }
            }
            if(!finish)visit<Small>(l+1,z+1,(swaprows?b:a)+1,swaprows?a:b);
            else{
                ++nodes;
                ++pencils;
                bool loaded=false;
                for(int j=z+1;j<=deadline[l+2];j++){
                    U x=l1[j],y=l2[j];
                    ++ratios;
                    int r=l+2;
                    for(int i=j+1;i<prefix && r<e && i<=deadline[r+1];i++)
                        r+=match<Small>(x,y,l1[i],l2[i]);
                    if(r<e && deadline[r+1]<prefix)continue;
                    if(!loaded){
                        for(int i=0;i<n;i++)if(i<first||i>=prefix){
                            l1[i]=mul(sub(pos[i],at),pivot[i]);
                            l2[i]=sub(other[i],mul(factor,pivot[i]));
                        }
                        loaded=true;
                    }
                    for(int i=prefix;r<e && i<=deadline[r+1];i++)
                        r+=match<Small>(x,y,l1[i],l2[i]);
                    if(r==e)output(l1,l2,y,x);
                }
            }
        }
    }
    void solve(){
        need(q>=2 && q<=2147483647 && k>=0 && k<A && A<=n && n<=MAXN);
        for(U d=2;W(d)*d<=q;d++)need(q%d);
        for(int i=0;i<n;i++)need(X[i]<q&&Y[i]<q);
        need(int(set<U>(X.begin(),X.begin()+n).size())==n);
        if(q<=65536){
            inverse.resize(q);
            inverse[1]=1;
            for(U i=2;i<q;i++)inverse[i]=q-mul(q/i,inverse[q%i]);
        }
        reciprocal=U((W(1)<<32)/q);
        e=n-A;
        lo.resize(e+1);hi.resize(e+1);
        Row u{},v{},g{},h{};
        int a=0,b=-k;
        for(int i=0;i<n;i++){
            u[i]=1; g[i]=sub(0,Y[i]);h[i]=1;
        }
        for(int z=0;z<n;z++){
            if(g[z]==0 || (h[z]!=0 && b<a)){
                swap(g,h);swap(u,v);swap(a,b);
            }
            U f=mul(h[z],inv(g[z]));
            for(int j=0;j<n;j++){
                v[j]=sub(v[j],mul(f,u[j]));
                h[j]=sub(h[j],mul(f,g[j]));
                U w=sub(X[j],X[z]);
                u[j]=mul(u[j],w);g[j]=mul(g[j],w);
            }
            ++a;
        }
        need(a+b==n-k);
        for(int j=1;j<=e;j++)deadline[j]=(j-1)*n/e;
        for(offset=0;offset<n;offset++){
            for(int j=0;j<n;j++){
                pos[j]=int(X[index(j)]);
                lo[0][j]=u[index(j)];
                hi[0][j]=v[index(j)];
            }
            if(q<=32768)visit<true>(0,0,a,b);
            else visit<false>(0,0,a,b);
            if(max(a,b)>e || e==0) break;
        }
    }
};
int main(){
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    try{
        for(;;){
            Solver s;
            if(!(cin>>s.n))return cin.eof()?0:2;
            need(s.n>=1 && s.n<=MAXN);
            need(bool(cin>>s.k>>s.A>>s.q));
            for(int j=0;j<s.n;j++)need(bool(cin>>s.X[j]));
            for(int j=0;j<s.n;j++)need(bool(cin>>s.Y[j]));
            s.solve();
            cout<<s.answers.size()<<" "<<s.nodes<<" "<<s.pencils<<" "<<s.ratios<<" "<<s.unbalanced<<" "<<s.verifications<<"\n";
            for(const auto &f:s.answers){
                for(auto v:f)cout<<v<<" ";
                cout<<"\n";
            }
            cout.flush();
        }
    }catch(const exception& ex){cerr<<ex.what()<<"\n";return 2;}
}
