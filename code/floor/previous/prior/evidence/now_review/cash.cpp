// Independent pullback calculation for the top label in now_map.
// Inputs and outputs are in 1e-8 units. Keep every savings knot.
#include <cstdint>
#include <iostream>
#include <vector>
#include <array>
#include <cassert>
using namespace std;
using Z=int64_t;
using I=__int128;
const Z D=100000000, U=10000000000000LL;
struct K {int to[2];Z r[2],pay[2];};
using Schedules=array<vector<Z>,4>;
// Child consumption ordinates c[q], cash abscissas a[q]+c[q] implicit.
Z lower(const vector<Z>& a,const vector<Z>& c,Z x,int& q) {
    while(q+1<int(a.size()) && a[q+1]+c[q+1]<=x)++q;
    Z h=x-c[q]-a[q];
    assert(h>=0);
    if(q+1==int(a.size()))return c[q]+h/100;
    Z dc=c[q+1]-c[q],da=a[q+1]-a[q];
    assert(dc>=0 && da>0 && h<dc+da);
    return Z((I(c[q])*(da+dc-h)+I(c[q+1])*h)/(da+dc));
}
int main() {
    int m,n,depth,start;
    cin>>m>>n>>depth>>start;
    assert(m>=2 && n>1 && depth>0 && start>0);
    vector<Z> a(n+1);
    for(int q=1;q<=n;++q){cin>>a[q];assert(a[q]>a[q-1] && a[q]<D*90000);}
    vector<K> env(m);
    for(auto& k:env){
        cin>>k.to[0]>>k.to[1]>>k.r[0]>>k.r[1]>>k.pay[0]>>k.pay[1];
        for(int j:{0,1}){
            assert(k.to[j]>=0 && k.to[j]<m);
            assert(k.r[j]>D && k.r[j]<2*D && k.pay[j]>0 && k.pay[j]<5*D);
        }
    }
    assert(cin && env[0].to[0]==0 && env[0].to[1]==0);
    vector<Schedules> f(m),next(m);
    for(int k=0;k<m;++k)for(int i=0;i<4;++i){
        f[k][i].resize(n+1);next[k][i].resize(n+1);
        for(int q=1;q<=n;++q) f[k][i][q]=a[q]/99;
    }
    // Directly combine each aggregate transition and conditional job pair.
    int den[4][2]={{5,4},{45,60},{4,3},{96,36}};
    int num[4][2]={{3,1},{2,1},{3,1},{7,1}};
    for(int step=0;step<start+depth;++step){
        int count=step<start?1:m;
        #pragma omp parallel for num_threads(4) if(count>1)
        for(int k=0;k<count;++k) for(int i=0;i<2;++i){
            int j=env[k].to[i];const auto& child=env[j];
            int p[4]={};
            for(int q=1;q<=n;++q){
                I weighted[2]={};
                for(int b=0;b<2;++b){
                    Z x=Z(I(child.r[b])*a[q]/D);
                    I c[2];
                    for(int e=0;e<2;++e){
                        int h=2*b+e;
                        Z y=lower(a,f[j][h],x+e*child.pay[b],p[h]);
                        assert(y>0);
                        c[e]=1+(I(U)*child.r[b]-1)/y;
                    }
                    for(int h=0;h<2;++h){
                        int t=2*i+h,u=num[t][b],v=den[t][b];
                        weighted[h]+=(i==b?7:1)*(1440/v)*(u*c[0]+(v-u)*c[1]);
                    }
                }
                for(int h=0;h<2;++h){
                    I c=I(11520)*100*D*U/(99*weighted[h]);
                    auto& row=next[k][2*i+h];
                    assert(c>=row[q-1] && c>0 && c<100000*D);
                    row[q]=Z(c);
                }
            }
        }
        f.swap(next);
        if(step+1==start)for(int k=1;k<m;++k) f[k]=f[0];
    }
    for(auto& c:f.back()){
        for(int q=0;q<=n;++q)cout<<a[q]+c[q]<<' '<<c[q]<<' ';
        cout<<'\n';
    }
}
