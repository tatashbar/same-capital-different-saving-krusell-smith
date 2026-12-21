#include <array>
#include <iostream>
#include <algorithm>
using namespace std;
using I=long long;using W=__int128;
constexpr int M=4000,R=9,N=2*R*(M+1);
struct edge{int v,w;};
struct node{edge z[4];I g;};
node T[N];
I lambda0[N],a[N],b[N];
constexpr I old[2][2]={{57225986,19073033},{66715979,19830539}};
constexpr I base[2][2]={{57469572,19129719},{67000266,19889494}};
constexpr I fresh[2][2]={{59876974,20055996},{69813095,20853165}};
constexpr I clips[2][2]={{79,18},{157,27}};
int main(){
 for(I &l:lambda0) {
   I p,q,t; cin>>l>>p>>q>>t; if(!cin||l<0||l>100000)abort();
 }
 for(int s=0;s<N;s++){
    int k=s%(M+1),i=(s/(M+1))%2,age=s/(M+1)/2;
    int u=k*(965-2*i)+(1-i)*35*M,lo=u/1000,rem=u%1000;
    W num=0;
    for(int j=0;j<2;j++)for(int d=0;d<2;d++){
        int e=j==i?min(R-1,age+1):0;
        int v=(2*e+j)*(M+1)+lo+(d&&rem);
        int w=(i==j?7:1)*(d?rem:1000-rem);
        if(v>=N)abort();
        T[s].z[2*j+d]={v,w};
        int t=4000+3*((i?7:1)-8*j);
        I l=lambda0[s],u=min(l,1000*lambda0[v]/clips[i][j]);
        num+=W(w)*t*t*10000*(l*(base[i][j]-old[i][j])+u*(fresh[i][j]-base[i][j]));
    }
    T[s].g=num/(W(8000)*4000*4000*511036);
 }
 for(int r=0;r<=500;r++){
    I low=1LL<<60,high=0;
    for(int s=0;s<N;s++){
       I v=0;
       for(auto e:T[s].z)v+=a[e.v]*e.w;
       b[s]=T[s].g+v/8000;
       low=min(low,b[s]-a[s]);
       high=max(high,b[s]-a[s]);
    }
    if(r==500)cout<<low<<" "<<high<<endl;
    copy(b,b+N,a);
 }
}
