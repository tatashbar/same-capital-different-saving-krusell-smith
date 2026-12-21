#include <array>
#include <algorithm>
#include <iostream>
#include <vector>
#include <cstdlib>
using namespace std;
using I=long long;
using Z=__int128;
using V=vector<I>;
constexpr I S=100000000,T=10000,F=S*T;
constexpr int W[4][4]={{6048,4032,360,1080},{448,9632,24,1416},
                        {1080,360,3360,6720},{105,1335,280,9800}};
void need(bool b){if(!b)abort();}
struct P{I x,y;};
struct Price{I r[2],y[2],pv[2][17][17];};
int main(){
 int N,D,G;cin>>N>>D>>G;need(N>=10&&N<=1000&&D==16&&G==7);
 V a(N);
 for(int i=0;i<N;i++){cin>>a[i];need((i?a[i]>a[i-1]:a[i]==0)&&a[i]<=400*S);}
 V c[4][17];
 for(auto& row:c)for(auto &v:row){
    v.resize(N);
    for(int i=0;i<N;i++){cin>>v[i];need(i?(v[i]>0&&v[i]<a[i]):v[i]==0);}
 }
 I H[2][17];
 for(auto &row:H)for(auto &v:row){cin>>v;need((v>200*S&&v<350*S));}
 Price p[8];
 for(auto &k:p){
    for(auto &v:k.r){cin>>v;need(v>S&&v<2*S);}
    for(auto &v:k.y){cin>>v;need(v>2*S&&v<3*S);}
    for(auto &z:k.pv)for(auto &b:z)for(auto &v:b){cin>>v;need(v==0||(v>200*S&&v<350*S));}
 }
 need(bool(cin));
 auto term=[&](V&v,I x,I r){
    int j=upper_bound(a.begin(),a.end(),x/T)-a.begin()-1;
    I y=v[j]*T,dx=x-a[j]*T;
    if(j==N-1)y+=dx/100;
    else {need(v[j+1]>=v[j]);y+=Z(dx)*(v[j+1]-v[j])/(a[j+1]-a[j]);}
    need(y>=10000000);
    return (Z(F)*T*r+y-1)/y;
 };
 I least=F; int failures=0;
 for(int h=0;h<4;h++)for(int i=1;i<N;i++){
  int z=h/2;
  I gap[17][2]={},slope[17][2]={};
  for(int u=0;u<=D;u++){
   I s=a[i]-c[h][u][i];
   vector<P> pts;
   for(auto &k:p){
    Z B[2][17];
    for(int j=0;j<2;j++){
     I r=k.r[j],x=Z(s)*r*T/S;
     for(int l=0;l<=D;l++)
      B[j][l]=W[h][j*2]*term(c[j*2][l],x,r)+W[h][j*2+1]*term(c[j*2+1][l],x+k.y[j]*T,r);
    }
    for(int b=0;b<=D;b++)for(int g=0;g<=D;g++){
       if(!k.pv[z][b][g])continue;
       Z den=99*(B[0][b]+B[1][g]);need(den>0);
       Z val=Z(100)*11520*F*F/den;need(val>0&&val<500*F);
       pts.push_back({k.pv[z][b][g],I(val)});
    }
   }
   // The hull proposes a slope. The actual test uses every vertex.
   sort(pts.begin(),pts.end(),[](P a,P b){return a.x!=b.x?a.x<b.x:a.y<b.y;});
   vector<P> v;
   for(P r:pts){
     if(v.size()&&v.back().x==r.x)continue;
     while(v.size()>=2){
       P f=v[v.size()-2],g=v.back();
       if(Z(g.y-f.y)*(r.x-g.x)<Z(r.y-g.y)*(g.x-f.x))break;
       v.pop_back();
     }
     v.push_back(r);
   }
   need(v.size()>=2);
   auto at=[&](I x){
     int j=1;while(j+1<(int)v.size()&&v[j].x<x)j++;
     P l=v[j-1],r=v[j];
     return I(l.y+Z(r.y-l.y)*(x-l.x)/(r.x-l.x));
   };
   for(int t=max(0,u-1);t<=min(D-1,u);t++){
      I l=H[z][t],r=H[z][t+1];need(r>l);
      I b=max(I(0),I(Z(at(r)-at(l))*S/(r-l)));need(b<F);
      I margin=F;
      for(P pt:pts){
        Z raw=Z(pt.y-c[h][u][i]*T)*S-Z(b)*(pt.x-H[z][u]);
        margin=min(margin,I(raw/S-(raw<0)));
      }
      gap[t][u-t]=margin;slope[t][u-t]=b;
   }
  }
  for(int t=0;t<D;t++){
    I loss=(Z(max(I(0),slope[t][1]-slope[t][0]))*(H[z][t+1]-H[z][t])+4*S-1)/(4*S);
    I slack=min(gap[t][0],gap[t][1])-loss;
    least=min(least,slack);
    if(slack<0&&failures++<100000)cout<<"failure "<<h<<" "<<i<<" "<<t<<" "<<slack<<" loss "<<loss<<endl;
  }
 }
 cout<<"minimum slack (1e-12) "<<least<<" failures "<<failures<<endl;
 return failures!=0;
}
