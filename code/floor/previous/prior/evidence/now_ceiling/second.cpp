#include <iostream>
#include <algorithm>
#include <cassert>
#include <string>
#include <vector>
using namespace std;
using I=long long;
using W=__int128;
W read(){
  string s;cin>>s;assert(cin&&!s.empty());
  W t=0;for(char c:s)if(c!='-'){assert('0'<=c&&c<='9');t=t*10+c-'0';}return s[0]=='-'?-t:t;
}
W ab(W x){return x<0?-x:x;}
constexpr I H=1000000000000LL;
constexpr I S=10000000000000000LL;
constexpr int N=34;
struct Form{
  int m,n;
  W a[N][N]={};
  void load(){
     cin>>m>>n;assert(m>=0&&m<N&&n>=0&&n<N);
     for(int i=0;i<=m;i++)for(int j=0;j<=n;j++)a[i][j]=read();
  }
  // Horner evaluation of P(A+Bv) on one axis
  void move(int axis,I A,I B,I den){
     assert(abs(A)+B<=den&&B>=0);
     int w=axis?m:n,h=axis?n:m;
     for(int j=0;j<=w;j++){
       W r[N]={};int k=0;
       r[0]=axis?a[j][h]:a[h][j];
       for(int i=h-1;i>=0;i--){
           for(int p=++k;p>0;p--)r[p]=(A*r[p]+B*r[p-1])/den;
           r[0]=A*r[0]/den+(axis?a[j][i]:a[i][j]);
       }
       for(int i=0;i<=h;i++)(axis?a[j][i]:a[i][j])=r[i];
     }
  }
  W upper(W& dx,W& dy)const{
    W v=a[0][0];dx=dy=0;
    for(int i=0;i<=m;i++)for(int j=0;j<=n;j++)if(i||j){
      W u=ab(a[i][j]);
      v+=u;if(i)dx+=u;if(j)dy+=u;
    }
    return v;
  }
};
long long visits=0;int deepest=0;W largest=-1000*W(S);
void prove(const Form& a,const Form& b,int depth){
  visits++;deepest=max(deepest,depth);
  W dx,dy,tx,ty,p=a.upper(dx,dy),q=b.upper(tx,ty);
  if(min(p,q)<-S/100000){largest=max(largest,min(p,q));return;}
  assert(depth<34);
  int axis=(p<q)?dy>dx:ty>tx;
  for(int side:{-1,1}){
     Form l=a,h=b;
     l.move(axis,side,1,2);h.move(axis,side,1,2);
     prove(l,h,depth+1);
  }
}
Form g[2][2][2];
int main(){
  for(auto &r:g)for(auto &c:r)for(auto &f:c)f.load();
  for(int k=0;k<1468;k++){
     I x,y,s,t;int i;cin>>i>>x>>y>>s>>t;assert(i==k%2&&x<y&&s<t);
     int m;cin>>m;assert(0<=m&&m<N);
     W d[N]={};for(int j=0;j<=m;j++)d[j]=read();
     for(int j=0;j<2;j++){
        Form z[2]={g[i][j][0],g[i][j][1]};
        for(auto &f:z){
          assert(f.m>=m);
          for(int u=0;u<=m;u++)f.a[u][0]+=d[u];
          f.move(0,x+y,y-x,2*H);f.move(1,s+t,t-s,2*H);
        }
        prove(z[0],z[1],0);
     }
  }
  assert(largest<-S/100000);
  cout<<"visits "<<visits<<" max depth "<<deepest<<" margin in billionths "<<(I)(-largest/(S/1000000000))<<endl;
}
