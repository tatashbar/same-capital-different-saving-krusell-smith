// Exact one-sided cash MPC and employment ratio bounds for log utility.
// All monetary quantities in units of 1e-8. Compile via check.py.
#include <algorithm>
#include <array>
#include <iostream>
#include <vector>
#include <cstdlib>
using namespace std;
using I=long long; using W=__int128;
constexpr I S=100000000, INF=1000000000000000000LL;
constexpr int P[4][4]={{6048,4032,360,1080},{448,9632,24,1416},{1080,360,3360,6720},{105,1335,280,9800}};
using A=array<I,4>;
#define need(t) do{if(!(t)){cerr<<"check line "<<__LINE__<<endl;abort();}}while(0)
I dn(W a, W b){ need(a>=0&&b>0); W q=a/b; need(q<=INF);return (I)q; }
I up(W a, W b){ return dn(a+b-1,b); }
I xlo(I r,I a,I y=0){return dn(W(r)*a,S)+y;}
I xhi(I r,I a,I y=0){return up(W(r)*a,S)+y;}
struct Curve{
 vector<I> x,y;
 I lower(I t)const{
   int k=upper_bound(x.begin(),x.end(),t)-x.begin()-1;
   need(k>=0);
   if(k+1==int(x.size()))return y[k]+(t-x[k])/100;
   return y[k]+dn(W(y[k+1]-y[k])*(t-x[k]),x[k+1]-x[k]);
 }
} L[4];
struct Price{ I rl,rh,yl,yh; };
vector<array<Price,2>> bounds;
vector<I> savings,grid;
int ix(I x){need(x>=0);return upper_bound(grid.begin(),grid.end(),x)-grid.begin()-1;}
struct Ordinates{
 vector<A> w;
 I upper(int v,I t)const{
    int lo=0,hi=int(w.size());
    while(hi-lo>1){
      int k=(lo+hi)/2;
      if(savings[k]+w[k][v]<=t)lo=k;else hi=k;
    }
    I val=t-savings[lo];
    if(hi<int(w.size()))val=min(val,w[hi][v]);
    return val;
 }
};
// Upper-ordinate argument as in ks_path/price/upper.cpp, with a ceiling
// on NEXT stock. For lower ceilings use exactly one pass, descending.
vector<Ordinates> U;
void upper_tables(int m){
 for(int i=0;i<=3000;i++)savings.push_back(i*S/500);
 for(int i=601;i<=2000;i++)savings.push_back(i*S/100);
 for(int i=401;i<=2000;i++)savings.push_back(i*S/20);
 for(int i=1001;i<=6000;i++)savings.push_back(i*S/10);
 int n=savings.size();
 Ordinates last;last.w.resize(n);for(int k=1;k<n;k++)last.w[k].fill(100000*S);
 U.resize(m);
 for(int h=m-1;h>=0;h--){
    for(int t=0;t<(h==m-1?600:1);t++){
        Ordinates next;next.w.resize(n);
        for(int k=1;k<n;k++){
           I terms[4];
           for(int j=0;j<4;j++){
               Price z=bounds[h][j/2];I r=z.rl;
               I cash=xhi(r,savings[k],j%2*z.yh);
               need(cash<=100000*S);
               I c=last.upper(j,cash);need(c>0);
               terms[j]=dn(W(S)*1000*r,c);
           }
           for(int v=0;v<4;v++){
               W den=0;
               for(int j=0;j<4;j++)den+=W(P[v][j])*terms[j];
               I val=up(W(100)*11520*S*S*1000,99*den);
               next.w[k][v]=min(last.w[k][v],val);
               need(next.w[k][v]>=next.w[k-1][v]);
           }
        }
        last.w.swap(next.w);
    }
    U[h]=last;
 }
}
// H_q(a,b) rounded down. q is the probability of a.
I H(I q,I a,I b){
  return dn(W(S)*a*b,W(q)*b+W(S-q)*a);
}
struct Cell{
 I s,ql,qh;
 int is,child[4];
};
Cell setup(int h,int v,I x){
  Cell T{};
  I s=x-U[h].upper(v,x), sm=x-L[v].lower(x);
  T.s=s;T.is=ix(s);
  need(sm>=s);
  if(s==0)return T;
  W lo[2]={},hi[2]={};
  for(int j=0;j<4;j++){
    int i=j/2;
    Price z=bounds[h][i];
    I xl=xlo(z.rl,s,j%2*z.yl),xh=xhi(z.rh,sm,j%2*z.yh);
    T.child[j]=ix(xl);
    I l=L[j].lower(xl),u=U.back().upper(j,xh);
    need(l>0&&u>=l);
    lo[i]+=W(P[v][j])*dn(W(S)*z.rl,u);
    hi[i]+=W(P[v][j])*up(W(S)*z.rh,l);
  }
  T.ql=dn(S*lo[0],lo[0]+hi[1]); T.qh=up(S*hi[0],hi[0]+lo[1]);return T;
}
I ptilt(int v,int i,I d){
 if(d==INF)return S;
 I a=P[v][2*i],b=P[v][2*i+1];
 return up(W(S)*a*(S+d),W(a)*(S+d)+W(b)*S);
}
I pass(const Cell &t,int h,int v,const vector<A> &child,const vector<A> &D){
 I s=t.s;
 if(s==0)return 0;
 I z[2];
 for(int i=0;i<2;i++){
    Price p=bounds[h][i];
    I c0=s+dn(W(S)*child[t.child[2*i]][2*i],p.rh);
    I c1=s+dn(W(S)*(p.yl+child[t.child[2*i+1]][2*i+1]),p.rh);
    I q=c0<=c1?ptilt(v,i,D[t.is][i]):dn(W(S)*P[v][2*i],P[v][2*i]+P[v][2*i+1]);
    z[i]=H(q,c0,c1);
 }
 return H(z[0]<=z[1]?t.qh:t.ql,z[0],z[1])-s;
}
I ratio(int i,int j,I d){
 I a=P[2*i][2*j],b=P[2*i+1][2*j],m=a+P[2*i][2*j+1];
 need(m==b+P[2*i+1][2*j+1]&&a>b);
 if(d==INF)return up(W(S)*(a-b),b);
 return up(W(S)*(a-b)*d,W(m)*S+W(b)*d);
}
int main(){
 for(auto &l:L){
   int n;cin>>n;need(n>=1);l.x.resize(n);l.y.resize(n);
   for(int k=0;k<n;k++){
       cin>>l.x[k]>>l.y[k];
       need(k? l.x[k]>l.x[k-1]&&l.y[k]>l.y[k-1]: l.x[k]==0&&l.y[k]==0);
   }
 }
 int m; cin>>m;need(m>0);bounds.resize(m);
 for(auto &row:bounds)for(auto &z:row){
   cin>>z.rl>>z.rh>>z.yl>>z.yh;
   need(S<z.rl&&z.rl<=z.rh&&z.rh<102*S/100&&z.yl>2*S&&z.yl<=z.yh&&z.yh<3*S);
 }
 need(bool(cin));upper_tables(m);
 for(int i=0;i<=2500;i++)grid.push_back(i*S/50);
 for(int i=501;i<=2000;i++)grid.push_back(i*S/10);
 for(int i=401;i<=1000;i++)grid.push_back(i*S/2);
 int n=grid.size();
 vector<vector<array<Cell,4>>> T(m);
 vector<vector<A>> B(m,vector<A>(n)),N=B;
 vector<A> D(n),Dnext(n),cap(n),idx(n),mincash(n);
 for(int h=0;h<m;h++){
    T[h].resize(n);
    for(int k=0;k<n;k++)for(int v=0;v<4;v++)T[h][k][v]=setup(h,v,grid[k]);
 }
 for(int k=0;k<n;k++)for(int i=0;i<2;i++){
     I x=xlo(bounds.back()[i].rl,grid[k]); mincash[k][i]=x;
     idx[k][i]=ix(x);idx[k][i+2]=ix(x-U.back().upper(2*i,x));
     cap[k][i]=D[k][i]=INF;
     if(k>0&&k+1<n){
        I x1=xhi(bounds.front()[i].rh,grid[k+1],bounds.back()[i].yh);
        cap[k][i]=up(W(S)*U.back().upper(2*i+1,x1),L[2*i].lower(x))-S;
        need(cap[k][i]>=0);
     }
 }
 constexpr int STEPS=420;
 for(int t=0;t<STEPS;t++){
    for(int i=0;i<2;i++){
       I tail=0;
       for(int k=n-1;k>0;k--){
          auto &dd=D[idx[k][i+2]];
          I r=max(ratio(i,0,dd[0]),ratio(i,1,dd[1]));
          I x=mincash[k][i],b=B.back()[idx[k][i]][2*i+1];
          I z=up(W(S+r)*bounds.back()[i].yh,x+b)+r;
          tail=max(tail,min(z,cap[k][i]));
          Dnext[k][i]=min(D[k][i],tail);
       }
       Dnext[0][i]=INF;
    }
    for(int h=0;h<m;h++){
       const auto &child=B[min(h+1,m-1)];
       for(int k=0;k<n;k++)for(int v=0;v<4;v++){
          I q=pass(T[h][k][v],h,v,child,D);
          if(h>0)q=min(q,N[h-1][k][v]);
          if(k>0)q=max(q,N[h][k-1][v]);
          N[h][k][v]=max(q,B[h][k][v]);
       }
    }
    B.swap(N);D.swap(Dnext);
 }
 cout<<"Cash MPC upper bounds in millionths. Columns B0 B1 G0 G1. Ratio excesses in millionths.\n";
 for(I a:{1,2,3,5,7,8,10,12,15,18,20,25,30,35,40,50,60,80,100,150,200,300,400}){
     cout<<a;
     for(int v=0;v<4;v++){
        int i=v/2;
        I xl=xlo(bounds.back()[i].rl,a*S,(v%2)*bounds.front()[i].yl);
        I b=B.back()[ix(xl)][v];
        I u=U.back().upper(v,xl);
        cout<<' '<<up(W(1000000)*u,xl+b);
     }
     for(int i=0;i<2;i++)cout<<' '<<up(D[ix(a*S)][i],100);
     cout<<'\n';
 }
}
