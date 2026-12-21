// Reverse Euler. Scale S in money. Integer outward rounding with 128-bit products.
#include <bits/stdc++.h>
using namespace std;
using I=long long; using W=__int128;
constexpr I S=100000000,N=4000,RD=1000000;
constexpr I P[4][4]={{6048,4032,360,1080},{448,9632,24,1416},{1080,360,3360,6720},{105,1335,280,9800}};
I fl(W n,W d){assert(d>0); W v=n/d-(n%d<0); assert(v>=-W(1e17)&&v<=W(1e17));return v;}
I ce(W n,W d){return -fl(-n,d);}
struct B{I l,h;};
struct Curve{
 I r,y,t,z; vector<I>X,C,M,D;
 void read(){
  cin>>r>>y>>t>>z;assert(S<t&&t<=r&&r<2*S&&0<=y&&z>=y&&z<=3*S);
  int n;cin>>n;X.resize(n);C.resize(n);assert(n>1);
  for(int i=0;i<n;i++){cin>>X[i]>>C[i];assert(!i||X[i]>X[i-1]);}
  assert(!X[0]&&!C[0]);
  cin>>n;M.resize(n);D.resize(n);assert(n>0);
  for(int i=0;i<n;i++){cin>>M[i]>>D[i];assert(M[i]>0&&D[i]>=0);}
  assert(cin);
 }
 B bounds(I a,I b,bool last)const{
  I x=fl(W(r)*a,S)+y;
  size_t j=upper_bound(X.begin(),X.end(),x)-X.begin()-1;
  I d=(j+1==X.size()? fl(x-X[j],100):fl(W(x-X[j])*(C[j+1]-C[j]),X[j+1]-X[j]));
  I l=fl(W(C[j]+d)*100*S,99*r);
  x=ce(W(t)*b,S)+z;
  I u=ce(W(b),99)+6*S; // budget from upper/PROOF
  if(!last){
    I v=x;
    for(size_t m=0;m<M.size();m++)v=min(v,D[m]+ce(W(M[m])*x,S));
    u=min(u,ce(W(v)*100*S,99*t));
  }
  assert(l>=0&&u>=l&&u<=30*S);return {l,u};
 }
};
using Pair=array<B,2>;
vector<Pair> poly(B a,B b,I top){
 // 0<=x<=y<=top*x if a ratio is available. Intersections are kept as intervals.
 vector<Pair> z;
 auto candidate=[&](B x,B y){
  if(x.h<a.l||x.l>a.h||y.h<b.l||y.l>b.h||x.l>y.h)return;
  if(top&&W(y.l)*RD>W(top)*x.h)return;
  z.push_back({x,y});
 };
 for(I x:{a.l,a.h}) {
   for(I y:{b.l,b.h})candidate({x,x},{y,y});
   candidate({x,x},{x,x});
   if(top)candidate({x,x},{fl(W(x)*top,RD),ce(W(x)*top,RD)});
 }
 for(I y:{b.l,b.h}){
   candidate({y,y},{y,y});
   if(top)candidate({fl(W(y)*RD,top),ce(W(y)*RD,top)},{y,y});
 }
 assert(!z.empty());return z;
}
using Row=array<I,4>;
Row gap(const array<B,4>&x,const array<I,2>&ratio){
 vector<Pair> A=poly(x[0],x[1],ratio[0]),Bv=poly(x[2],x[3],ratio[1]);
 Row ret{};const W T=W(S)*S*S;
 for(auto a:A)for(auto b:Bv){
   B v[4]={a[0],a[1],b[0],b[1]};W inv[4]={};bool zero=false;
   for(int j=0;j<4;j++){
     if(!v[j].l)zero=true;
     else inv[j]=(T+v[j].l-1)/v[j].l;
   }
   for(int i=0;i<4;i++){
     W h=0,n=0;for(int j=0;j<4;j++){h+=inv[j]*P[i][j];n+=W(v[j].h)*P[i][j];}
     ret[i]=max(ret[i],ce(n,11520)-(zero?0:fl(11520*T,h)));
   }
 }
 return ret;
}
int main(){
 map<I,array<I,2>> slopes;slopes[0]={0,0};int len;cin>>len;
 while(len--){I x,l,r;cin>>x>>l>>r;slopes[x*S]={l+RD,r+RD};}
 vector<I> grid;
 for(I i=0;i<N;i++)grid.push_back(i*S/200);
 for(I i=20*20;i<100*20;i++)grid.push_back(i*S/20);
 for(I i=100*4;i<400*4;i++)grid.push_back(i*S/4);
 for(I i=400;i<=1000;i++)grid.push_back(i*S);
 assert(grid[N]==20*S);
 I g[2]={};
 cout<<"Lower stock knot, upper stock knot (x10), B and G loss in millionths, price of mean saving (x1e5) by regime\n";
 for(int l=36;l<=50;l++){
  I h,k;cin>>h>>k;assert(h==l);
  Curve c[4];I mass[4][N+1];
  for(int i=0;i<4;i++){
    I old=0;
    for(int n=0;n<=N;n++){I w=S;if(n<N)cin>>w;assert(old<=w&&w<=S);mass[i][n]=w-old;old=w;}
    c[i].read();
  }
  vector<Row> loss;
  for(int n=0;n<int(grid.size());n++){
    bool last=n+1==int(grid.size());I a=grid[n],b=last?a:grid[n+1];
    array<B,4> box;
    for(int i=0;i<4;i++)box[i]=c[i].bounds(a,b,last);
    loss.push_back(gap(box,last?array<I,2>{0,0}:prev(slopes.upper_bound(a))->second));
  }
  array<pair<I,I>,2> best;best.fill({10*S,-1});
  for(I slope=0;slope<=150;slope++){
    I bound[4]={};
    for(int i=0;i<4;i++){
     I now=-100*S;W sum=0;
     for(int n=int(grid.size())-1;n>=0;n--){
       now=max(now,loss[n][i]-fl(W(slope)*grid[n],100000));
       if(n<=N)sum+=W(now)*mass[i][n];
     }
     bound[i]=ce(sum,S);
    }
    for(int j=0;j<2;j++){
      I m=j?4:10;
      I u=ce(m*bound[2*j]+(100-m)*bound[2*j+1],100)+ce(W(slope)*k,100000);
      best[j]=min(best[j],make_pair(u,slope));
    }
  }
  cout<<l<<" "<<k/(S/10);
  for(int i=0;i<2;i++){I v=ce(best[i].first,S/1000000);cout<<" "<<v;g[i]=max(g[i],v);}
  cout<<" "<<best[0].second<<" "<<best[1].second<<"\n";
 }
 assert(cin);cout<<"Uniform B G in millionths "<<g[0]<<" "<<g[1]<<"\n";
}
