#include <bits/stdc++.h>
using namespace std;
using I=long long;using W=__int128;
constexpr I S=100000000,B=100000000000LL;
constexpr I wt[4][4]={{6048,4032,360,1080},{448,9632,24,1416},{1080,360,3360,6720},{105,1335,280,9800}};
I divq(W a,I b){assert(a>=0&&b>0);W z=a/b;assert(z<10000*S);return I(z);}
struct Pt{I x,y,u;};
struct Curve{
 vector<Pt> v;
 pair<I,I> get(I x,int& j)const{
  while(j+1<(int)v.size() && v[j+1].x<=x)++j;
  auto p=v[j];assert(p.x<=x);
  if(j+1==int(v.size()))return {p.y+(x-p.x)/100,p.u};
  auto q=v[j+1]; I w=q.x-p.x;
  return {divq(W(q.x-x)*p.y+W(x-p.x)*q.y,w),divq(W(q.x-x)*p.u+W(x-p.x)*q.u,w)};
 }
 void add(I s,I y,I u){
  auto x=s+y;
  auto q=v.back();
  if(q.x>=x||q.y>y||q.y+(x-q.x)<y||100*(y-q.y)<x-q.x)return;
  assert(y>0&&u>=0&&u<=S);
  v.push_back({x,y,u});
 }
 void correct(){
  for(int i=int(v.size())-1;i>0;--i){
   auto &p=v[i]; if(!p.u) continue;
   I best=0;
   for(int j=i-1;j>=0;--j){
    auto q=v[j]; if(q.x+q.u>p.x)continue;
    I l=p.x-q.x;I z=l-p.y+q.y; assert(z>0);
    best=divq(W(p.u)*z,l+max(I(0),p.u-q.u));
    break;
   }
   p.u=best;
  }
 }
};
struct Row{int o;I w,r[2],y[2];};
int main(){
 int N,J,H;
 cin>>N>>J>>H;assert(N==151&&H>=1);
 I same,sw,dd;cin>>same>>sw>>dd;assert(same+sw<10000&&dd>0);
 vector<I>grid(J);for(auto &a:grid){cin>>a;assert(a>0&&a<500*S);}
 vector<array<Curve,4>> cur(N),nxt(N);
 for(auto&r:cur)for(auto&t:r){
  int n;cin>>n;assert(n>1);
  t.v.resize(n);
  for(auto&p:t.v){cin>>p.x>>p.y;p.u=0;}
 }
 vector<array<array<Row,2>,2>>info(N);
 for(auto&t:info)for(auto&z:t)for(auto&r:z){
  cin>>r.o>>r.w>>r.r[0]>>r.r[1]>>r.y[0]>>r.y[1];
  assert(cin&&r.o>=0&&r.o+1<N&&r.w>=0&&r.w<=S);
 }
 for(int h=1;h<=H;h++){
 #pragma omp parallel for schedule(static)
 for(int m=0;m<N;m++)for(int j=0;j<2;j++){
  auto &tbl=info[m][j];
  for(int v=2*j;v<=2*j+1;v++){nxt[m][v].v.clear();nxt[m][v].v.push_back({0,0,0});}
  int idx[2][2][4]={};
  for(I a:grid){
   I lo[2],up[2]={S,S};
   for(int d=0;d<2;d++){
    auto &r=tbl[d];
    W den[2][2][2]={};
    for(int w=0;w<4;w++){
     I R=r.r[w/2];
     I cash=divq(W(R)*a,S)+(w%2)*r.y[w/2];
     auto [vl,vlift]=cur[r.o][w].get(cash,idx[d][0][w]);
     auto [vr,vrift]=cur[r.o+1][w].get(cash,idx[d][1][w]);
     I bottom=divq(W(S-r.w)*vl+W(r.w)*vr,S);
     I top=bottom+divq(W(S-r.w)*vlift+W(r.w)*vrift,S);
     assert(top>=bottom&&bottom>0);
     for(int e=0;e<2;e++){
      I val=e?top:bottom;
      W z=(W(B)*R+val-1)/val;
      for(int k=0;k<2;k++)den[k][w/2][e]+=wt[2*j+k][w]*z;
     }
    }
    for(int k=0;k<2;k++)for(int b=0;b<=(h>1);b++)for(int g=0;g<=(h>1);g++){
     W v=den[k][0][b]+den[k][1][g];
     I h0=I(W(100)*11520*B*S/(99*v));assert(h0>0&&h0<1000*S);
     if(!d&&!b&&!g){lo[k]=h0;continue;}
     I cost=(j==0?b:g)*same+(j==0?g:b)*sw+d*dd;
     up[k]=min(up[k],divq(W(10000)*max(I(0),h0-lo[k]),cost));
    }
   }
   for(int k=0;k<2;k++)nxt[m][2*j+k].add(a,lo[k],up[k]);
  }
  for(int k=0;k<2;k++)nxt[m][2*j+k].correct();
 }
 cur.swap(nxt);
 if(h%20==0){
  cerr<<h<<" done ";
  for(int j=0;j<4;j++){int x=0;auto c=cur[40][j].get(12*S,x);cerr<<c.second<<" ";}
  cerr<<endl;
 }
 }
 for(auto&r:cur)for(auto&t:r){
  for(auto &p:t.v)cout<<p.x<<" "<<p.y<<" "<<p.u<<" ";
  cout<<endl;
 }
}
