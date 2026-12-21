#include <iostream>
#include <vector>
#include <algorithm>
#include <cstdlib>
using I=long long;
using W=__int128;
using namespace std;
#define ck(p) if(!(p)){cerr<<"failed "<<__LINE__<<endl;abort();}
constexpr I S=100000000,U=10000000000LL,D=11520;
constexpr I P[4][4]={{6048,4032,360,1080},{448,9632,24,1416},{1080,360,3360,6720},{105,1335,280,9800}};
I up(W a,W b){ck(b>0&&a>=0&&a/b<(1LL<<58));return (a+b-1)/b;}
struct pt{I x,y;};
struct line{
 vector<pt> pts;
 void load(){
    I n;cin>>n;ck(n>1&&n<500);pts.resize(n);
    for(auto &p:pts){cin>>p.x>>p.y;ck(0<=p.y&&p.y<=p.x&&p.x<500*S);}
    ck(pts[0].x==0);
    I a=1,b=1;
    for(int j=1;j<n;j++){
        I dx=pts[j].x-pts[j-1].x,dy=pts[j].y-pts[j-1].y;
        ck(dx>0&&dy*100>=dx&&W(dy)*b<=W(dx)*a);
        a=dy;b=dx;
    }
 }
 I eval(I x,I *der=nullptr)const{
    auto p=upper_bound(pts.begin(),pts.end(),x,[](I t,pt q){return t<q.x;})-1;
    if(p+1==pts.end()){if(der)*der=U/100;return p->y+(x-p->x)/100;}
    auto q=p+1;
    if(der)*der=up(W(q->y-p->y)*U,q->x-p->x);
    return p->y+W(q->y-p->y)*(x-p->x)/(q->x-p->x);
 }
};
struct row{I J[2],R[2],Y[2];line L[4];};
int main(){
 I N;cin>>N;ck(1<=N&&N<4000);
 vector<line> base(851*4);for(auto &l:base)l.load();
 vector<row> rows(N);
 for(auto &r:rows){
  for(auto &j:r.J){cin>>j;ck(j>=0&&j<N);}
  for(auto &v:r.R){cin>>v;ck(S<=v&&v<11*S/10);}
  for(auto &v:r.Y){cin>>v;ck(2*S<=v&&v<3*S);}
  for(auto &l:r.L)l.load();
 }
 ck(bool(cin)); I margin=0,mx5=0,mx=0,count=0,ratio=0,te=0,prob=0,p2=0; 
 for(int h=0;h<N;h++)for(int v=0;v<4;v++){
    auto& r=rows[h];int lidx=max(1800,(7200+h)*25/105)-1800;
    auto &q=rows[r.J[v/2]];
    for(auto [x,L]:r.L[v].pts)if(x){
      ++count;I s=x-L;ck(s>=S/1000&&L>=1000);
      ratio=max(ratio,up(W(L)*U,base[4*lidx+v].eval(x)));
      W total=0,pi[2]={},eta=0,cost=0;
      for(int j=0;j<4;j++){
        auto &l=q.L[j];
        I R=q.R[j/2],y=(j%2)*q.Y[j/2];
        I c=l.eval(W(R)*s/S+y);
        I f=l.eval(W(R)*(110*s+10*L)/(110*S)+y);
        ck(c>0&&f>=c+2);
        I et=W(f-c-2)*110*U/(10*(c+2));
        I m; I low=l.eval(W(R)*s/S+98*y/100,&m);
        I lost=W(R)*s*U/(100*S*(f+2));
        I b=up(25*(U-lost),1000)+up(W(361)*m*y,1000*low);
        I w=P[v][j]; W num=W(w)*99*L*R, den=W(100)*D*S*c;
        total+=up(num*U,den);
        pi[j/2]+=up(num*U,den);
        cost+=up(num*b,den);
        I t=num*U/(W(100)*D*S*(c+2));
        eta+=W(t)*et*100/(110*U+10*et);
      }
      te=max(te,(I)total);
      I A=U+eta, B=up(110*cost,100);
      ck(A>total);
      if(total>U+3)margin=max(margin,up((total-U-3)*U,A-total));
      W E=8*pi[v/2]*pi[v/2]+56*pi[1-v/2]*pi[1-v/2];
      I z=up((E*1000+W(B)*B*14*7*991)*1000000000,W(A)*A*7*991);
      auto power=[&](W num,W den){
         I val=up(num*U,A);
         for(int k=0;k<4;k++)val=up(W(val)*num*8000,A*den);
         return val;
      };
      mx5=max(mx5,power(pi[v/2],7*993)+power(pi[1-v/2],993)+power(B,500));
      mx=max(mx,z); prob=max(prob,up(max(8*pi[v/2],56*pi[1-v/2])*U,7*A)); p2=max(p2,up(W(B)*U,A));
    }
 }
 cout<<"count "<<count<<" max L/base * 1e10 "<<ratio<<" test * 1e9 "<<mx<<" test 5 *1e10 "<<mx5<<" shift "<<margin<<" total "<<te<<" prob "<<prob<<" b "<<p2<<endl;
 ck(ratio<=110*U/100&&mx<=1000000000&&mx5<=U&&margin<=U/10000);
}
