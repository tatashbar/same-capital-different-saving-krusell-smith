// Delayed population drift. Polygon edge test adapted from mid_mean/alt/check.cpp.
// At the predecessor stage assets are known before the joint shock.
// All displayed numerical bounds use checked signed integer arithmetic.
#include <bits/stdc++.h>
using namespace std;
using I=long long;
using W=__int128;
constexpr I S=100000000;
I ceilq(W x,W y){assert(y>0);W q=x/y+(x%y>0);assert(-10000000000000000LL<q&&q<10000000000000000LL);return I(q);}
I flq(W x,W y){return -ceilq(-x,y);}
I P[4][4]={{6048,4032,360,1080},{448,9632,24,1416},{1080,360,3360,6720},{105,1335,280,9800}};
I low[101],base[101],bv[4][101],v[4][101],u[101],p[101],g[101],r,y,l,z,t0;
int j;
struct Pt{I c,d,h;};
Pt endpoint(I a,I s,I w,bool high){
 int n=a/w,m=s/w;I b=a%w,d=s%w;
 assert(n<=100&&a>=0&&s>=0&&w>0);
 W cash=W(high?r:l)*a+W(high?y:z)*w-W(s)*S;
 W cur=W(base[n])*(w-b)+W(base[min(n+1,100)])*b;
 W U=W(u[n])*(w-b)+W(u[min(n+1,100)])*b;
 W fut=m>=100?W(p[100])*w+W(s-100*w)*S:W(p[m])*(w-d)+W(p[m+1])*d;
 W F=m>=100?0:W(u[m])*(w-d)+W(u[m+1])*d;
 W num=99*W(r)*U-100*W(S)*F;
 I D=ceilq(fut-cur,w);
 if(!cash){assert(!a&&!s&&!num);return {0,D,D};}
 assert(cash>=w);
 return {flq(cash,w),D,D+ceilq(num,99*cash)};
}
I best;
void edge(Pt a,Pt b){
 if(a.c<b.c||(a.c==b.c&&a.d>b.d))swap(a,b);
 best=max({best,a.h,b.h});
 W L=W(b.d-a.d+1)*(a.c-b.c+1);
 if(L<=0||a.c==0)return;
 auto test=[&](I m){
  W x=W(m-a.h)*a.c,y=W(m-b.h)*b.c;
  if(x+y>=L)return true;
  W d=L-x-y;
  assert(L<W(1000000000000000000LL));return d*d<=4*x*y;
 };
 if(test(best))return;
 I h=best+1;
 while(!test(h))h=best+2*(h-best);
 while(h-best>1){I m=(best+h)/2;if(test(m))h=m;else best=m;}
 best=h;
}
I calc[4][100];
void vertical(int k,bool hi){
  Pt prev=endpoint(k*S,low[k],S,hi);
  for(int m=int(low[k]/S)+1; m*S<g[k];m++){
     Pt b=endpoint(k,m,1,hi);edge(prev,b);prev=b;
  }
  edge(prev,endpoint(k*S,g[k],S,hi));
}
// Bound the value on each vertical, then its excess over the interpolated vertical values.
void bound(){
 for(int k=0;k<=100;k++)base[k]=0;
 for(int k=0;k<=100;k++){
   best=-100000000000LL;
   for(bool hi:{false,true})vertical(k,hi);
   bv[j][k]=best;
 }
 for(int k=0;k<=100;k++)base[k]=bv[j][k];
 for(int n=0;n<100;n++){
   best=-100000000000LL;
   for(bool hi:{false,true}){
     vertical(n,hi);vertical(n+1,hi);
     for(I* tab:{low,g}){
       Pt prev=endpoint(n*S,tab[n],S,hi);
       for(int m=int(tab[n]/S)+1;m*S<=tab[n+1];m++){
           I w=tab[n+1]-tab[n],A=n*w+m*S-tab[n];
           Pt h=endpoint(A,m*w,w,hi);
           edge(prev,h);prev=h;
       }
       edge(prev,endpoint((n+1)*S,tab[n+1],S,hi));
     }
     for(int m=int(low[n]/S)+1;m*S<g[n+1];m++){
       auto cut=[&](I* tab){I w=tab[n+1]-tab[n]; return endpoint(n*w+m*S-tab[n],m*w,w,hi);};
       Pt a=m*S<=g[n]?endpoint(n,m,1,hi):cut(g);
       Pt b=m*S>=low[n+1]?endpoint(n+1,m,1,hi):cut(low);
       edge(a,b);
     }
   }
   calc[j][n]=best;
 }
}
int main(){
 
 for(int n=0;n<=100;n++){
  for(int e=0;e<4;e++)cin>>v[e][n];
  cin>>u[n];assert(u[n]>=0&&(!(n==0||n>=95)||!u[n]));
 }
 for(auto &V:v)for(int n=1;n<=100;n++){
   I d=V[n]-V[n-1];assert(0<=d&&d<=S);
 }
 for(int h=1811;h<2545;h++){I tt[2];for(int i=0;i<2;i++){
   I hh,ii,Y,Z;cin>>hh>>ii>>r>>Y>>l>>Z;assert(h==hh&&i==ii);
   tt[i]=t0=flq(100*S-99*r,100);
   for(int e=0;e<2;e++){
    y=e*Y;z=e*Z;j=2*i+e;
    for(int n=0;n<=100;n++){
     cin>>g[n];assert((!n||g[n]>=g[n-1])&&g[n]>=S*(n-12));
     p[n]=v[j][n];
    }
    for(int n=0;n<=100;n++){cin>>low[n];assert(low[n]>=0&&low[n]<=g[n]&&(!n||low[n]>=low[n-1]));} assert(cin&&g[100]>=95*S);bound();
   }
 }
 for(int i=0;i<2;i++){
   // Mix over current shocks before maximizing over predecessor assets.
   I q[2]={i?1:7,i?7:1};
   t0=flq(q[0]*tt[0]+q[1]*tt[1],8);
   I vals[2][100];
   for(int e=0;e<2;e++)for(int n=0;n<100;n++){
     vals[e][n]=-100000000000LL;
     for(int a:{n,n+1}){
       W qval=0;
       for(int k=0;k<4;k++)qval+=W(P[2*i+e][k])*(calc[k][n]+bv[k][a]);
       vals[e][n]=max(vals[e][n],ceilq(qval,11520)-v[2*i+e][a]+a*t0);
     }
   }
   I result=10000000000000LL;
   for(I t=t0;t>=t0-500000;t-=300){
    I M[2]={-100000000000LL,-100000000000LL};
    for(int e=0;e<2;e++)for(int n=0;n<100;n++)M[e]=max(M[e],vals[e][n]+(t-t0)*n);
    I m=i?4:10;
    result=min(result,m*M[0]+(100-m)*M[1]-2*(h+(t<0))*t);
   }
    assert(result<10000000000000LL);cout<<h<<" "<<i<<" "<<result<<"\n";
 }
}
}