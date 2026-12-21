#include <bits/stdc++.h>
using namespace std;
using I=long long;
using W=__int128;
constexpr I S=100000000;
I ceilq(W x,W y){assert(y>0);W q=x/y+(x%y>0);assert(-10000000000000000LL<q&&q<10000000000000000LL);return I(q);}
I flq(W x,W y){return -ceilq(-x,y);}
I P[4][4]={{6048,4032,360,1080},{448,9632,24,1416},{1080,360,3360,6720},{105,1335,280,9800}};
I v[4][101],u[101],p[101],g[101],r,y,l,z,t0;
int j;
struct Pt{I c,d,h;};
Pt endpoint(I a,I s,I w,bool high){
 int n=a/w,m=s/w;I b=a%w,d=s%w;
 assert(n<=100&&a>=0&&s>=0&&w>0);
 W cash=W(high?r:l)*a+W(high?y:z)*w-W(s)*S;
 W cur=W(v[j][n])*(w-b)+W(v[j][min(n+1,100)])*b;
 W U=W(u[n])*(w-b)+W(u[min(n+1,100)])*b;
 W fut=m>=100?W(p[100])*w+W(s-100*w)*S:W(p[m])*(w-d)+W(p[m+1])*d;
 W F=m>=100?0:W(u[m])*(w-d)+W(u[m+1])*d;
 W num=99*W(r)*U-100*W(S)*F;
 I D=ceilq(fut-cur+W(t0)*a,w);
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
I calc[2][100];
void bound(){
 for(int n=0;n<100;n++){
   best=-100000000000LL;
   for(bool hi:{false,true}){
     I a=max(0,n-12);
     edge(endpoint(n,a,1,hi),endpoint(n+1,a,1,hi));
     for(int k:{n,n+1}){
       Pt prev=endpoint(k,a,1,hi);
       for(int m=a+1;m*S<g[k];m++){
         Pt b=endpoint(k,m,1,hi);edge(prev,b);prev=b;
       }
       edge(prev,endpoint(k*S,g[k],S,hi));
     }
     Pt prev=endpoint(n*S,g[n],S,hi);
     for(int m=a+1;m*S<=g[n+1];m++){
       Pt right=endpoint(n+1,m,1,hi);
       if(m*S<=g[n])edge(endpoint(n,m,1,hi),right);
       else{
         I w=g[n+1]-g[n],A=n*w+m*S-g[n];
         Pt h=endpoint(A,m*w,w,hi);
         edge(prev,h);edge(h,right);prev=h;
       }
     }
     edge(prev,endpoint((n+1)*S,g[n+1],S,hi));
   }
   calc[j%2][n]=best;
 }
}
int main(){
 I factor;cin>>factor;assert(factor>0);
 for(int n=0;n<=100;n++){
  for(int e=0;e<4;e++)cin>>v[e][n];
  cin>>u[n];assert(u[n]>=0&&(!(n==0||n>=95)||!u[n]));
 }
 for(auto &V:v)for(int n=1;n<=100;n++){
   I d=V[n]-V[n-1];assert(0<=d&&d<=S&&(n==1||V[n-1]-V[n-2]<=d));
 }
 for(int h=1811;h<2545;h++)for(int i=0;i<2;i++){
   I hh,ii,Y,Z;cin>>hh>>ii>>r>>Y>>l>>Z;assert(h==hh&&i==ii);
   t0=flq(100*S-99*r,100);
   for(int e=0;e<2;e++){
    y=e*Y;z=e*Z;j=2*i+e;
    for(int n=0;n<=100;n++){
     cin>>g[n];assert((!n||g[n]>=g[n-1])&&g[n]>=S*(n-12));
     W mix=0;for(int m=0;m<4;m++)mix+=W(v[m][n])*P[j][m];
     p[n]=ceilq(mix,11520);
    }
    assert(cin&&g[100]>=95*S);bound();
   }
   I result=10000000000000LL;
   for(I t=t0;t>=t0-500000;t-=300){
    I M[2]={-100000000000LL,-100000000000LL};
    for(int e=0;e<2;e++)for(int n=0;n<100;n++)M[e]=max(M[e],calc[e][n]+(t-t0)*n);
    I m=i?4:10;
    result=min(result,m*M[0]+(100-m)*M[1]-2*(h+(t<0))*t);
   }
    assert(result<10000000000000LL);cout<<h<<" "<<i<<" "<<result<<"\n";
 }
}
