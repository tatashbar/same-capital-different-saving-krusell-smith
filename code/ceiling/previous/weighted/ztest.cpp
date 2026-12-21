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
I low[201],base[201],bv[4][201],v[4][201],u[201],p[201],g[201],r,y,l,z,t0;
int j; I eta;
I cu[201],v1[4][201],u1[201],V[4][201],U[201];
I extra[4][101],slope[4][101],saved[201];
constexpr int bins[]={0,1,4,10,20,36,50,61};
constexpr int N=7;
struct Pt{I c,d,h;};
Pt endpoint(I a,I s,I w,bool high){
 int n=a/w,m=s/w;I b=a%w,d=s%w;
 assert(n<=200&&a>=0&&s>=0&&w>0);
 W cash=W(high?r:l)*a+W(high?y:z)*w-W(s)*S;
 W cur=W(base[n])*(w-b)+W(base[min(n+1,200)])*b;
 W U=W(cu[n])*(w-b)+W(cu[min(n+1,200)])*b;
 W fut=m>=200?W(p[200])*w+W(s-200*w)*S:W(p[m])*(w-d)+W(p[m+1])*d;
 W F=m>=200?0:W(u[m])*(w-d)+W(u[m+1])*d;
 W num=99*W(S)*U-100*W(S)*F;
 W cashstar=eta>=0? W(r)*a+W(y)*w-W(s)*S : W(l)*a+W(z)*w-W(s)*S;
 I D=ceilq(1000*(fut-cur)+eta*cashstar,1000*w);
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
I calc[4][200];
void vertical(int k,bool hi){
  Pt prev=endpoint(k*S,low[k],S,hi);
  for(int m=int(low[k]/S)+1; m*S<g[k];m++){
     Pt b=endpoint(k,m,1,hi);edge(prev,b);prev=b;
  }
  edge(prev,endpoint(k*S,g[k],S,hi));
}
// Bound the value on each vertical, then its excess over the interpolated vertical values.
void bound(bool reuse){
 for(int k=0;k<=200;k++)base[k]=0;
 for(int k=0;k<=(reuse?100:200);k++){
   best=-100000000000LL;
   for(bool hi:{false,true})vertical(k,hi);
   bv[j][k]=best;
 }
 for(int k=0;k<=200;k++)base[k]=bv[j][k];
 for(int n=0;n<(reuse?101:200);n++){
   best=-100000000000LL;
   for(bool hi:{false,true}){
     best=max(0LL,best);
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
I interpolate(I a,I b,I k,bool hi){
  W z=W(b)*(k-40*S);
  return a+(hi?ceilq(z,S):flq(z,S));
}
struct result{
 I d[201];
};
int main(){
 ifstream bonus("cashbound.txt"); ifstream file("cdf.tmp"),grid("grid.dat");
 for(int n=0;n<=200;n++){
  for(int e=0;e<4;e++)cin>>V[e][n];
  cin>>U[n];for(int e=0;e<4;e++)cin>>v1[e][n];
  cin>>u1[n];assert(cin&&((n>1&&n<191)||(!U[n]&&!u1[n])));
 }
 for(int j=0;j<4;j++)for(int n=192;n<=200;n++)for(I k:{-4,11}){
   I d=V[j][n]-V[j][n-1]+k*(v1[j][n]-v1[j][n-1]);assert(d>=150*S/1000&&d<=S);
 }
 for(int h=1811;h<2515;h++){
   I rows[2][4+4*201],cdf[4][20],qk[2][2][2];
   for(auto &row:cdf)for(I &z:row)file>>z;assert(file);
   for(int i=0;i<2;i++){
      I hh,ii;cin>>hh>>ii;assert(h==hh&&i==ii);
      for(I& v:rows[i])cin>>v;
      for(auto &a:qk[i])for(I &b:a){grid>>b;assert(b>=36*S&&b<=51*S);}
      assert(cin&&grid);
   }
   for(int j=0;j<4;j++){
    int hi,ij,ej;bonus>>hi>>ij>>ej;assert(hi==h&&2*ij+ej==j);
    for(auto&z:extra[j])bonus>>z;
    for(auto&z:slope[j]){bonus>>z;assert(z>=0);}
    assert(bonus);
   }
   
   for(int mult:{-150,-100,-50,-25,-10,-5,0,5,10,25,50,100,150}){

    if(mult>50||(mult>5&&h<2050)||(mult==-150&&h>=2150))continue;
    I tt[2]; I out[2][2][2];
    for(auto& x:out) for(auto& y:x) for(I& a:y)a=-10000000000000LL;
    eta=mult;
    for(int ix=0;ix<2;ix++){
     I K=(h+ix)*(S/50);
     result chord[4][2][N];
     for(int i=0;i<2;i++){
       I *it=rows[i]; r=*it++;I Y=*it++;l=*it++;I Z=*it++;
       tt[i]=t0=flq(100000*S-99*r*(1000-eta)-eta*100*(eta>=0?r:l),100000);
       for(int n=0;n<=200;n++){
         I a=interpolate(U[n],u1[n],K,true);
         cu[n]=ceilq(W(a)*(a>=0?r:l),S);
       }
       for(int e=0;e<2;e++){
        y=e*Y;z=e*Z;j=2*i+e;
        for(int n=0;n<=200;n++){
         g[n]=*it++;assert((!n||g[n]>=g[n-1])&&g[n]>=S*(n-12));
         v[j][n]=interpolate(V[j][n],v1[j][n],K,false);
        }
        for(int n=0;n<=200;n++){low[n]=*it++;assert(low[n]>=0&&low[n]<=g[n]&&(!n||low[n]>=low[n-1]));}
        assert(low[200]>=191*S&&g[200]>=191*S);
        for(int n=0;n<=200;n++)saved[n]=g[n];
        for(int choice=0;choice<2;choice++){
          I q=qk[i][ix][choice];
          for(int n=0;n<=200;n++){
            p[n]=interpolate(V[j][n],v1[j][n],q,true);
            u[n]=interpolate(U[n],u1[n],q,false);
          }
          for(int box=0;box<N;box++){
           for(int n=0;n<=100;n++){
             g[n]=min(saved[n],extra[j][n]-flq(slope[j][n]*bins[box],10));
             assert(low[n]<=g[n]&&(!n||g[n]>=g[n-1]));
           }
           bound(box>0);
          for(int n=0;n<=200;n++){
            chord[j][choice][box].d[n]=bv[j][n]+max(calc[j][max(0,n-1)],calc[j][min(n,199)]);
          }
          }
        }
       }
     }
     for(int i=0;i<2;i++)for(int cb=0;cb<2;cb++)for(int cg=0;cg<2;cg++)for(int box=0;box<N;box++){
       I q[2]={i?1:7,i?7:1};
       t0=flq(q[0]*tt[0]+q[1]*tt[1],8);
       I vals[2][201];
       for(int e=0;e<2;e++)for(int n=0;n<=200;n++){
         W qval=0;
         for(int k=0;k<4;k++)qval+=W(P[2*i+e][k])*chord[k][k<2?cb:cg][k/2==i?box:0].d[n];
         vals[e][n]=ceilq(qval,11520)-v[2*i+e][n];
       }
       auto value=[&](I t){
         assert(t<=t0);
         I M[2]={-100000000000LL,-100000000000LL};
         for(int e=0;e<2;e++){
            I A=-100000000000LL;W c=0;
            for(int n=200;n>=0;n--){
              A=max(A,vals[e][n]+t*n);
              if(n<=20)c+=W(A)*((n<20?cdf[i*2+e][n]:S)-(n?cdf[i*2+e][n-1]:0));
            }
            M[e]=ceilq(c,S);
         }
         I m=i?4:10;
         return m*M[0]+(100-m)*M[1]-2*(h+(t<0))*t;
       };
       I a=t0-15000000,b=t0;
       while(a<b){I m=a+(b-a)/2;if(value(m+1)<value(m))a=m+1;else b=m;}
       out[i][cb][cg]=max(out[i][cb][cg],value(a)+87500*(i?(h<2025?8:4):(h<2050?4:5))*bins[box+1]);
     }
    }
    for(int i=0;i<2;i++){
     cout<<h<<" "<<i<<" "<<eta;
     for(auto &r:out[i])for(I a:r)cout<<" "<<a;
     cout<<"\n";
    }
   }
 }
}
