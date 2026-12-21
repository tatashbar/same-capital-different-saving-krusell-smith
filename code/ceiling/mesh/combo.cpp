// Delayed population drift. Polygon edge test adapted from mid_mean/alt/check.cpp.
// At the predecessor stage assets are known before the joint shock.
// All displayed numerical bounds use checked signed integer arithmetic.
#include <bits/stdc++.h>
using namespace std;
using I=long long;
using W=__int128;
constexpr I S=100000000;
#ifndef DEN
#define DEN 4
#endif
constexpr int L=200*DEN;
static_assert(200%DEN==0);
I ceilq(W x,W y){assert(y>0);W q=x/y+(x%y>0);assert(-10000000000000000LL<q&&q<10000000000000000LL);return I(q);}
I flq(W x,W y){return -ceilq(-x,y);}
constexpr I N=4;
I P[4][4]={{6048,4032,360,1080},{448,9632,24,1416},{1080,360,3360,6720},{105,1335,280,9800}};
#if DEN == 4
constexpr I fees[]={-150,-100,-50,-25,-10,-5,0,5,10,25,50,100,150};
#else
constexpr I fees[]={-150,-100,-50,-25};
#endif
constexpr int H=sizeof(fees)/sizeof(fees[0]);
I low[L+1],base[L+1][H],bv[L+1][H],v[4][L+1],u[201],p[201],g[L+1],r,y,l,z,t0;
int j;
I cu[L+1],v1[4][201],u1[201],V[4][201],U[201];
struct Pt{I c,d,h;};
struct Vect{Pt v[H];};
Vect endpoint(I a,I s,I w,bool high){
 int n=a/w,m=s/w;I b=a%w,d=s%w;
 assert(n<=L&&a>=0&&s>=0&&w>0);
 W cash=W(high?r:l)*a+(W(high?y:z)*w-W(s)*S)*DEN;

 W U=W(cu[n])*(w-b)+W(cu[min(n+1,L)])*b;
 W fut=m>=200?W(p[200])*w+W(s-200*w)*S:W(p[m])*(w-d)+W(p[m+1])*d;
 W F=m>=200?0:W(u[m])*(w-d)+W(u[m+1])*d;
 W num=99*W(S)*U-100*W(S)*F;
 I C=flq(cash,DEN*w);
 I cu=ceilq(W(r)*a+(W(y)*w-W(s)*S)*DEN,DEN*w);
 I cl=flq(W(l)*a+(W(z)*w-W(s)*S)*DEN,DEN*w);
 I F0=ceilq(fut,w);
 if(!cash)assert(!a&&!s&&!num); else assert(cash>=w*DEN);
 I Z=cash?ceilq(DEN*num,99*cash):0;
 Vect out;
 for(int h=0;h<H;h++){
   I cur=base[n][h];
   if(b)cur+=flq(W(base[min(n+1,L)][h]-cur)*b,w);
   I prod=fees[h]*(fees[h]>=0?cu:cl);
   I D=F0-cur+prod/1000+(prod%1000>0);
   out.v[h]={C,D,D+Z};
 }
 return out;
}
I bests[H];
inline void along(Pt a,Pt b,I& best){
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
void edge(const Vect& a,const Vect& b){
 for(int h=0;h<H;h++)along(a.v[h],b.v[h],bests[h]);
}
I calc[L][H];
void vertical(int k,bool hi){
  Vect prev=endpoint(k*S,low[k],S,hi);
  for(int m=int(low[k]/S)+1; m*S<g[k];m++){
     Vect b=endpoint(k,m,1,hi);edge(prev,b);prev=b;
  }
  edge(prev,endpoint(k*S,g[k],S,hi));
}
// Bound the value on each vertical, then its excess over the interpolated vertical values.
void bound(){
 for(int k=0;k<=L;k++)fill_n(base[k],H,0);
 for(int k=0;k<=L;k++){
   fill_n(bests,H,-100000000000LL);
   for(bool hi:{false,true})vertical(k,hi);
   copy_n(bests,H,bv[k]);
 }
 for(int k=0;k<=L;k++)copy_n(bv[k],H,base[k]);
 for(int n=0;n<L;n++){
   fill_n(bests,H,0);
   for(bool hi:{false,true}){
     for(I* tab:{low,g}){
       Vect prev=endpoint(n*S,tab[n],S,hi);
       for(int m=int(tab[n]/S)+1;m*S<=tab[n+1];m++){
           I w=tab[n+1]-tab[n],A=n*w+m*S-tab[n];
           Vect h=endpoint(A,m*w,w,hi);
           edge(prev,h);prev=h;
       }
       edge(prev,endpoint((n+1)*S,tab[n+1],S,hi));
     }
     for(int m=int(low[n]/S)+1;m*S<g[n+1];m++){
       auto cut=[&](I* tab){I w=tab[n+1]-tab[n]; return endpoint(n*w+m*S-tab[n],m*w,w,hi);};
       Vect a=m*S<=g[n]?endpoint(n,m,1,hi):cut(g);
       Vect b=m*S>=low[n+1]?endpoint(n+1,m,1,hi):cut(low);
       edge(a,b);
     }
   }
   copy_n(bests,H,calc[n]);
 }
}
I interpolate(I a,I b,I k,bool hi,I scale=1){
  W z=W(b)*(k-40*S*scale);
  return a+(hi?ceilq(z,S*scale):flq(z,S*scale));
}
struct result{
 I d[L+1];
};
I v2[4][201],u2[201];
int main(int argc,char** argv){
 ifstream file("cdf2.tmp"),grid("grid.dat");
 for(int n=0;n<=200;n++){
  for(int e=0;e<4;e++)cin>>V[e][n];
  cin>>U[n];for(int e=0;e<4;e++)cin>>v1[e][n];
  cin>>u1[n];assert(cin&&((n>1&&n<191)||(!U[n]&&!u1[n])));
  for(int e=0;e<4;e++){cin>>v2[e][n];assert(v2[e][n]>=0&&v2[e][n]<100000000&&(n<191||v2[e][n]==0));}
  cin>>u2[n];assert(cin&&u2[n]<=0&&u2[n]>-100000000&&((n>=2&&n<191)||u2[n]==0));
 }
 for(int j=0;j<4;j++)for(int n=192;n<=200;n++)for(I k:{-4,11}){
   I d=V[j][n]-V[j][n-1]+k*(v1[j][n]-v1[j][n-1]);assert(d>=150*S/1000&&d<=S);
 }
 for(int h=1811;h<(DEN==4?2515:2100);h++){
   I rows[2][4+4*(L+1)],cdf[4][20*DEN],qk[2][2][2];
   constexpr int D=DEN/4;
   for(auto &row:cdf)for(int k=0;k<80;k++){
     I a;file>>a;assert(file);
     for(int d=0;d<D;d++)row[D*k+d]=a;
   }
   for(int i=0;i<2;i++){
      I hh,ii;cin>>hh>>ii;assert(h==hh&&i==ii);
      for(int k=0;k<4;k++)cin>>rows[i][k];
      for(int rr=0;rr<4;rr++){
        I knots[801];for(I &v:knots)cin>>v;
        for(int n=0;n<=L;n++){
          int m=n/D,p=n%D;
          rows[i][4+rr*(L+1)+n]=((D-p)*knots[m]+p*knots[min(m+1,800)]+(rr%2?0:D-1))/D;
        }
      }
      for(auto &a:qk[i])for(I &b:a){grid>>b;assert(b>=36*S&&b<=51*S);}
      assert(cin&&grid);
   }
   if(argc==4 && (h<atoi(argv[1])||h>=atoi(argv[2])))continue;
#ifdef QUICK
   if(h%20||h>2220)continue;
#endif
   if(argc==3&&(h-1811)%atoi(argv[1])!=atoi(argv[2]))continue;
    I tt[H][2]; I out[H][2][N+1][N+1];
    for(auto& p:out)for(auto& x:p) for(auto& y:x) for(I& a:y)a=-10000000000000LL;
    for(int ix=0;ix<2;ix++){
     I K=(h+ix)*(S/50);
     static result chord[H][4][N+1];
     for(int i=0;i<2;i++){
       I *it=rows[i]; r=*it++;I Y=*it++;l=*it++;I Z=*it++;
       for(int t=0;t<H;t++){
        I eta=fees[t];
        tt[t][i]=flq(100000*S-99*r*(1000-eta)-eta*100*(eta>=0?r:l),100000);
       }
       auto along=[&](I *A, I *B,I *C, int n,bool up){
         int v=n/DEN,w=min(200,v+1),d=n%DEN;
         W x=W(A[v])*(DEN-d)+W(A[w])*d,z=W(B[v])*(DEN-d)+W(B[w])*d;
         W t=W(C[v])*(DEN-d)+W(C[w])*d;
         W T=(x*S+z*(K-40*S))*S+t*(W(K-40*S)*(K-40*S)-W(S/100)*(S/100));
         return up?ceilq(T,S*S*DEN):flq(T,S*S*DEN);
       };
       for(int n=0;n<=L;n++){
         I a=along(U,u1,u2,n,true);
         cu[n]=ceilq(W(a)*(a>=0?r:l),S);
       }
       for(int e=0;e<2;e++){
        y=e*Y;z=e*Z;j=2*i+e;
        for(int n=0;n<=L;n++){
         g[n]=*it++;assert((!n||g[n]>=g[n-1])&&g[n]*DEN>=S*(n-12*DEN));
         v[j][n]=along(V[j],v1[j],v2[j],n,false);
        }
        for(int n=0;n<=L;n++){low[n]=*it++;assert(low[n]>=0&&low[n]<=g[n]&&(!n||low[n]>=low[n-1]));}
        assert(low[L]>=191*S&&g[L]>=191*S);
        for(int choice=0;choice<=N;choice++){
          I q=(N-choice)*qk[i][ix][0]+choice*qk[i][ix][1];
          for(int n=0;n<=200;n++){
            p[n]=interpolate(V[j][n],v1[j][n],q,true,N)+ceilq(W(v2[j][n])*(q-40*S*N)*(q-40*S*N),S*S*N*N);
            u[n]=interpolate(U[n],u1[n],q,false,N)+flq(W(u2[n])*(q-40*S*N)*(q-40*S*N),S*S*N*N);
          }
          bound();
          for(int n=0;n<=L;n++){
            for(int t=0;t<H;t++)chord[t][j][choice].d[n]=bv[n][t]+max(calc[max(0,n-1)][t],calc[min(n,L-1)][t]);
          }
        }
       }
     }
     for(int f=0;f<H;f++)for(int i=0;i<2;i++)for(int cb=0;cb<=N;cb++)for(int cg=0;cg<=N;cg++){
       I q[2]={i?1:7,i?7:1};
       t0=flq(q[0]*tt[f][0]+q[1]*tt[f][1],8*DEN);
       I vals[2][L+1];
       for(int e=0;e<2;e++)for(int n=0;n<=L;n++){
         W qval=0;
         for(int k=0;k<4;k++)qval+=W(P[2*i+e][k])*chord[f][k][k<2?cb:cg].d[n];
         vals[e][n]=ceilq(qval,11520)-v[2*i+e][n];
       }
       // For the terminal label, keep only the upper hull of the feasible
       // adjustment lines. Every discarded line lies below a chord in n.
       const int Z=20*DEN;
       int idx[2][L+1],len[2]={};
       for(int e=0;e<2;e++){
         auto a=vals[e];auto ids=idx[e];int& l=len[e];
         for(int n=Z;n<=L;n++){
           while(l>=2){
             int x=ids[l-2],y=ids[l-1];
             if(W(a[y]-a[x])*(n-y)>W(a[n]-a[y])*(y-x))break;
             l--;
           }
           ids[l++]=n;
         }
       }
       auto value=[&](I t,I &lo,I &hi){
         assert(t<=t0);
         I M[2],mass=i?4:10;
         W der=-W(S)*2*(h+(t<0))*DEN;
         for(int e=0;e<2;e++){
            int n0=L;I A=vals[e][L]+t*L;
            for(int r=len[e]-2;r>=0;r--){
              int n=idx[e][r];I x=vals[e][n]+n*t;
              if(A>=x)break;
              A=x;n0=n;
            }
            W c=0;
            for(int n=Z;n>=0;n--){
              I x=vals[e][n]+n*t;
              if(A<x){A=x;n0=n;}
              if(n%D)continue;
              I wt=(n<Z?cdf[i*2+e][n]:S)-(n?cdf[i*2+e][n-1]:0);
              c+=W(A)*wt;
              der+=W(n0)*wt*(e?100-mass:mass);
            }
            M[e]=ceilq(c,S);
         }
         if(der<0)lo=t+1;else hi=t-1;
         return mass*M[0]+(100-mass)*M[1]-2*(h+(t<0))*t*DEN;
       };
       I a=t0-15000000,b=t0;
       I val=value(t0,a,b);
       while(a<=b){
         I m=a+(b-a)/2;val=min(val,value(m,a,b));
       }
       out[f][i][cb][cg]=max(out[f][i][cb][cg],val);
     }
    }
    for(int f=0;f<H;f++)for(int i=0;i<2;i++){
     cout<<h<<" "<<i<<" "<<fees[f];
     for(auto &r:out[f][i])for(I a:r)cout<<" "<<a;
     cout<<"\n";
    }
 }
}
