// Delayed population drift. Polygon edge test adapted from mid_mean/alt/check.cpp.
// At the predecessor stage assets are known before the joint shock.
// All displayed numerical bounds use checked signed integer arithmetic.
#include <bits/stdc++.h>
using namespace std;
using I=long long;
using W=__int128;
constexpr I S=100000000;
#ifndef DEN
#define DEN 20
#endif
constexpr int L=200*DEN;
static_assert(DEN==20);
I ceilq(W x,W y){assert(y>0);W q=x/y+(x%y>0);assert(-10000000000000000LL<q&&q<10000000000000000LL);return I(q);}
I flq(W x,W y){return -ceilq(-x,y);}
I P[4][4]={{6048,4032,360,1080},{448,9632,24,1416},{1080,360,3360,6720},{105,1335,280,9800}};
I low[L+1],base[L+1],bv[4][L+1],v[4][L+1],u[201],p[201],g[L+1],r,y,l,z,t0;
int j; I eta;
I cu[L+1],v1[4][201],u1[201],V[4][201],U[201];
struct Pt{I c,d,h;};
Pt endpoint(I a,I s,I w,bool high){
 int n=a/w,m=s/w;I b=a%w,d=s%w;
 assert(n<=L&&a>=0&&s>=0&&w>0);
 W cash=W(high?r:l)*a+(W(high?y:z)*w-W(s)*S)*DEN;
 W cur=W(base[n])*(w-b)+W(base[min(n+1,L)])*b;
 W U=W(cu[n])*(w-b)+W(cu[min(n+1,L)])*b;
 W fut=m>=200?W(p[200])*w+W(s-200*w)*S:W(p[m])*(w-d)+W(p[m+1])*d;
 W F=m>=200?0:W(u[m])*(w-d)+W(u[m+1])*d;
 W num=99*W(S)*U-100*W(S)*F;
 W cashstar=eta>=0? W(r)*a+(W(y)*w-W(s)*S)*DEN : W(l)*a+(W(z)*w-W(s)*S)*DEN;
 I D=ceilq(1000*DEN*(fut-cur)+eta*cashstar,1000*DEN*w);
 if(!cash){assert(!a&&!s&&!num);return {0,D,D};}
 assert(cash>=w*DEN);
 return {flq(cash,DEN*w),D,D+ceilq(DEN*num,99*cash)};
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
I calc[4][L];
void vertical(int k,bool hi){
  Pt prev=endpoint(k*S,low[k],S,hi);
  for(int m=int(low[k]/S)+1; m*S<g[k];m++){
     Pt b=endpoint(k,m,1,hi);edge(prev,b);prev=b;
  }
  edge(prev,endpoint(k*S,g[k],S,hi));
}
// Bound the value on each vertical, then its excess over the interpolated vertical values.
void bound(int end){
 for(int k=0;k<=end;k++)base[k]=0;
 for(int k=0;k<=end;k++){
   best=-100000000000LL;
   for(bool hi:{false,true})vertical(k,hi);
   bv[j][k]=best;
 }
 for(int k=0;k<=end;k++)base[k]=bv[j][k];
 for(int n=0;n<end;n++){
   best=0;
   for(bool hi:{false,true}){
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
 I d[L+1];
};
constexpr int J=60*DEN;
const I fees[]={-150,-100,-75,-50,-35,-25,-18,-12,-10,-8,-5,-3,-2,-1,0,1,2,3,5,7,10,13,18,25,35,50,75,100,150,200,300,500,750};
const I rates[]={-10,-5,0,5,10,25};
const I amps[]={1,2,3,4,5,6,7,8};
const I ell[2][2]={{54826,18563},{63790,19292}};
constexpr int H=sizeof(fees)/sizeof(fees[0]), T=sizeof(rates)/sizeof(rates[0]), A=sizeof(amps)/sizeof(amps[0]);
constexpr I B=1000000;
struct option { int k,l; I wz,wt; };
int ind[T];
vector<option> menu[T][A][4][2];
void init(){
 for(int t=0;t<T;t++){
   I e=rates[t]; ind[t]=lower_bound(fees,fees+H,e)-fees; assert(fees[ind[t]]==e);
   for(int d=0;d<A;d++)for(int v=0;v<4;v++)for(int i=0;i<2;i++){
     I a=P[v][2*i],b=P[v][2*i+1],lam=996*amps[d];
     for(int k=ind[t]; k<H; k++){
       I lo=0,hi=S;
       while(lo+1<hi){
         I y=(lo+hi)/2;
         if(lam*W(y)*(2*S+y)<=W(fees[k]-e)*S*S)lo=y; else hi=y;
       }
       if(a*lo>b*S)continue;
       W x=W(a)*lo;
       I c=e*B+ceilq(W(B)*lam*x*(x-2*b*S),W(b*S)*(b*S));
       int l=0;while(l<H&&fees[l]*B<c)l++;
       assert(l<H);if(!l)l=1;
       I wt=(fees[l]-fees[l-1])*B, wz=max(I(0),c-fees[l-1]*B);
       assert(0<=wz&&wz<=wt);
       menu[t][d][v][i].push_back({k,l,wz,wt});
     }
   }
 }
}
struct result2{I d[L+1];};
static result setq[H][4][2]; 
static result2 joint[4][2][2];
void combine(int t,int d,int v,int i,int choice){
 const auto &M=menu[t][d][v][i];
 I a=P[v][2*i],b=P[v][2*i+1];
 auto &r=joint[v][i][choice].d;
 auto one=[&](int f,int j,int n)->I{return setq[f][2*i+j][choice].d[n];};
 I mn[J+1];
 I val[H][J+1];
 for(int n=0;n<=J;n++)mn[n]=900000000000000000LL;
 assert(M.size()<=H);
 for(int k=0;k<int(M.size());k++){
    auto u=M[k];
    for(int n=0;n<=J;n++){
      I left=one(u.l-1,1,n),right=one(u.l,1,n);
      I z=left+ceilq(W(right-left)*u.wz,u.wt);
      val[k][n]=a*one(u.k,0,n)+b*z;
      mn[n]=min(mn[n],val[k][n]);
    }
 }
 for(int n=0;n<=J;n++)r[n]=mn[n];
 for(int n=0;n<J;n++){
    I gap=900000000000000000LL;
    for(int k=0;k<int(M.size());k++)gap=min(gap,max(val[k][n]-mn[n],val[k][n+1]-mn[n+1]));
    r[n]=max(r[n],mn[n]+gap);
    r[n+1]=max(r[n+1],mn[n+1]+gap);
 }
 for(int n=J;n<=L;n++){
    I h=a*one(ind[t],0,n)+b*one(ind[t],1,n);
    r[n]=n==J?max(h,r[n]):h;
 }
}
I v2[4][201],u2[201];
constexpr I N=1;
int main(int argc,char** argv){
 init();
 ifstream file("cdf4"),grid("grid.dat");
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
 for(int h=1811;h<2100;h++){
   I rows[2][4+4*(L+1)],cdf[4][20*DEN],qk[2][2][2];
   for(auto &row:cdf)for(int k=0;k<80;k++){
     I a; file>>a; assert(file);
     for(int d=0;d<5;d++)row[5*k+d]=a;
   }
   for(int i=0;i<2;i++){
      I hh,ii;cin>>hh>>ii;assert(h==hh&&i==ii);
      for(int k=0;k<4;k++)cin>>rows[i][k];
      for(int r=0;r<4;r++){
        I knots[801];for(I &v:knots)cin>>v;
        for(int n=0;n<=L;n++){
          int m=n/5,p=n%5;
          rows[i][4+r*(L+1)+n]=((5-p)*knots[m]+p*knots[min(m+1,800)]+(r%2?0:4))/5;
        }
      }
      for(auto &a:qk[i])for(I &b:a){grid>>b;assert(b>=36*S&&b<=51*S);}
      assert(cin&&grid);
   }
   if(argc==3 && (h<atoi(argv[1])||h>=atoi(argv[2])))continue;

   I out[T][A][2][2][2];
   for(auto &e:out) for(auto &d:e) for(auto& x:d) for(auto& y:x) for(I& a:y)a=-10000000000000LL;
   for(int ix=0;ix<2;ix++){
     I tt[T][2];
     for(int f=0;f<H;f++){
       eta=fees[f];
       int end=binary_search(rates,rates+T,eta)?L:J;
     I K=(h+ix)*(S/50);
     
     for(int i=0;i<2;i++){
       I *it=rows[i]; r=*it++;I Y=*it++;l=*it++;I Z=*it++; if(!ix){l=r-2;Y=Z+2;}else{r=l+2;Z=Y-2;}
       for(int t=0;t<T;t++)if(ind[t]==f)tt[t][i]=t0=flq(100000*S-99*r*(1000-eta)-eta*100*(eta>=0?r:l),100000);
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
        for(int choice=0;choice<1;choice++){
          I q=qk[i][ix][choice];
          for(int n=0;n<=200;n++){
            p[n]=interpolate(V[j][n],v1[j][n],q,true)+ceilq(W(v2[j][n])*(q-40*S*N)*(q-40*S*N),S*S*N*N);
            u[n]=interpolate(U[n],u1[n],q,false)+flq(W(u2[n])*(q-40*S*N)*(q-40*S*N),S*S*N*N);
          }
          bound(end);
          for(int n=0;n<=end;n++){
            setq[f][j][choice].d[n]=bv[j][n]+max(calc[j][max(0,n-1)],calc[j][min(n,end-1)]);
          }
        }
       }
     }

   }
   for(int t=0;t<T;t++)for(int d=0;d<A;d++){
     eta=rates[t];
     for(int v=0;v<4;v++)for(int j=0;j<2;j++)for(int c=0;c<1;c++)combine(t,d,v,j,c);
     for(int i=0;i<2;i++)for(int cb=0;cb<1;cb++)for(int cg=0;cg<1;cg++){
       I q[2]={i?1:7,i?7:1};
       t0=flq(q[0]*tt[t][0]+q[1]*tt[t][1],8*DEN);
       I vals[2][L+1];
       for(int e=0;e<2;e++)for(int n=0;n<=L;n++){
         W qval=0;
         qval=joint[2*i+e][0][cb].d[n]+joint[2*i+e][1][cg].d[n];
         vals[e][n]=ceilq(qval,11520)-v[2*i+e][n];
       }
       auto value=[&](I t){
         assert(t<=t0);
         I M[2]={-100000000000LL,-100000000000LL};
         for(int e=0;e<2;e++){
            I A=-100000000000LL;W c=0;
            for(int n=L;n>=0;n--){
              A=max(A,vals[e][n]+t*n);
              if(n<=20*DEN)c+=W(A)*((n<20*DEN?cdf[i*2+e][n]:S)-(n?cdf[i*2+e][n-1]:0));
            }
            M[e]=ceilq(c,S);
         }
         I m=i?4:10;
         return m*M[0]+(100-m)*M[1]-2*(h+(t<0))*t*DEN;
       };
       I a=t0-15000000,b=t0;
       while(a<b){I m=a+(b-a)/2;if(value(m+1)<value(m))a=m+1;else b=m;}
       I credit=ceilq(W(1000)*amps[d]*(q[0]*ell[i][0]+q[1]*ell[i][1]),99*8);
       out[t][d][i][cb][cg]=max(out[t][d][i][cb][cg],value(a)+credit);
     }
    }

     }
     for(int t=0;t<T;t++)for(int d=0;d<A;d++)for(int i=0;i<2;i++){
       cout<<h<<" "<<i<<" "<<rates[t]<<" "<<amps[d];
       for(auto &r:out[t][d][i])for(I a:r)cout<<" "<<a;
       cout<<"\n";
     }
  }
}

