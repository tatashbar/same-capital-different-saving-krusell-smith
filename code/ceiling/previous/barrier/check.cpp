#include <bits/stdc++.h>
using namespace std;
using I=int64_t;
using W=__int128_t;
constexpr I S=10000000000LL,R=S/50,X=1812*R,M=2500,step=S/M;
constexpr int A=703,N=A*(M/50)+1,T=2510,WARM=550;
I p[704][2],h[704][2],rh[704][2],fit[704][2],lk[704],b[A][2],b2[A][2],cr[A][2][2][2],loss[A][2][2][10][4],masslimit[15][2],table[A][2][13][10];
I e0[2][2]={{548260,185630},{637900,192920}};
I d[T],z[T];
constexpr I WGT=I(1)<<59;
struct Scores{I f,dr,prev;};
Scores terms[A][2];
I margins[6]={S,S,S,S,S,S};
void require(int n,I x,int a,int t){
 if(x<=0){ cerr<<"failed "<<n<<" gap "<<x<<" cell "<<a+1812<<" t "<<t<<'\n';abort();}
 margins[n]=min(margins[n],x);
}
I lerp(I g[][2],I k,int j){
 int a=(k-X)/R;assert(0<=a&&a<=A&&k>=X);
 I r=(k-X)%R;
 if(!r)return g[a][j];
 assert(a<A);
 return g[a][j]+(g[a+1][j]-g[a][j])*r/R;
}
void bounds(int a,int t){
 int n=(t+1)%T;
 I l=X+R*a,u=l+R;
 I ulo[2],uhi[2];
 for(int j:{0,1}){
   I q0=p[a][j]+d[t],q1=p[a+1][j]+d[t]+2;
   assert(q0>X&&q1<X+A*R&&q1>q0);
   require(0,l+min(b[a][j],b2[a][j])*10000-q0-2,a,t);
   for(auto row:cr[a][j])require(1,row[0]*100-d[t]-I(W(row[1])*100*z[t]/S)-1,a,t);
   ulo[j]=W(S)*d[t]/(u+b[a][j]*10000-p[a+1][j]);
   uhi[j]=W(S)*d[t]/(l+b[a][j]*10000-p[a][j]-2)+1;
   assert(0<=ulo[j]&&ulo[j]<=uhi[j]&&uhi[j]<S);
   I ell[2]={e0[j][0],e0[j][1]};
   for(int r=(q0-X-1)/R;r<=(q1-X)/R;r++)for(int v:{0,1})for(auto m:loss[r][j][v]){
    assert(m[0]>0&&m[3]>=0);
    ell[v]=max(ell[v],max(m[1],m[2]+I(W(m[3])*z[n]/S)+1)+m[0]*d[n]/1000+1);
   }
   I L=S;
   for(int r=(q0-1)/S;r<=q1/S;r++) L=min(L,masslimit[r-36][j]*10000);
   for(int c:{a,a+1}){
     I q=p[c][j]+d[t],num=0,sum=0;
     for(int v:{0,1}){
       I hh=lerp(h,q,v)-d[n],rr=lerp(rh,q,v);
       assert(hh-ell[v]>23*S/10+500&&ell[v]<S/20);
       int w=j==v?7:1;
       num+=w*(I(W(rr+30)*S/(hh-300-ell[v]))+1);
       sum+=w*(I(W(hh+300)*S/(rr-30))+1);
     }
     require(2,I(W(8)*S*S/num)-h[c][j]-1+d[t]-5000,a,t);
     require(3,L-(sum/8+1)+h[c][j]-d[t]-5000,a,t);
   }
   I delta=max(I(0),d[t]-max(fit[a][j],fit[a+1][j])-1500);
   I ppm=delta*1000000/q1;
   terms[a][j].f=ppm*ppm;
 }
 for(int i:{0,1}){
   I lo=(7*h[a][i]+h[a][1-i])/8-d[t],hi=(7*h[a+1][i]+h[a+1][1-i])/8+2-d[t];
   int m=i?(a+1812<2025?8:4):(a+1812<2050?4:5);
   I charge=I(875*m*z[t]/10000000)+1;
   I best=S,pr=S;
   for(auto r:table[a][i]){
     I eta=r[0],correction=eta*(eta>0?hi:lo)/1000+1;
     pr=min(pr,r[9]-correction);
     for(int j:{1,5}){
       I x0=r[j]+I(W(r[j+1]-r[j])*(r[j+1]>r[j]?ulo[1]:uhi[1])/S)-1;
       I x1=r[j+2]+I(W(r[j+3]-r[j+2])*(r[j+3]>r[j+2]?ulo[1]:uhi[1])/S)-1;
       I x=x0+I(W(x1-x0)*(x1>x0?ulo[0]:uhi[0])/S)-1;
       best=min(best,x-correction-(j==1?0:charge));
     }
   }
   assert(best>=-S&&pr>=-S);
   terms[a][i].dr=best;terms[a][i].prev=pr;
 }
}
int main(){
 for(auto &r:masslimit)cin>>r[0]>>r[1];
 for(int a=0;a<=A;a++){
   cin>>lk[a];
   for(int j:{0,1}){
     cin>>p[a][j]>>h[a][j]>>rh[a][j]>>fit[a][j];
     if(a==A)continue;
     cin>>b[a][j]>>b2[a][j];
     for(auto &r:cr[a][j])for(auto &x:r)cin>>x;
     for(auto &v:loss[a][j])for(auto &r:v)for(auto &x:r)cin>>x;
     for(auto &r:table[a][j])for(auto &x:r)cin>>x;
   }
 }
 assert(cin);
 assert(p[0][0]>X&&p[A][1]+2+19*S/100<X+A*R);
 vector<I> plan={S/5000};
 while(plan.back()<19*S/100){
   I x=plan.back();
   I y=x<105*S/1000?x*1036/1000:x+(x<13*S/100?30000000:x<145*S/1000?20000000:7000000);
   plan.push_back(min(19*S/100,y));
 }
 for(int i=0;i<120;i++)plan.push_back(plan.back());
 while(plan.back()>plan.front())plan.push_back(max(plan.front(),plan.back()*105/100-21*S/1000));
 assert(plan.size()<T);
 fill(d,d+T,plan.front());copy(plan.begin(),plan.end(),d+T-plan.size());
 I Z=4*S;
 for(int t=2*T-1;t>=0;t--)z[t%T]=Z=d[t%T]+(94*Z+99)/100;
 assert(z[T-1]>d[T-1]&&z[T-1]>=d[T-1]+(94*z[0]+99)/100);
 using pair2=array<I,2>;
 vector<pair2> dist(N),nex(N),pred(N);
 for(int n=0;n<N;n++)for(int i:{0,1})pred[n][i]=lerp(p,X+step*n,i)-X;
 dist[(39*S-X)/step]={WGT/2,WGT/2};
 W mass=0,m1=0,m2=0,m3=0,md=0,mp=0,fit2=0;
 I low=X,up=X+A*R;
 for(int t=-WARM;t<T;t++){
   int r=(t+T)%T;
   if(t>=0){
     int a0=max(0,int((low-X-1)/R)),a1=min(A-1,int((up-X)/R));
     for(int a=a0;a<=a1;a++)bounds(a,r);
     for(int n=0;n<N;n++){
       if(!(dist[n][0]|dist[n][1]))continue;
       I y=X+step*n;
       int left=max(a0,int((y-X-70000000-1)/R)),right=min(a1,int((y-X+70000000)/R));
       assert(left<=right);
       for(int i:{0,1}){
         I prob=dist[n][i];if(!prob)continue;

         I df=S,dp=S,F=I(1)<<55;
         for(int j=left;j<=right;j++){
           df=min(df,terms[j][i].dr);dp=min(dp,terms[j][i].prev);
           F=min(F,7*terms[j][i].f+terms[j][1-i].f);
         }
         mass+=prob;m1+=W(y)*prob;
         m2+=W(lk[right+1])*prob;m3+=W(lk[left])*prob;
         md+=W(df)*prob;mp+=W(dp)*prob;
         fit2+=W(F)*prob;
       }
     }
   }
   I lo=lerp(p,low,0)+d[r]-700,hi=lerp(p,up,1)+d[r]+700;
   assert(X<lo&&lo<hi&&hi<X+A*R); low=lo;up=hi;
   fill(nex.begin(),nex.end(),pair2{0,0});
   for(int n=0;n<N;n++)if(dist[n][0]|dist[n][1])for(int j:{0,1}){
     int at=(pred[n][j]+d[r]+step/2)/step;
     assert(0<=at&&at<N);
     nex[at][j]+=(7*dist[n][j]+dist[n][1-j])/8;
   }
   swap(nex,dist);
 }
 for(int i=0;i<4;i++)cout<<"pointwise margin "<<i<<" in 1e-10 "<<margins[i]<<'\n';
 W total=W(WGT)*T;
 cout<<"period "<<T<<" active "<<plan.size()<<"\n";
 cout<<"missing mass in 1e-12 up "<<I((total-mass)*1000000000000LL/total+1)<<'\n';
 cout<<"mean stock center in 1e-10 "<<I(m1/total)<<'\n';
 cout<<"mean log lower in 1e-10 "<<I(m3/total)<<'\n';
 cout<<"mean log upper in 1e-10 "<<I(m2/total)+4<<'\n';
 cout<<"weighted drift in 1e-10 "<<I(md/total)<<'\n';
 cout<<"earlier drift in 1e-10 "<<I(mp/total)<<'\n';
 cout<<"fitted ppm squared "<<I(fit2/(8*total))<<'\n';
}
