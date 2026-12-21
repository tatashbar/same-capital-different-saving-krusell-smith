#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
using namespace std;
using I=int64_t;
using W=__int128_t;
constexpr int N=703*500+1, X=1812*500, D=2000000, T=480;
constexpr I S=I(1)<<60;
using Grid=array<I,2>;
struct record{W M=0,A=0,B=0;};
vector<array<record,2>> scores(N);
Grid p[704],cf[704],levels[704];
I cd[704][2][13],clip[704];
constexpr I mult[]={-150,-100,-50,-25,-10,-5,0,5,10,25,50,100,150};
I ll[704],sched[T];
void report(string name,W z) {
 assert(-(W(1)<<62)<z && z<(W(1)<<62));
 cout<<name<<" "<<I(z)<<"\n";
}
int main(){
 int period; cin>>period; assert(period==T);
 for(I &x:sched){cin>>x;assert(250000<=x && x<=26400000);}
 for(int a=0;a<=703;a++){
  cin>>p[a][0]>>p[a][1]>>ll[a]>>cf[a][0]>>cf[a][1]>>clip[a];
  for(int i=0;i<2;i++){
    cin>>levels[a][i];
    for(I &v: cd[a][i])cin>>v;
  }
  assert(cin);
 }
 vector<Grid> prob(N),nextp(N),target(N),fitceil(N);
 vector<I> cap(N),logk(N);
 for(int n=0;n<N;n++){
  int a=n/500,r=n%500,b=min(703,a+1);
  for(int i=0;i<2;i++){
   target[n][i]=p[a][i]*(500-r)+p[b][i]*r-X*I(D);
   fitceil[n][i]=cf[a][i]*(500-r)+cf[b][i]*r+20*500;
  }
  logk[n]=(ll[a]*(500-r)+ll[b]*r)/500;
  cap[n]=16900000LL*500+I(X+n-906250)*28000;
 }
 prob[39*25000-X]={S/2,S/2};
 Grid drift[704],joint[704];
 W mass=0,mean=0,logsum=0,dsum=0,fit=0;
 for(int step=0;step<3*T;step++){
  I z=sched[step%T]*500;
  if(step>=2*T){
   I v=sched[(step+1)%T];
   for(int a=0;a<703;a++)for(int i=0;i<2;i++){
    I lo=levels[a][i]-min(clip[a+1],v)-4011;
    I hi=levels[a+1][i]-min(clip[a],v)+4011;
    I best=10000000000LL;
    for(int m=0;m<13;m++){
      I multm=mult[m];
      I q=cd[a][i][m]-multm*(multm<0?lo:hi)/10-1;
      best=min(best,q);
    }
    assert(best>=-10000000000LL && best<10000000000LL);
    drift[a][i]=best;
   }
   for(int a=0;a<703;a++)for(int i=0;i<2;i++) joint[a][i]=min(drift[a][i],drift[max(a-1,0)][i]);
  }
  fill(nextp.begin(),nextp.end(),Grid{0,0});
  for(int n=0;n<N;n++) {
   if(!(prob[n][0]|prob[n][1]))continue;
   I lift=min(z,cap[n]);
   for(int i=0;i<2;i++){
    I w=prob[n][i]; if(!w)continue;
    I u=target[n][i]+lift;
    int b=u/D,r=u%D;assert(0<=b && b+1<N);
    I a1=(w/D)*r+(w%D)*r/D;
    I v=D-r;
    I a0=(w/D)*v+(w%D)*v/D;
    assert(0<=a0 && 0<=a1 && a0+a1<=w);
    nextp[b][i]+=a0;nextp[b+1][i]+=a1;
    if(step>=2*T){
     W m=a0+a1;
     int offset=b-n+15000;
     assert(offset>=0 && offset<25000);
     auto &s=scores[n][i];
     s.M+=m;s.A+=m*offset+a1;
     s.B+=m*offset*offset+W(a1)*(2*offset+1);
     mass+=m;
     mean+=m*(X+n);
     logsum+=m*logk[n];
     assert(b+1<N-1);
     dsum+=W(a0)*joint[b/500][i]+W(a1)*joint[(b+1)/500][i];
     I e=max(I(0),(lift-fitceil[n][i])/D-2);
     I den=X+n+10000;
     fit+=(m*e*e*1000000000000LL)/(den*den);
    }
   }
  }
  for(int n=0;n<N;n++){
   I a=nextp[n][0],b=nextp[n][1];
   assert(a>=0 && b>=0 && a+b<=S);
   prob[n][0]=(7*a+b)/8;
   prob[n][1]=(a+7*b)/8;
  }
 }
 W total=W(S)*T;
 assert(mass<=total && (total-mass)*1000000000<=total*3);
 W vv=0;
 for(int n=0;n<N;n++)for(int i=0;i<2;i++){
  auto s=scores[n][i];
  if(!s.M)continue;
  W t=s.A/s.M;
  W low=s.B-2*t*s.A+t*t*s.M-s.M;
  W den=X+n+10000;
  if(low>0) vv+=low/(den*den);
 }
 report("discarded mass, 1e-12 up",((total-mass)*1000000000000LL+total-1)/total);
 report("mean stock on submeasure, 1e-8 down",mean*4000/total);
 report("mean log stock chord on submeasure, 1e-10 down",logsum/total);
 report("mean drift lower on submeasure, 1e-10 down",dsum/total);
 report("any rule squared ppm lower on submeasure",vv*1000000000000LL/total);
 report("fitted squared ppm lower on submeasure",fit/total);
}
