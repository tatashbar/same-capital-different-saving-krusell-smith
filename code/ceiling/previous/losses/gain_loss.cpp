#include <algorithm>
#include <iostream>
#include <fstream>
#include <cassert>
#include <array>
using namespace std;
using I=long long;
using W=__int128;
constexpr I S=100000000,D=200,N=20*D;
constexpr int NT=10;
const I U[2][2][2]={{{3,2},{1,1}},{{3,7},{1,1}}};
const I V[2][2][2]={{{5,45},{4,60}},{{4,96},{3,36}}};
const I et[NT]={1,2,5,10,15,25,40,65,100,160};
I fl(W n,W d){assert(d>0); W r=n/d-(n%d<0);assert(r>=-100000000000000000LL&&r<=100000000000000000LL);return I(r);}
I ce(W n,W d){return -fl(-n,d);}
I rootfloor(I n){
    I lo=S,hi=2*S;
    while(hi-lo>1){I t=(lo+hi)/2;if(t*t<=n)lo=t;else hi=t;}
    assert(lo*lo<=n&&hi*hi>n);return lo;
}
struct Profile{
    I h,j,r,y,ut,delta,hhi;
    I lo[2][N+1],up[N+1];
};
I mass[4][N+1];
int main(){
    ios::sync_with_stdio(false);
    ifstream in("profiles.bin",ios::binary);
    ifstream bonuses("bonuses.bin",ios::binary);
    I root[NT];
    for(int ti=0;ti<NT;ti++)root[ti]=rootfloor(S*S+(S*S/1000)*et[ti]);
    for(int h=1811;h<=2514;h++){
      in.read((char*)mass,sizeof mass);
      for(auto &m:mass){ I a=0;for(I r:m){assert(r>=0&&r<=S);a+=r;}assert(a==S);}
      Profile pp[2];
      static_assert(sizeof(Profile)==sizeof(I)*(7+3*(N+1)));
      in.read((char*)pp,sizeof pp); assert(in);
      I gg[2][2][2][N+1];bonuses.read((char*)gg,sizeof gg);assert(bonuses);
      for(int i=0;i<2;i++)for(int j=0;j<2;j++){
        auto &d=pp[j];assert(d.h==h&&d.j==j&&d.r>=S&&d.ut<=102*S/100&&d.ut>=d.r);
        W totals[NT]={},tops[NT]={};
        for(int e=0;e<2;e++){
          auto M=mass[2*i+e];
          I wgt=(i ? (e?96:4):(e?90:10));
          I u=U[i][j][e],v=V[i][j][e],w=v-u;
          I cumulative[NT]={},marks[NT],cum1[NT]={},m1[NT];
          for(I n=N;n>=0;n--){
             I c0=gg[j][0][0][n],c1=gg[j][1][0][n],g0=gg[j][0][1][n],g1=gg[j][1][1][n];
             assert(g0>=0&&g1>=0&&g0<=S&&g1<=S);
             assert(0<=c0&&c0<=c1&&c1<=5*S&&c1>S);
             // extra 1e-5 per asset for a cell straddling two stock slices
             I up=n==N ? c1 : d.up[n+1]+ce(W(1000)*(n+1),D);
             assert(c0<=up && up<=5*S);
             I a=(v*c1*S)/(u*c1+w*c0);
             I b=max(S,(v*c1*S)/(u*c1+w*up));
             for(int ti=0;ti<NT;ti++){
                I t=et[ti],z=n==N?S:max(b,min(root[ti],a));
                assert(z>=S&&z*u<=v*S);
                W A=W(S)*S+(S*S/1000)*t;
                W B0=(A-W(z)*z)*u*w;
                W B1=A*w*w-W(v*S-u*z)*(v*S-u*z);
                assert(B1>=0);
                I x=fl(B0*(B0<0?up:c0)+B1*c1,W(v)*w*S*S);
                x-=ce(W(t)*d.ut*(n+(n<N)),1000*100*D);
                I bonus=fl(max(W(0),B0)*g0+B1*g1,W(v)*w*S*S);
                if(n==N||x<marks[ti])marks[ti]=x;
                if(n==N||x+bonus<m1[ti])m1[ti]=x+bonus;
                assert(m1[ti]>=marks[ti]&&m1[ti]<S);
                cum1[ti]+=m1[ti]*M[n];
                assert(0<=marks[ti]&&marks[ti]<S);
                cumulative[ti]+=marks[ti]*M[n];
             }
          }
          for(int ti=0;ti<NT;ti++){totals[ti]+=W(wgt)*cumulative[ti];tops[ti]+=W(wgt)*cum1[ti];}
        }
        for(int ti=0;ti<NT;ti++){
          I t=et[ti];
          I f=fl(totals[ti],S)+fl(W(t)*(W(d.r)*h-W(50)*d.hhi),50000);
          W delta=tops[ti]-totals[ti];
          I b=fl(10*delta,61*S);
          f-=ce(6*delta,10000*S);
          cout<<h<<" "<<i<<" "<<j<<" "<<t<<" "<<f<<" "<<b<<"\n";
        }
      }
    }
    assert(in.peek()==EOF&&bonuses.peek()==EOF);
}
