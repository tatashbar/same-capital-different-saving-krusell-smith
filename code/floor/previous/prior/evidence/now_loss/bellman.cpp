// Independent integer check of the weighted quadratic error in witness.txt.
#include <algorithm>
#include <array>
#include <fstream>
#include <iostream>
#include <cstdlib>
#include <vector>
using namespace std;
using I=long long;
using W=__int128_t;
constexpr I M=80,N=M*77,H=2000000,S=100000;
constexpr I z[2]={360032142713211,374856245627507};
void demand(bool v){if(!v)abort();}
I up(W p,W q){
 demand(q>0 && p>=0 && p/q<1000000000000000LL);
 return (p+q-1)/q;
}
using row=array<I,N+1>;
int main(){
 ifstream f("witness.txt");
 vector<row> V(12),Y(12),C(12),B(12);
 for(int i=0;i<12;i++){
    int d=i%2?37:35;
    I e[78];for(I &u:e){f>>u;demand(f.good()&&abs(u)<=80000);}
    I intercept=W(z[i%2]-359800000000000LL)*d*(500*M)*H/100000000000000000LL;
    demand(W(1001)*d*(500*M)*H<100000000000000000LL);
    for(I k=0;k<=N;k++){
       I j=min(k/M,76LL), b=k-M*j;
       I w=(M-b)*e[j]+b*e[j+1];
       Y[i][k]=intercept+k*(1000-d)*(H/1000)+w;
       C[i][k]=up(W(w)*w*S,M*M*1000000LL);
       demand(Y[i][k]>0&&Y[i][k]+2<N*H);
       if(k)demand(Y[i][k]>Y[i][k-1]&&Y[i][k]-Y[i][k-1]<H);
    }
 }
 I out=0,slope=0;
 for(int round=0;round<=480;round++){
   out=0;
   for(int i=0;i<12;i++){
      row w{},toll{};
      const auto &a=V[i<10?i+2:i],&b=V[1-i%2];
      for(I k=0;k<=N;k++){
         w[k]=7*a[k]+b[k];
         if(k&&round==480)slope=max(slope,abs(V[i][k]-V[i][k-1]));
      }
      for(I k=0;k<=N;k++){
         I y=Y[i][k],j=y/H,t=y%H;
         B[i][k]=C[i][k]+up(W(H-t)*w[j]+W(t)*w[j+1],8*H);
         demand(B[i][k]<10000000000000LL);
         out=max(out,B[i][k]-V[i][k]);
      }
      for(I k=0;k<N;k++){
         I l=Y[i][k],r=Y[i][k+1],j=r/H;
         if(l/H==j)continue;
         I c=j*H-l,d=r-j*H;
         I kink=max(0LL,2*w[j]-w[j-1]-w[j+1]);
         I allowance=up(W(c)*d*kink,W(8)*H*(r-l));
         toll[k]=max(toll[k],allowance);
         toll[k+1]=max(toll[k+1],allowance);
      }
      for(I k=0;k<=N;k++){
         B[i][k]+=toll[k];
         demand(B[i][k]<10000000000000LL);
         out=max(out,B[i][k]-V[i][k]);
      }
   }
   V.swap(B);
 }
 I bound=out+up(2*slope,H);
 cout<<"Excess, slope, corrected MSE at scale "<<S<<": "<<out<<" "<<slope<<" "<<bound<<endl;
 demand(bound<=1504640 && slope<=10000000);
}
