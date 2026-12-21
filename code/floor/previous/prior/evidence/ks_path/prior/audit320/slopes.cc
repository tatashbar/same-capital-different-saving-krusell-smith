// Verify (6) by propagating a minimum necessary difference between the
// two slopes, without sorting vertices or constructing their convex hull.
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <utility>
#include <vector>
using namespace std;
using Z=__int128;
using I=long long;
constexpr I U=10000000000000LL; // consumption and slopes
constexpr I S=10000000000LL; // wage value and prices
constexpr int P[][4]={{6048,4032,360,1080},{448,9632,24,1416},{1080,360,3360,6720},{105,1335,280,9800}};
I get(){I z;cin>>z;assert(cin);return z;}
using Vec=vector<I>;
struct Pair{I x,y;}; // wage-value shift, consumption increment
I margin;
I solve(const vector<Pair>& a,const vector<Pair>& b,I spacing){
    Z bonus=Z(margin)*S;
    I gap=0,sol[2]={};
    for(int n=0;;n++){
        assert(n<500);
        Z loss=bonus+(Z(gap)*spacing+3)/4;
        I lo[]={0,0},hi[]={U,U};
        for(int i=0;i<2;i++){
            for(Pair v:(i?b:a)){
                Z rem=Z(v.y)*S-loss;
                if(!v.x){assert(rem>=0);continue;}
                if(v.x>0){
                    assert(rem>=0);
                    if(Z(hi[i])*v.x>rem)hi[i]=rem/v.x;
                }else if(Z(lo[i])*v.x>rem){
                    assert(Z(U)*v.x<=rem);
                    lo[i]=(-rem-v.x-1)/(-v.x);
                }
            }
            assert(lo[i]<=hi[i]);
        }
        if(lo[1]-hi[0]<=gap){
            sol[0]=hi[0];sol[1]=lo[1];break;
        }
        gap=lo[1]-hi[0];
    }
    // Direct final verification of each vertex, independent of search.
    Z least=Z(U)*S;
    for(int i=0;i<2;i++)for(Pair v:(i?b:a)){
        assert(0<=sol[i]&&sol[i]<=U);
        Z slack=Z(v.y)*S-Z(sol[i])*v.x-(Z(max(I(0),sol[1]-sol[0]))*spacing+3)/4;
        least=min(least,slack);
    }
    assert(least>=bonus);return least/S;
}
int main(){
  margin=get();assert(margin>0);int n=get(),levels=get()+1,stocks=get()+1;
  assert(n>=400&&n<700&&levels>=5&&levels<=21&&stocks<=8&&stocks>=5);
  Vec x(n);
  for(int i=0;i<n;i++){I z=get();assert(z>=0&&z<=26000000000LL);x[i]=z*100000;assert(i?x[i]>x[i-1]:!x[i]);}
  vector<vector<Vec>> c(4,vector<Vec>(levels,Vec(n)));
  for(auto& h:c)for(auto& row:h)for(int i=0;i<n;i++){
      I z=get();assert(z>=0&&z<=26000000000LL);row[i]=z*100000;
      assert(i?(row[i]>row[i-1]&&row[i]<x[i]):!row[i]);
  }
  vector<Vec> H(2,Vec(levels));
  for(auto& v:H)for(I &t:v)t=get();
  vector<array<I,4>> prices(stocks);
  for(auto& t:prices)for(I &v:t)v=get();
  vector<Vec> HH(2,Vec(stocks*levels*levels));
  for(auto& row:HH)for(auto& y:row)y=get();
  auto J=[&](const Vec& row,I cash,I r){
    int k=upper_bound(x.begin(),x.end(),cash)-x.begin()-1;
    assert(k>=0);
    I v=row[k],q=cash-x[k];
    v+=k==n-1?q/100:I(Z(q)*(row[k+1]-row[k])/(x[k+1]-x[k]));
    assert(v>=10000000&&r>0&&r<2*S);
    return (Z(U)*U*r+Z(v)*S-1)/(Z(v)*S);
  };
  for(int state=0;state<4;state++){
    I least=U;auto &h=H[state/2];
    for(int i=1;i<n;i++){
      vector<vector<Pair>> arc(levels);
      for(int a=0;a<levels;a++){
        I target=c[state][a][i],sav=x[i]-target;
        int pos=0;
        for(auto p:prices){
          Z term[2][21];
          for(int j=0;j<2;j++){
            I w=Z(sav)*p[j]/S;
            for(int l=0;l<levels;l++){
              term[j][l]=P[state][2*j]*J(c[2*j][l],w,p[j])+P[state][2*j+1]*J(c[2*j+1][l],w+p[j+2]*(U/S),p[j]);
            }
          }
          for(int b=0;b<levels;b++)for(int g=0;g<levels;g++){
            Z bot=99*(term[0][b]+term[1][g]);
            Z y=Z(U)*U*1152000/bot;assert(0<y&&y<500*U);
            I coord=HH[state/2][pos++];if(!coord)continue;
            arc[a].push_back({coord-h[a],I(y)-target});
          }
        }
      }
      for(int l=1;l<levels;l++){
        assert(h[l]>h[l-1]);least=min(least,solve(arc[l-1],arc[l],h[l]-h[l-1]));
      }
    }
    cout<<least<<' ';
  }
  cout<<'\n';
}
