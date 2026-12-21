#include <array>
#include <vector>
#include <iostream>
#include <cstdlib>
#include <algorithm>
#include <cassert>
using namespace std;
using I=long long;
using Z=__int128;
constexpr I S=100000000, B=100000000000LL;
constexpr int W[4][4]={{6048,4032,360,1080},{448,9632,24,1416},
                        {1080,360,3360,6720},{105,1335,280,9800}};
using Pt=array<I,4>;
struct Row{int dest[2];I R[2],y[2];};
int main(){
 int M,N,it; cin>>M>>N>>it;
 vector<I>s(N);for(auto&v:s)cin>>v;
 vector<Row> rows(M);
 for(auto&p:rows){
  for(auto&v:p.dest){cin>>v;assert(v>=0&&v<M);}
  for(auto&v:p.R){cin>>v;assert(v>S&&v<2*S);}
  for(auto&v:p.y){cin>>v;assert(v>2*S&&v<3*S);}
 }
 assert(cin&&s[0]==0&&is_sorted(s.begin(),s.end())&&s.back()<=300*S);
 // discounted wages from its next aggregate node.
 vector<Pt> h(M),q(M);
 for(auto&a:h)a.fill(500*S);
 for(int t=0;t<2200;t++){
  for(int m=0;m<M;m++)for(int k=0;k<4;k++){
    int u=rows[m].dest[k/2];auto&p=rows[u];
    I sum=0;
    for(int j=0;j<4;j++){
     I cash=h[u][j]+j%2*p.y[j/2],r=p.R[j/2];
     sum+=W[k][j]*I((Z(S)*cash+r-1)/r);
    }
    q[m][k]=(sum+11519)/11520;assert(q[m][k]<=h[m][k]);
  }
  h.swap(q);
 }
 for(auto v:h[0])cerr<<v<<" ";cerr<<endl;
 vector<vector<Pt>> a(M,vector<Pt>(N)),b=a;
 for(auto&v:a)for(int i=1;i<N;i++)v[i].fill(10000*S);
 for(int t=0;t<it;t++){
  #pragma omp parallel for num_threads(4)
  for(int m=0;m<M;m++){
   auto &p=rows[m];auto&v=a[m]; int idx[4]={};
   for(int i=1;i<N;i++){
    I term[4];
    for(int j=0;j<4;j++){
     I r=p.R[j/2];I cash=(Z(r)*s[i]+S-1)/S+(j%2)*p.y[j/2];
     int&k=idx[j];while(k+1<N&&s[k+1]+v[k+1][j]<=cash)k++;
     I c=min(cash-s[k],(cash+h[m][j]+99)/100);
     if(k+1<N)c=min(c,v[k+1][j]);
     assert(c>0);
     term[j]=Z(B)*r/c;
     assert(term[j]>0&&term[j]<20000000000000000LL);
    }
    for(int j=0;j<4;j++){
      Z den=0;
      for(int k=0;k<4;k++)den+=Z(W[j][k])*term[k];
      I val=(Z(100)*11520*B*S+99*den-1)/(99*den);
      assert(val>0&&val<1000*S);
      b[m][i][j]=val;
    }
   }
  }
  #pragma omp parallel for num_threads(4)
  for(int m=0;m<M;m++){
    auto&v=a[m];auto&u=b[rows[m].dest[0]];auto&w=b[rows[m].dest[1]];
    for(int i=1;i<N;i++)for(int j=0;j<4;j++){
      v[i][j]=min(v[i][j],j<2?u[i][j]:w[i][j]);
      assert(v[i][j]>=v[i-1][j]);
    }
  }
  if(t%25==0||t+1==it){
   cerr<<"round "<<t+1<<endl;
   for(int j=0;j<2;j++){
    cout<<t+1<<" "<<j<<" "<<h[0][j];
    for(int i=0;i<N;i++)cout<<" "<<a[0][i][j];cout<<endl;
   }
  }
 }
}
