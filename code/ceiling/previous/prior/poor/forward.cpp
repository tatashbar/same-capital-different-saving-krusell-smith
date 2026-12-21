// Conditional probability of a low terminal asset in the comparison process.
#include <iostream>
#include <vector>
#include <cstdlib>
#include <algorithm>
using namespace std;
using I=long long;
constexpr int P[4][4]={{6048,4032,360,1080},{448,9632,24,1416},
                        {1080,360,3360,6720},{105,1335,280,9800}};
constexpr I Z=100000000,D=11520;
int main(){
 static_assert(sizeof(int)==4 && sizeof(I)==8);
 auto get=[](){I x;if(!cin.read((char*)&x,8))abort();return x;};
 int n=get(),L=get(),T=get(),h=get();
 if(n<=0||n>200000||L<=0||L>400||T<0||h<=0||h>=n)abort();
 vector<int> q(L*2);for(int &k:q){k=get();if(k<0||k>=L)abort();}
 vector<int> moves(4*L*n);if(!cin.read((char*)moves.data(),4*moves.size()))abort();
 for(int j:moves)if(j<0||j>=n)abort();
 vector<int> x(4*L*n),y(4*L*n);
 for(int i=0;i<4*L*n;i++)x[i]=(i%n<h)*Z;
 for(int t=0;t<T;t++){
   #pragma omp parallel for schedule(static)
   for(int j=0;j<4*L;j++){
    int v=j/L,idx=q[(v/2)*L+j%L]*n;
    for(int k=j*n;k<(j+1)*n;k++){
      I s=D-1;
      for(int w=0;w<4;w++)s+=I(P[v][w])*x[w*L*n+idx+moves[k]];
      y[k]=s/D;
    }
   }
   x.swap(y);
 }
 cout.write((char*)x.data(),4*x.size());
}
