// Conditional CDF by integer pullback, all sums rounded upward
#include <iostream>
#include <vector>
#include <cstdlib>
#include <algorithm>
using namespace std;
using I=long long;
int main(){
 static_assert(sizeof(int)==4 && sizeof(I)==8);
 auto get=[](){I x;if(!cin.read((char*)&x,8))abort();return x;};
 int n=get(),L=get(),T=get();I Z=get();
 if(!cin||n<=0||n>200000||L<=0||L>5000||Z!=1000000000000LL)abort();
 I a[4][2],d[4][2];
 for(int j=0;j<4;j++)for(int i=0;i<2;i++){
    a[j][i]=get();d[j][i]=get();if(a[j][i]<0||a[j][i]>d[j][i]||d[j][i]<=0||d[j][i]>10000)abort();}
 vector<int> q(L*2);for(int &k:q){k=get();if(k<0||k>=L)abort();}
 vector<int> look(4*L*n);if(!cin.read((char*)look.data(),4*look.size()))abort();
 for(int j:look){if(j<0||j>=n)abort();}
 vector<I> p(4*L*n),r(4*L*n),y(4*L*n);
 for(int j=0;j<4*n;j++){p[j]=get();if(!cin||p[j]<0||p[j]>Z)abort();}
 for(int l=1;l<L;l++)copy_n(p.begin(),4*n,p.begin()+l*4*n);
 for(int t=0;t<T;t++){
   #pragma omp parallel for schedule(static)
   for(int j=0;j<L*4;j++)for(int k=0;k<n;k++)y[j*n+k]=p[j*n+look[j*n+k]];
   #pragma omp parallel for schedule(static)
   for(int l=0;l<L;l++){
    const I *u=&y[q[2*l]*4*n],*v=&y[q[2*l+1]*4*n+2*n];
    for(int j=0;j<4;j++){
      const I a0=a[j][0],d0=d[j][0],a1=a[j][1],d1=d[j][1];
      I *w=&r[(4*l+j)*n];const I *z=&p[(4*l+j)*n];
      for(int k=0;k<n;k++){
       I x0=(a0*u[k]+(d0-a0)*u[k+n]+d0-1)/d0;
       I x1=(a1*v[k]+(d1-a1)*v[k+n]+d1-1)/d1;
       w[k]=min(z[k],max(x0,x1));
      }
    }
   }
   p.swap(r);
 }
 cout.write((char*)p.data(),8*p.size());
}
