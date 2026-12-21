// Check a lower and an upper margin for D at s=0, independently of the search.
#define main certificate
#include "check.cpp"
#undef main
int main(){
 for(auto &x:tab)for(I &a:x)cin>>a;
 bc[0]=1;for(int i=1;i<=9;i++)bc[i]=bc[i-1]*F(9-25*(i-1),25*i);
 I l=S,h=0;
 for(int n=1811;n<=2515;n++)for(int j=0;j<2;j++){
   X k=F(n,50),p=F(975,1000)*k+Y(k,j)-H(k,j),D=avg(p,j)-H(k,j);
   assert(D.l>S/100000&&D.h<S/50000);
   l=min(l,D.l);h=max(h,D.h);
 }
 cout<<"Stock knots D at zero, scale "<<S<<" lower "<<l<<" upper "<<h<<"\n";
 return 0;
}
