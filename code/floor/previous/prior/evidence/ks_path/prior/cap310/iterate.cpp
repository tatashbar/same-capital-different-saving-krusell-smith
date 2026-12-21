#include <iostream>
#include <vector>
#include <algorithm>
using namespace std;
using I=long long;
using Z=__int128;
const I S=100000000,B=100000000000;
const I W[2][4]={{6048,4032,360,1080},{448,9632,24,1416}};
void need(bool b){if(!b)abort();}
struct Curve{
 vector<I>x,y;
 void add(I a,I b){
  need(x.empty()||a>x.back());need(b>=0&&b<=a&&a<=300*S);
  x.push_back(a);y.push_back(b);
 }
 I eval(I a,int& j)const{
  while(j+1<x.size()&&x[j+1]<=a)j++;
  need(a>=x[j]);
  if(j+1==x.size())return y[j]+(a-x[j])/100;
  Z n=Z(y[j+1]-y[j])*(a-x[j]);
  return y[j]+I(n/(x[j+1]-x[j]))-(n<0);
 }
};
int main(){
 vector<I> grid;
 for(I s=1;s<50;s++)grid.push_back(s*S/100);
 for(I s=10;s<=2400;s++)grid.push_back(s*S/20);
 for(int t=0;t<234;t++){
  int j,b,n; I r[2],w[2],up;
  cin>>j>>b>>n>>r[0]>>r[1]>>w[0]>>w[1]>>up;
  need(n==520&&j==3623+t%117&&b==t/117);
  for(int i=0;i<2;i++)need(r[i]>S&&r[i]<2*S&&w[i]>2*S&&w[i]<3*S);
  need(up>2*S&&up<3*S);
  vector<I>x(n);for(I& a:x)cin>>a;
  Curve c[4];
  for(auto& p:c)for(I a:x){I y;cin>>y;p.add(a,y);}
  need(bool(cin));
  for(int it=0;it<68;it++){
   Curve d[2];d[0].add(0,0);d[1].add(0,0);int idx[4]={};
   for(I s:grid){
    Z q[4];
    for(int i=0;i<4;i++){
     I v=c[i].eval(I(Z(r[i/2])*s/S)+(i%2)*w[i/2],idx[i]);
     need(v>0);q[i]=(Z(B)*r[i/2]+v-1)/v;
    }
    for(int e=0;e<2;e++){
     Z den=0;for(int i=0;i<4;i++)den+=W[e][i]*q[i];
     I y=Z(100)*11520*B*S/(99*den);
     d[e].add(s+y,y);
    }
   }
   for(int e=0;e<2;e++)swap(c[e],d[e]);
  }
  cout<<j<<" "<<b;
  for(int e=0;e<2;e++){
   int idx=0;
   for(I a=0;a<=100;a++){
    I cash=r[0]*a+e*up;
    cout<<" "<<cash-c[e].eval(cash,idx);
   }
  }
  cout<<endl;
 }
}
