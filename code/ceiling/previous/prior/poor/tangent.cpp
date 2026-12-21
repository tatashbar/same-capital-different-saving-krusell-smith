// Integer upper policy certificate. The chosen support need not minimize.
#include <algorithm>
#include <iostream>
#include <vector>
#include <cstdlib>
using namespace std;
using I=long long;
using W=__int128;
constexpr I S=100000000, D=11520;
constexpr I P[4][4]={{6048,4032,360,1080},{448,9632,24,1416},
                        {1080,360,3360,6720},{105,1335,280,9800}};
I ceildiv(W n,W d){if(d<=0||n<0||n>W(10000000000000000LL)*d)abort();return (n+d-1)/d;}
struct Line{I m,b;W eval(I x) const {return W(x)*m+W(b)*S;}};
struct Curve{
 vector<Line> f;
 void append(Line g) {
  if(g.m<=0||g.m>S||g.b<0||g.b>5000*S)abort();
  while(f.size()){
    Line l=f.back();
    if(l.m<=g.m) return;
    if(l.b>=g.b){f.pop_back();continue;}
    if(f.size()<2)break;
    Line a=f[f.size()-2];
    if(W(l.b-a.b)*(l.m-g.m)<W(g.b-l.b)*(a.m-l.m))break;
    f.pop_back();
  }
  f.push_back(g);
 }
 Line at(I cash,int& k)const{
   while(k+1<(int)f.size()&&f[k+1].eval(cash)<=f[k].eval(cash))k++;
   return f[k];
 }
};
struct Point{ Curve c[4]; };
struct Transition{int q;I r[2],y[2];};
int main(){
 int n,L,A,T; cin>>n>>L>>A>>T;
 vector<I> s(n);for(I &x:s){cin>>x;if(x<=0||x>500*S) abort();}
 vector<Transition> d(2*L);
 for(auto &v:d){cin>>v.q>>v.r[0]>>v.r[1]>>v.y[0]>>v.y[1];if(!cin||v.q<0||v.q>=L) abort();
 for(int i=0;i<2;i++)if(v.r[i]<S*9/10||v.r[i]>S*11/10||v.y[i]<=0||v.y[i]>=4*S)abort();}
 vector<Point> cur(L),nxt(L);for(auto& c:cur)for(auto &g:c.c)g.append({S,0});
 for(int t=-A;t<T;t++){
 int count=t<0?1:L;
 #pragma omp parallel for schedule(static) if(count>4)
 for(int l=0;l<count;l++){
    for(int h=0;h<4;h++){nxt[l].c[h].f.clear();nxt[l].c[h].append({S,0});}
    for(int i=0;i<2;i++){
      const auto &v=d[t<0?0:2*l+i]; if(t<0&&v.q!=0)abort();
      const auto &src=cur[v.q];int k[4]={};
      for(I a:s){
       I m[4],b[4],z[4],alpha[4];
       for(int j=0;j<4;j++){
         I r=v.r[j/2], y=(j%2)*v.y[j/2],x=ceildiv(W(r)*a,S)+y;
         Line f=src.c[j].at(x,k[j]);m[j]=f.m;b[j]=ceildiv(f.eval(y),r);
         z[j]=ceildiv(W(m[j])*a,S)+b[j];
       }
       I low=*min_element(z,z+4);
       if(low<=0)abort();
       for(int j=0;j<4;j++)alpha[j]=100000*low/z[j];
       for(int h=2*i;h<2*i+2;h++){
         I sum=0;W u=0,w=0;
         for(int j=0;j<4;j++){
           I term=P[h][j]*alpha[j];sum+=term;
           u+=W(term)*alpha[j]*m[j];w+=W(term)*alpha[j]*b[j];
         }
         W den=W(99)*sum*sum;
         I U=ceildiv(100*D*u,den), V=ceildiv(100*D*w,den);
         nxt[l].c[h].append({ceildiv(W(S)*U,S+U),ceildiv(W(S)*V,S+U)});
       }
      }
    }
 }
 if(t<0)cur[0]=nxt[0];else cur.swap(nxt);
 if(t==-1)for(int l=1;l<L;l++)cur[l]=cur[0];
 }
 for(const auto &p:cur)for(const auto &g:p.c){
   for(const auto &f:g.f)cout<<f.m<<" "<<f.b<<" ";
   cout<<"\n";
 }
}
