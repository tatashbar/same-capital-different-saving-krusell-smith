// Enclose the two branch scores and the minimum of the household drift bounds.
#include <bits/stdc++.h>
using namespace std;
using I=long long;
using W=__int128;
const I S=10000000000000LL, A=10000000, big=8000000000000000000LL;
I fl(W a,I b=S){assert(b>0); W z=a/b-(a%b<0);assert(-big<z&&z<big);return I(z);}
I ce(W a,I b=S){return -fl(-a,b);}
struct X {
 I l,h;
 X(I n=0):l(n*S),h(n*S){}
 X(I a,I b):l(a),h(b){assert(a<=b);}
};
X F(I a,I b){return X(fl(W(a)*S,b),ce(W(a)*S,b));}
X operator+(X a,X b){return {a.l+b.l,a.h+b.h};}
X operator-(X a,X b){return {a.l-b.h,a.h-b.l};}
X operator*(X a,X b){
 W ll=W(a.l)*b.l,lh=W(a.l)*b.h,hl=W(a.h)*b.l,hh=W(a.h)*b.h;
 return {fl(min({ll,lh,hl,hh})),ce(max({ll,lh,hl,hh}))};
}
X operator/(X a,X b){
 assert(b.l>0);return {fl(W(a.l)*S,a.l<0?b.l:b.h),ce(W(a.h)*S,a.h<0?b.h:b.l)};
}
X sq(X a){return a*a;}
X cb(X a){return a*a*a;}
I mag(X a){return max(abs(a.l),abs(a.h));}
X logR(X a,X b){
 X t=(a-b)/(a+b),u=sq(t);assert(mag(t)<=S/5);
 X r(0);
 for(int n=21;n>=1;n-=2)r=F(2,n)+u*r;
 return t*r+X(-1,1);
}
I tab[2][16];
X bc[10];
X Y(X k,int j){
 int n=k.l/S;
 assert(36<=n&&n<=51);
 X t=(k-n)/n;
 assert(t.l>=0&&t.h<=S/35);
 X z=bc[9]; for(int m=8;m>=0;m--)z=bc[m]+t*z;
 I u=tab[j][n-36];return X(u,u+1)*(z+X(-1,1));
}
const I coef[2][7]={
 {3086039386405,386476108944,-11665537651,1115200847,-136638177,19624045,-2806123},
 {3108067579326,387250267245,-11725861499,1122473200,-137471681,19862327,-2990069}};
X H(X k,int j){
 X t=(k-45)/9, v=0;
 for(int m=6;m>=0;m--)v=v*t+F(coef[j][m],1000000000000LL);
 return v;
}
X rho(X y,X k){return F(99,100)*(F(975,1000)+F(36,100)*y/k);}
const int loss[2][2]={{54826,18563},{63790,19292}};
X avg(X q,int j){
 X u=0;
 for(int i=0;i<2;i++)u=u+F(i==j?7:1,8)*(H(q,i)-F(loss[j][i],1000000000))/rho(Y(q,i),q);
 return u;
}
X concave(X z){
 X u=F(3,10)-z; u={max(I(0),u.l),max(I(0),u.h)};
 return F(15,100)-sq(u)/F(6,10);
}
struct Spline{
 int m;X w[4];
 Spline(X k){
   X t=(k-36)*2;
   m=t.l/S; t=t-m;
   assert(0<=m&&m<30&&t.h<=S);
   X a=1-t;
   w[0]=cb(a)/6;w[3]=cb(t)/6;
   w[1]=(4-6*sq(t)+3*cb(t))/6;w[2]=(4-6*sq(a)+3*cb(a))/6;
 }
 X operator()(const I *c){
   X v=0;for(int r=0;r<4;r++)v=v+F(c[m+r],A)*w[r];return v;
 }
};
struct Proof{
 X f;I c[8][33]={};
 void read(string file,int N){
   ifstream fin(file);int m;I v;
   fin>>m>>v; assert(fin&&m==2&&v>=0&&v<=2000*A);f=F(v,A);
   for(int j=0;j<N;j++)for(int i=0;i<33;i++){
     I *r=c[j];fin>>r[i];assert(fin&&abs(r[i])<=A*(j<2?6000:j<6?4000:5));
     if(j>=2)assert(r[i]>=0);
     if(i)assert(2*abs(r[i]-r[i-1])<=A*(j<2?381:j<6?871:3));
     if(i>=2)assert(4*abs(r[i]-2*r[i-1]+r[i-2])<=A*(j<2?151:j<6?1101:4));
   }
   string w;assert(!(fin>>w));
 }
} P[2];
constexpr int NT=13,NK=8,NR=512,NB=32;
static_assert(NR%NB==0);
struct Cell{
 int h,b[2],eta[NT];I d[2][NT];
};
struct Side{
 I val[2][2][2][NT][NB];
};
void side(const Cell &c,int l,Side &s){
  X k=F(c.h*NK+l,50*NK);Spline K(k);
  X z[2][8];
  for(int r=0;r<2;r++)for(int i=0;i<8;i++)z[r][i]=K(P[r].c[i]);
  for(int j=0;j<2;j++){
    X y=Y(k,j),cash=F(975,1000)*k+y,p=cash-H(k,j),w=k+F(c.b[j],1000000)-p;
    X rr=rho(y,k),adj=(j==0?35:37)*logR(F(j==0?3661:4246,100),k);
    assert(p.l>36*S&&w.l>0&&w.h<S*4/10&&(p+w).h<51*S);
    assert(mag(avg(p,j)-H(k,j))<S/1000);
    for(int m=0;m<=NR;m++){
      X q=p+w*F(m,NR),C=cash-q,d=(q-p)/rr,D=avg(q,j)-C,hd=concave(d),hD=concave(D);
      Spline Q(q);
      X err[2]={1000*logR(q,k)-adj,1000*logR(q,p)-z[1][6+j]};
      for(int r=0;r<2;r++){
        const auto &u=P[r];
        X base=sq(err[r])+Q(u.c[j])+D*Q(u.c[2+j])+hD*Q(u.c[4+j]);
        I a[2];
        for(int i=0;i<2;i++)a[i]=(base-z[r][i]-d*z[r][i+2]-hd*z[r][i+4]).h;
        for(int t=0;t<NT;t++){
          I cost=(u.f*F(c.eta[t],1000)*C).l;
          for(int i=0;i<2;i++){
            auto &v=s.val[r][i][j][t];
            int b=m/(NR/NB);
            if(m%(NR/NB)==0){
              if(m>0)v[b-1]=max(v[b-1],a[i]-cost);
              if(m<NR)v[b]=a[i]-cost;
            }else v[b]=max(v[b],a[i]-cost);
          }
        }
      }
    }
  }
}
struct Bound{
 I v[2][2]={{-big,-big},{-big,-big}};
};
Bound check(const Cell &c){
 Side s[2];Bound g;
 side(c,0,s[0]);
 for(int l=1;l<=NK;l++){
   side(c,l,s[l%2]);
   for(int r=0;r<2;r++)for(int i=0;i<2;i++){
     I pen[NT];for(int t=0;t<NT;t++)pen[t]=(P[r].f*F(c.d[i][t],10000000000LL)).h;
     for(int x=0;x<NB;x++)for(int y=0;y<NB;y++){
       I best=big;
       for(int t=0;t<NT;t++){
         auto mix=[&](int u){
           auto &v=s[u].val[r][i];
           return ce(W(i?1:7)*v[0][t][x]+W(i?7:1)*v[1][t][y],8);
         };
         best=min(best,pen[t]+max(mix(0),mix(1)));
       }
       g.v[r][i]=max(g.v[r][i],best);
     }
   }
 }
 return g;
}
int main(){
  P[0].read("fit.txt",6);P[1].read("adjusted.txt",8);
  for(auto &x:tab)for(I &a:x)cin>>a;
  bc[0]=1;for(int i=1;i<=9;i++)bc[i]=bc[i-1]*F(9-25*(i-1),25*i);
  const int N=704;
  vector<Cell> grid(N);vector<Bound> bounds(N);
  for(int n=0;n<N;n++){
   auto &c=grid[n];cin>>c.h>>c.b[0]>>c.b[1];assert(c.h==1811+n);
   for(int t=0;t<NT;t++){
     cin>>c.eta[t]>>c.d[0][t]>>c.d[1][t];assert(cin&&abs(c.eta[t])<=150);
   }
  }
  #pragma omp parallel for schedule(dynamic,2)
  for(int n=0;n<N;n++)bounds[n]=check(grid[n]);
  cout<<"Scale "<<S<<" cells "<<N<<" subdivisions "<<NK<<" "<<NR<<" sectors "<<NB<<"\n";
  for(int r=0;r<2;r++){
    cout<<(r?"adjusted":"fitted")<<"\n";I sum=0;
    for(int i=0;i<2;i++){
      pair<I,int> peak={-big,-1};
      for(int n=0;n<N;n++)peak=max(peak,make_pair(bounds[n].v[r][i],1811+n));
      cout<<"previous regime "<<i<<" scaled maximum "<<peak.first<<" stock index "<<peak.second<<"\n";
      sum+=peak.first;
    }
    I ek=ce(W(5000)*S,8*(50*NK)*(50*NK)),eq=ce(W(22000)*S*16,8*100*NR*NR);
    I upper=ce(sum,2)+ek+eq;assert(upper>0);
    I ppm=0;while(W(ppm)*ppm*S<W(upper)*1000000)ppm++;
    cout<<"stock allowance "<<ek<<" next capital allowance "<<eq<<" scaled MSE upper "<<upper<<"\n";
    cout<<"RMSE ppm "<<ppm<<" scaled slack in ppm squared "<<I(W(ppm)*ppm*S-W(upper)*1000000)<<"\n";
  }
}
