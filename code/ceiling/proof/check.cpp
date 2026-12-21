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
X mx(X a,X b){return X(max(a.l,b.l),max(a.h,b.h));}
X mn(X a,X b){return X(min(a.l,b.l),min(a.h,b.h));}
X phi(X z,X r){return r/2-sq(mx(0,r-z))/(2*r);}
I low(I z,I r){I a=max(I(0),r-z);return r/2-ce(W(a)*a,2*r);}
int df;
struct Spline{
 int m;X w[4];
 Spline(X k){
   X t=(k-36)*df;
   m=t.l/S; t=t-m;
   assert(0<=m&&m<15*df&&t.h<=S);
   X a=1-t;
   w[0]=cb(a)/6;w[3]=cb(t)/6;
   w[1]=(4-6*sq(t)+3*cb(t))/6;w[2]=(4-6*sq(a)+3*cb(a))/6;
 }
 X operator()(const I *c){
   X v=0;for(int r=0;r<4;r++)v=v+F(c[m+r],A)*w[r];return v;
 }
};
X f;I c[14][63]={};
bool fit;
void read(string file){
 ifstream fin(file);I v;
 fin>>df>>v;assert(fin&&df>0&&df<=4&&v>=0&&v<=500*A);f=F(v,A);
 I a[][3]={{6001,391,241},{4001,901,1201},{4001,901,1201},{33,16,16},{401,161,221},{3001,801,1201},{7,4,6}};
 for(int j=0;j<14;j++)for(int i=0;i<15*df+3;i++){
   I *r=c[j];fin>>r[i];assert(fin&&abs(r[i])<=A*a[j/2][0]);
   if((j>=2&&j<=5)||(j>=8&&j<=11))assert(r[i]>=0);
   if(j==4||j==5)assert(r[i]<=2100*A);
   if(j==10||j==11)assert(r[i]<=1300*A);
   if(j>=12&&fit)assert(r[i]==0);
   if(i)assert(df*abs(r[i]-r[i-1])<=A*a[j/2][1]);
   if(i>=2)assert(df*df*abs(r[i]-2*r[i-1]+r[i-2])<=A*a[j/2][2]);
 }
 string w;assert(!(fin>>w));
}
const int NT=13;
int NK,NS;
struct Line{I t,v,l;};
struct Cell{int h,b[2];X B[2],g[2];Line z[2][2][10];X pen[2],eta[NT],d[2][NT][25],ej[6],jt[2][6][8][4];};
I ca[14],cb1[14];
struct Vert{I x,xup,cost[2],lin[NT][5],jlin[6][8],frac;int bin,id;I s;X u;};
struct Eval{X lo,up,d,x,extra;int id;};
const X a=F(11,100),r1=F(29,100),r2=F(5,100);
vector<Vert> side(const Cell& cell,X k,X *z,int i,int j){
 X h=H(k,j),r=rho(Y(k,j),k),p=F(975,1000)*k+Y(k,j)-h;
 X w=k+F(cell.b[j],1000000)-p,B=cell.B[j],g=cell.g[j];
 X cap=F(j?415778:433982,100000),smax=w+F(5,100*50*NK);
 for(int l=0;l<14;l++)smax=mn(smax,(B+g*X(cb1[l],cb1[l]))/(1+g*(1+X(ca[l],ca[l]))));
 assert(smax.h<w.l);assert(w.l>16*S/100&&smax.h>0&&smax.h<37*S/100&&p.l>36*S&&(p+smax).h<51*S);
 assert((avg(p,j)-h).l>0&&(avg(p,j)-h).h<S/50000);
 X prob=F(i==j?7:1,8),lam=F(i==j?96:80,100);
 X adj=fit?(j==0?35:37)*logR(F(j==0?3661:4246,100),k):z[12+j];
 auto eval=[&](I b){
   X s(b,b);W best=0;int l=0;
   for(int v=1;v<14;v++){W u=W(ca[v])*b-W(cb1[v])*S;if(u>best){l=v;best=u;}}
   X lo(fl(best),ce(best)),ub=(B-s)/g-s,up=mn(cap,ub);
   assert(lo.h<=up.l+1000&&lo.h<2*S);
   up=mx(up,lo);
   X d=avg(p+s,j)-h+s;
   X e=0;int m=0;
   for(int t=0;t<10;t++){
     auto u=cell.z[i][j][t];
     X ex=F(u.v,10000000000LL)+F(u.l,10000000000LL)*(s+lo)+F(u.t,1000)*s-F(loss[i][j],1000000000);
     if(ex.l>e.l)m=1+t;
     e=mx(e,ex);
   }
   assert(e.h-e.l<=1000);
   X x=(s+e)/r;
   assert(x.l>=0&&x.h<45*S/100&&d.l>0&&d.h<45*S/100&&(a*lo).h<=d.l);
   assert(ub.h-ub.l<1000&&(a*up-d).h-(a*up-d).l<2000);
   return Eval{lo,up,d,x,e/r,((l*11+m)*2+(ub.l<cap.l))*2+((a*up).l<d.l)};
 };
 vector<Vert> v;
 auto emit=[&](I b,Eval e){
    X s(b,b),q=p+s,u=s/w,C=h-s,D=e.d;
    Spline Q(q);X err=1000*logR(q,fit?k:p)-adj;assert(mag(err)<45*S);
    X base=sq(err)+Q(c[j])+Q(c[2+j])*D+Q(c[4+j])*phi(D,r1)+Q(c[10+j])*phi(D,r2);
    X M=Q(c[6+j]),N=Q(c[8+j]),cut=mn(e.up,mx(e.lo,D/a));
    Vert out;out.u=u;out.id=e.id;out.s=b;
    if(v.size()){
       auto &old=v.back();
       assert(b>=old.s&&(old.id==e.id||b-old.s<=100));
       assert(b-old.s<=(old.s<r2.l?S/NS:(3*(S/NS)/2)));
    }out.x=e.x.l;out.xup=e.x.h;
    assert(u.l>=0&&u.h<=S&&u.h-u.l<1000);
    out.bin=min(3,int(4*u.l/S));out.frac=4*u.l-out.bin*S;
    for(int m=0;m<2;m++){
      I val=-big;
      for(X y:{e.lo,e.up,cut}){
        X Z=lam*(s+y);
        X t=base+M*y+N*mn(D,a*y)-z[6+i]*Z-z[8+i]*(m?a*Z:e.x);
        if(i==j)t=t-f*cell.pen[i]*(s+y);
        val=max(val,(t*prob).h);
      }
      out.cost[m]=val;
    }
    for(int t=0;t<NT;t++){
       auto y=cell.d[i][t]+out.bin*5;
       X pay=f*cell.eta[t]*prob*C;
       if(j==0)for(int r0=0;r0<=4;r0++)
          out.lin[t][r0]=(f*(y[r0]+X(out.frac,out.frac)*(y[5+r0]-y[r0]))-pay).h;
       else out.lin[t][0]=-pay.l;
    }
    if(cell.h<2100)for(int t=0;t<6;t++){
       X pay=cell.ej[t]*prob*C;
       for(int n=0;n<8;n++){
          auto y=cell.jt[i][t][n];
          out.jlin[t][n]=(f*((y[2-j]-y[0])*u-pay+(n+1)*prob*e.extra)).h;
       }
    }
    v.push_back(out);
 };
 I b=0;auto e=eval(b);emit(b,e);
 while(b<smax.h){
   I end=min(smax.h,b+(b<r2.l?S/NS:(3*(S/NS)/2))); if(b<r2.l)end=min(end,r2.l);Eval last=eval(end);
   int count=0;
   while(e.id!=last.id&&end-b>100){
      assert(++count<100);
      I l=b,r=end;Eval el=e,er=last;
      while(r-l>100){
         I mid=(l+r)/2;auto g=eval(mid);
         if(g.id==el.id){l=mid;el=g;}else{r=mid;er=g;}
      }
      if(l>b)emit(l,el);
      if(r<end)emit(r,er);
      b=r;e=er;
   }
   b=end;e=last;emit(b,e);
 }
 return v;
}
struct Pair{I cost; X prod;};
struct Peak{I val=-big;int h=0,n=0;I s=0,t=0;};
Peak check(const Cell &u,int i){
 Peak best;
 I aa[6][8],delta[6][8];
 if(u.h<2100)for(int t=0;t<6;t++)for(int l=0;l<8;l++){
   auto d=u.jt[i][t][l];aa[t][l]=(f*d[0]).h;delta[t][l]=(f*(d[0]+d[3]-d[1]-d[2])).h;
 }
 for(int n=0;n<=NK;n++){
   X k=F(u.h*NK+n,50*NK);Spline K(k);X z[14];for(int l=0;l<14;l++)z[l]=K(c[l]);
   auto B=side(u,k,z,i,0),G=side(u,k,z,i,1);
   vector<Pair> prev(G.size()),cur(G.size());
   int last=6;
   for(int p=0;p<int(B.size());p++){
     auto &b=B[p];
     for(int q=0;q<int(G.size());q++){
       auto &g=G[q];I x=((i?1:7)*b.x+(i?7:1)*g.x)/8;
       I neg=z[i].l+fl(W(z[i+2].l)*x)+fl(W(z[i+4].l)*low(x,r1.l))+fl(W(z[i+10].l)*low(x,r2.l));
       cur[q]={max(b.cost[0]+g.cost[0],b.cost[1]+g.cost[1])-neg,b.u*g.u};
       if(!p||!q)continue;
       I top=big;int win=last;
       for(int r=0;r<NT;r++){
         int t=(last+r)%NT;I upper=-big;
         for(int v=0;v<2;v++)for(int w=0;w<2;w++){
           auto &e=(v?prev:cur)[q-w];
           auto &gg=G[q-w];auto line=B[p-v].lin[t]+gg.bin;
           I value=line[0]+ce(W(line[1]-line[0])*gg.frac);
           upper=max(upper,e.cost+value+gg.lin[t][0]+75000);
         }
         if(upper<top){win=t;top=upper;}
         if(top<=best.val)break;
       }
       last=win;
       if(top>best.val){
         const I cap=S/100;
         I xhi=ce(W(i?1:7)*b.xup+W(i?7:1)*g.xup,8);
         auto gain=[&](I v){
           v=min(cap,v);
           auto inc=[&](I r){I z0=max(I(0),r-xhi),d=min(v,z0);return fl(W(d)*(2*z0-d),2*r);};
           return fl(W(z[i+2].l)*v)+fl(W(z[i+4].l)*inc(r1.l))+fl(W(z[i+10].l)*inc(r2.l));
         };
         // Lower bound on the gap from taking the harmonic mean over regimes.
         I diff=min(35*S/1000,max({I(0),
           15*S/1000+fl(W(996)*B[p-1].s-W(1210)*g.s,1000),
          -17*S/1000+fl(W(996)*G[q-1].s-W(1210)*b.s,1000)}));
         I credit=fl(W(32)*diff*diff,1000*S);
         I raw=top,basecut=gain(credit);top-=basecut;
         if(u.h<2100&&f.l>0)
         for(int rr=0;rr<8&&top>best.val;rr++){int l=(5+rr)%8;
           for(int t=0;t<6;t++){
             I alt=-big;
             for(int v=0;v<2;v++)for(int w=0;w<2;w++){
               auto &e=(v?prev:cur)[q-w];I d=delta[t][l];
               I mix=ce(W(d)*(d<0?e.prod.l:e.prod.h));
               alt=max(alt,e.cost+aa[t][l]+B[p-v].jlin[t][l]+G[q-w].jlin[t][l]+mix);
             }
             I gap=max(I(0),raw-alt);
             if(gap==0)continue;
             I cross=credit+fl(W(S)*982*gap/1000,(l+1)*f.h);
             I cut=min(gap+basecut,gain(cross));
             top=min(top,raw-cut);
             if(top<=best.val)break;
           }
         }
       }
       if(top>best.val)best={top,u.h,n,b.u.h,g.u.h};
     }
     swap(prev,cur);
   }
 }
 return best;
}
int main(int argc,char **argv){
 assert(argc==5);fit=atoi(argv[2]);read(argv[1]);NK=atoi(argv[3]);NS=atoi(argv[4]);
 assert(4<=NK&&NK<=100&&NS>=50&&NS<=10000);
 for(auto &x:tab)for(I &a:x)cin>>a;
 bc[0]=1;for(int i=1;i<=9;i++)bc[i]=bc[i-1]*F(9-25*(i-1),25*i);
 for(int l=0;l<14;l++){cin>>ca[l]>>cb1[l];assert(0<=ca[l]&&ca[l]<5*S);}
 const int N=704;
 vector<Cell> grid(N);vector<array<Peak,2>> peaks(N);
 for(int n=0;n<N;n++){
   auto &u=grid[n];cin>>u.h>>u.b[0]>>u.b[1];assert(u.h==1811+n);
   for(int j=0;j<2;j++){I B,g,m;cin>>B>>g>>m;u.B[j]=F(B,100000000);u.g[j]=F(g,100000000);u.pen[j]=F(m,10000);}
   for(int i=0;i<2;i++)for(int j=0;j<2;j++)for(auto &x:u.z[i][j]){
       cin>>x.t>>x.v>>x.l;assert(x.v<=10*loss[i][j]);
   }
   for(int t=0;t<NT;t++){
      I eta;cin>>eta;assert(abs(eta)<=150);u.eta[t]=F(eta,1000);
      for(auto &d:u.d)for(auto &x:d[t]){I v;cin>>v;assert(cin);x=F(v,10000000000LL);}
   }
   if(u.h<2100)for(int t=0;t<6;t++){
      I eta;cin>>eta;assert(abs(eta)<=25);u.ej[t]=F(eta,1000);
      for(int l=0;l<8;l++)for(auto &d:u.jt)for(auto &x:d[t][l]){I v;cin>>v;assert(cin);x=F(v,10000000000LL);}
   }
 }
 string garbage;assert(!(cin>>garbage));
 #pragma omp parallel for schedule(dynamic,1)
 for(int n=0;n<N;n++)for(int i=0;i<2;i++)peaks[n][i]=check(grid[n],i);
 cout<<"witness "<<argv[1]<<" scale "<<S<<" cells "<<N<<" subdivisions "<<NK<<" "<<NS<<"\n";
 I sum=0;
 for(int i=0;i<2;i++){
   Peak p;
   for(int n=0;n<N;n++)if(peaks[n][i].val>p.val)p=peaks[n][i];
   cout<<"previous regime "<<i<<" maximum "<<p.val<<" index "<<p.h<<" substep "<<p.n<<" right u "<<p.s<<" "<<p.t<<"\n";
   sum+=p.val;
 }
 I ek=ce(W(5600)*S,8*(50*NK)*(50*NK))+ce(W(1)*401*S,2000*50*NK)+ce(W(31)*f.h,4000*50*NK);
 I es=ce(W(52000)*S,8*NS*NS)+S/5000;
 I upper=ce(sum,2)+ek+es;assert(upper>0);
 I ppm=0;while(W(ppm)*ppm*S<W(upper)*1000000)ppm++;
 cout<<"stock allowance "<<ek<<" saving allowance "<<es<<" scaled MSE upper "<<upper<<"\n";
 cout<<"RMSE ppm "<<ppm<<" scaled slack in ppm squared "<<I(W(ppm)*ppm*S-W(upper)*1000000)<<"\n";
 return 0;
}
