#include <bits/stdc++.h>
using namespace std;
struct Branch{double a,c,x,e,v[2],idx[2],t,s;};
double phi(double x,double r){double z=max(0.,r-x);return r*.5-z*z/(2*r);}
extern "C" void sep(int N,int T,int i,int price,double f,double r,double bound,Branch *in,double *et,double *dr,double *jm,double *jj,double *g,double *ret){
 for(int l=0;l<N;l++){
   auto b=in+l*T;auto gg=b+N*T;auto z=g+14*l+i;double best=-1.e20;
   auto d0=dr+l*13*2*25+i*25;auto J=jj+l*6*8*2*4+4*i+(price-1)*8;
   for(int u=0;u<T;u++){
    auto x=b[u];int k=min(3,(int)(4*x.a));double kf=4*x.a-k;
    double data[13][5];for(int t=0;t<13;t++)for(int p=0;p<5;p++){
     auto w=d0+t*50+k*5+p;data[t][p]=*w+kf*(w[5]-*w)-x.c*et[t];
    }
    for(int v=0;v<T;v++){
     auto y=gg[v]; int q=min(3,(int)(4*y.a));double qf=y.a*4-q;
     double D=1e6;
     for(int t=0;t<13;t++){auto w=data[t]+q;D=min(D,*w+(w[1]-*w)*qf-y.c*et[t]);}
     double H=D;
     for(int t=0;t<6;t++){
       auto w=J+t*64;
       double low=w[0]*(1-x.a)+w[2]*x.a,high=w[1]*(1-x.a)+w[3]*x.a;
       H=min(H,low+y.a*(high-low)-jm[t]*(x.c+y.c)+price*(x.e+y.e));
     }
     double d=min(.035,max({0.,.015+.996*x.s-1.21*y.s,-.017+.996*y.s-1.21*x.s}));
     for(int o=0;o<2;o++){
        double X=x.x+y.x+.032*d*d+(o?.982*(D-H)/price:0.);
        double core=f*(o?D:H)-bound-z[0]-z[2]*X-z[4]*phi(X,.29)-z[10]*phi(X,r);
        for(int m=0;m<2;m++){
           double val=core+x.v[m]+y.v[m]-(m?0:z[8]*X);
           if(val>best){
             best=val;auto a=ret+6*l;a[0]=val;a[1]=x.t;a[2]=y.t;a[3]=x.idx[m];a[4]=y.idx[m];a[5]=o;
           }
        }
        if(D==H)break;
     }
    }
   }
 }
}
