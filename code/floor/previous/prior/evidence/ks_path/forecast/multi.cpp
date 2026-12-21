// Upper bounds by monotone integer Euler iteration.
#include <array>
#include <vector>
#include <iostream>
#include <cstdlib>
#include <algorithm>
using namespace std;
using I=long long;
using Wide=__int128;
constexpr I S=100000000, B=100000000000LL;
constexpr int W[4][4]={{6048,4032,360,1080},{448,9632,24,1416},
                        {1080,360,3360,6720},{105,1335,280,9800}};
// Bound c at given cash using a global upper capital barrier.
int main(){
 int N;
 I R[2],y[2];int levels;cin>>N>>levels;

 vector<I> grid(N);
 for(auto &a:grid){cin>>a;if(a<0||a>1000*S)abort();}
 if(!cin||grid[0]!=0)abort();
 vector<array<I,4>> w(N),nw(N);
 // w bounds desired consumption at a specified saving level.
 for(int i=1;i<N;i++)w[i].fill(100000*S);
 vector<vector<array<I,4>>> hist; vector<array<I,4>> merged(N);
 for(int l=0;l<levels;l++){
 for(int reg=0;reg<2;reg++){
 int idx0;cin>>idx0;if(idx0<0||idx0>=l&&l)abort();
 if(l)w=hist[idx0];
 cin>>R[0]>>R[1]>>y[0]>>y[1];
 for(int j=0;j<2;j++)if(R[j]<9*S/10||R[j]>11*S/10||y[j]<=0||y[j]>7*S)abort();
 for(int t=1;;t++){
    if(t>10000)abort();
    bool changed=false;
    int idx[4]={};
    for(int i=1;i<N;i++){
        I a=grid[i],term[4];
        for(int j=0;j<4;j++){
            I r=R[j/2],cash=(Wide(r)*a+S-1)/S+(j%2)*y[j/2];
            int &k=idx[j];
            while(k+1<N&&grid[k+1]+w[k+1][j]<=cash)k++;
            I v=cash-grid[k];
            if(k+1<N)v=min(v,w[k+1][j]);
            if(v<=0)abort();
            term[j]=Wide(B)*r/v;
            if(term[j]<=0||term[j]>20000000000000000LL)abort();
        }
        for(int h=0;h<4;h++){
            Wide den=0;
            for(int j=0;j<4;j++)den+=Wide(W[h][j])*term[j];
            I val=(Wide(100)*11520*B*S+99*den-1)/(99*den);
            if(val>=100000*S)abort();
            I q=min(w[i][h],(val+9)/10*10);
            if(q<nw[i-1][h])abort();
            nw[i][h]=q;
            if(q<w[i][h])changed=true;
        }
    }
    w.swap(nw);
    if(!changed||l)break;
 }
 for(int i=0;i<N;i++){merged[i][2*reg]=w[i][2*reg];merged[i][2*reg+1]=w[i][2*reg+1];}
 }
 hist.push_back(merged);w=merged;
 for(int i=0;i<N;i++)if(grid[i]<=30*S)cout<<grid[i]<<" "<<w[i][0]<<" "<<w[i][1]<<" "<<w[i][2]<<" "<<w[i][3]<<"\n";
}
}
