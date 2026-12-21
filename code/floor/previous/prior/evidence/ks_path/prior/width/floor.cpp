// Rational lower envelopes of household consumption, unit 1e-8.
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
struct Point{I x,y;};
struct Curve{
    vector<Point> v;
    void add(I x,I y){
        if(x<=v.back().x || y<v.back().y || x>100000*S || y>x)abort();
        while(v.size()>=2){
            Point p=v[v.size()-2],q=v.back();
            if(Wide(q.y-p.y)*(x-q.x)>Wide(y-q.y)*(q.x-p.x))break;
            v.pop_back();
        }
        if(y-v.back().y>x-v.back().x)abort(); if(100*(y-v.back().y)>=x-v.back().x)v.push_back({x,y});
    }
    I eval(I x,int& j)const{
        while(j+1<(int)v.size() && v[j+1].x<=x) j++;
        Point p=v[j]; if(x<p.x)abort();
        if(j+1==(int)v.size())return p.y+(x-p.x)/100;
        Point q=v[j+1];
        return p.y+Wide(q.y-p.y)*(x-p.x)/(q.x-p.x);
    }
};
struct Row{int dest[2]; I R[2],y[2];};
int main(){
    int M,N,it;
    cin>>M>>N>>it;
    vector<I> grid(N);
    for(I& a:grid){cin>>a;if(a<S/1000||a>=90000*S)abort();}
    vector<Row> info(M);
    for(auto &r:info){
        for(int& j:r.dest){cin>>j;if(j<0||j>=M)abort();}
        for(auto& x:r.R){cin>>x;if(x<9*S/10||x>11*S/10)abort();}
        for(auto& x:r.y){cin>>x;if(x<0||x>6*S)abort();}
    }
    if(!cin)abort();
    vector<array<Curve,4>> c(M),d(M);
    for(auto& row:c)for(auto& g:row)g.v.push_back({0,0});
    vector<vector<array<I,4>>> w(M,vector<array<I,4>>(N));
    vector<vector<int>> rev(M);
    for(int m=0;m<M;m++)for(int j:info[m].dest)rev[j].push_back(m);
    vector<int> active(M,1),changed(M);
    for(int t=0;;t++){
        if(t>=it) abort();
        fill(changed.begin(),changed.end(),0);
        #pragma omp parallel for num_threads(1)
        for(int m=0;m<M;m++){
            if(!active[m])continue; const Row &p=info[m];
            for(auto& g:d[m]){g.v.clear();g.v.push_back({0,0});}
            int idx[4]={};
            for(int i=0;i<N;i++){ I a=grid[i];
                I term[4];
                for(int j=0;j<4;j++){
                    I r=p.R[j/2];
                    I cash=Wide(r)*a/S+(j%2)*p.y[j/2];
                    I v=c[m][j].eval(cash,idx[j]);
                    if(v<800)abort();
                    term[j]=(Wide(B)*r+v-1)/v;
                    if(term[j]>20000000000000000LL)abort();
                }
                for(int h=0;h<4;h++){
                    Wide den=0;
                    for(int j=0;j<4;j++)den+=Wide(W[h][j])*term[j];
                    I value=Wide(100)*11520*B*S/(99*den);
                    value=value/10*10;
                    if(value>w[m][i][h]){changed[m]=1; w[m][i][h]=value;}
                    I q=w[m][i][h];
                    d[m][h].add(a+q,q);
                }
            }
        }
        fill(active.begin(),active.end(),0);
        for(int m=0;m<M;m++)if(changed[m])for(int b:rev[m])active[b]=1;
        if(count(active.begin(),active.end(),1)==0){cerr<<"Lower fixed round "<<t+1<<endl;break;}
        for(int m=0;m<M;m++)if(active[m])for(int h=0;h<4;h++)c[m][h]=d[info[m].dest[h/2]][h];
        if((t+1)%250==0)cerr<<"Updates: "<<t+1<<endl;
    }
    for(auto& row:c)for(auto& g:row){
        for(auto& p:g.v)cout<<p.x<<" "<<p.y<<" ";
        cout<<"\n";
    }
}
