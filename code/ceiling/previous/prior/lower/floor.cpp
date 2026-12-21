// Rational lower envelopes of household consumption, unit 1e-8.
// Compile with g++ -O3 -std=c++17 -fopenmp floor.cpp -o lower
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
// This kernel extends ks_path/forecast/floor.cpp with interpolation in K^8.
struct Row{int dest; I w,R[2],y[2];};
int main(){
    int M,N;
    cin>>M>>N;
    vector<I> grid(N);
    for(I& a:grid){cin>>a;if(a<S/1000||a>=90000*S)abort();}
    vector<array<Curve,4>> c(M),d(M);
    for(auto& row:c)for(auto& g:row)g.v.push_back({0,0});
    vector<array<Row,2>> info(M);
    int old=1;
    for(int stage=0;stage<2;stage++){
        int stride,it;
        cin>>stride>>it;
        if(stride<1||(M-1)%stride)abort();
        for(int m=0;m<M;m+=stride){
            if(m%old)c[m]=c[m/old*old];
            for(auto &r:info[m]){
                cin>>r.dest>>r.w;
                if(r.dest<0||r.dest%stride||r.dest+stride>=M||r.w<0||r.w>S)abort();
                for(auto& x:r.R){cin>>x;if(x<9*S/10||x>11*S/10)abort();}
                for(auto& x:r.y){cin>>x;if(x<0||x>6*S)abort();}
                if(!cin)abort();
            }
        }
        for(int t=0;t<it;t++){
            #pragma omp parallel for
            for(int m=0;m<M;m+=stride){
                for(auto& g:d[m]){g.v.clear();g.v.push_back({0,0});}
                for(int i=0;i<2;i++){
                    const Row &p=info[m][i];
                    int idx[4]={},idy[4]={};
                    for(I a:grid){
                        I term[4];
                        for(int j=0;j<4;j++){
                            I r=p.R[j/2];
                            I cash=Wide(r)*a/S+(j%2)*p.y[j/2];
                            I vl=c[p.dest][j].eval(cash,idx[j]);
                            I vr=c[p.dest+stride][j].eval(cash,idy[j]);
                            I v=(Wide(S-p.w)*vl+Wide(p.w)*vr)/S;
                            if(v<800)abort();
                            term[j]=(Wide(B)*r+v-1)/v;
                            if(term[j]>20000000000000000LL)abort();
                        }
                        for(int h=2*i;h<2*i+2;h++){
                            Wide den=0;
                            for(int j=0;j<4;j++)den+=Wide(W[h][j])*term[j];
                            I w=Wide(100)*11520*B*S/(99*den);
                            d[m][h].add(a+w,w);
                        }
                    }
                }
            }
            c.swap(d);
            if((t+1)%150==0)cerr<<"Stage "<<stage<<" updates: "<<t+1<<endl;
        }
        old=stride;
    }
    for(auto& row:c)for(auto& g:row){
        for(auto& p:g.v)cout<<p.x<<" "<<p.y<<" ";
        cout<<"\n";
    }
}
