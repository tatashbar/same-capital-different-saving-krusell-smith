#include <algorithm>
#include <array>
#include <vector>
#include <iostream>
#include <sstream>
#include <fstream>
using namespace std;
using number=long long;
using big=__int128_t;
using Pair=array<number,2>;
constexpr number S=100000000, D=1000000000, H=S/4;
void check(bool test){if(!test)abort();}
number up(big a,big b){check(a>=0&&b>0&&a<big(1LL<<60)*b);return (a+b-1)/b;}
int main(int argc,char** argv){
  check(argc==3);
  bool m=string(argv[1])=="main";
  bool wide=string(argv[1])=="wide";
  int N=m?1600:4000;
  number lo=m?37304:37385,hi=m?43550:wide?120000:43800;
  vector<Pair> saved[2]={vector<Pair>(N+1),vector<Pair>(N+1)};
  number coeff[2]={};
  ifstream table(argv[2]);
  number l,good;
  int rows=0;
  while(cin>>l>>good){
    rows++;
    for(int i=0;i<2;i++){
      number R,Y;
      check(bool(cin>>R>>Y));
      check(R>=9*S/10&&R<2*S&&Y>0&&Y<6*S);
      if(good||!i)coeff[i]=max(coeff[i],99*R);
      for(int e=0;e<2;e++){
        string line;
        check(bool(getline(table,line)));
        if(i&&!good)continue;
        istringstream data(line);
        number x=0,y=0,nx=0,ny=0;
        check(bool(data>>nx>>ny)&&nx==0&&ny==0);
        bool end=false;
        for(int j=0;j<=N;j++){
          number cash=up(j*R,4)+e*Y;
          while(!end&&cash>nx){
            x=nx;y=ny;
            if(!(data>>nx)){check(data.eof());end=true;break;}
            check(bool(data>>ny)&&nx>x&&ny>=y&&ny-y<=nx-x&&100*(ny-y)>=nx-x);
          }
          number c=end?y+(cash-x)/100:nx==x?y:y+big(cash-x)*(ny-y)/(nx-x);
          check(c>=0&&c<=cash);
          saved[i][j][e]=max(saved[i][j][e],cash-c);
        }
      }
    }
  }
  string extra;
  check(!getline(table,extra)&&rows==(m?1562:wide?2860:2101));
  check(coeff[0]>100*S&&coeff[1]<100*S);
  vector<Pair> V(N+1),next(N+1);
  for(int j=0;j<=N;j++)V[j]={D*j/4,D*j/4};
  number slope=D;
  int bad=m?3000:15000, goodDates=m?6501:wide?11001:8001;
  for(int h=0;h<bad+goodDates;h++){
    int i=h>=bad;
    for(int e=0;e<2;e++){
      int u=!i?(e?448:6048):h==bad?(e?105:1080):(e?280:3360);
      number w=h==bad?1440:10080;
      auto mix=[&](int j)->big{return big(u)*V[j][0]+big(w-u)*V[j][1];};
      for(int j=0;j<=N;j++){
        number a=saved[i][j][e],k=a/H,dx=a%H;
        big numerator=k>=N?mix(N)*S+big(slope)*(a-N*H)*w:
             4*((H-dx)*mix(k)+dx*mix(k+1));
        next[j][e]=up(numerator,S*w);
      }
    }
    slope=up(big(slope)*coeff[i],100*S);
    V.swap(next);
    if(h+1==bad||h+1==bad+goodDates)
      cout<<argv[1]<<" "<<h+1<<" dates, zero input U E and slope (billionths) "<<V[0][0]<<" "<<V[0][1]<<" "<<slope<<endl;
  }
  number bound=up(40*(V[0][0]+24*V[0][1])+hi*slope,1000);
  cout<<"terminal upper and contradiction margin (billionths) "<<bound<<" "<<lo*(D/1000)-bound<<endl;
  check(bound<lo*(D/1000));
}
