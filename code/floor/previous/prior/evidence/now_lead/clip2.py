from offset2 import *
B=F(1100)
G=B*F(1105,1111)
cb,cg=F('0.035'),F('0.037')
t,T=bracket(F('42.2'),F('3.7424202210'))
b0,b1=bracket(F('36.61'),F('3.6003214271'))
g0,g1=bracket(F('42.46'),F('3.7485624562'))
def forecast(i,x):return x+([cb,cg][i]*([b1,g1][i]-x)+[B,G][i]/10**6)
verify(forecast(1,F('3.741'))<t and forecast(1,t)-t<F('.00133'))
verify(ex(F('3.741'))>F('42.14') and ex(b0+B/35000)>F('37.385'))
coef=35000*B+37000*G;alpha=coef/284501078
verify(0<alpha<1)
V=(B*B+G*G)/2
upper=V+7800000+alpha*(3760000-284501078*F('3.71006'))+35000*B*b1+37000*G*g1
bias=(V-(coef*F('3.698149057834')-35000*B*b0-37000*G*g0)/2)/B
# Backward dynamic programming on a finer grid starting at 3.58
D=12500;low=D*358//100;N=D*36//100+1
def idx(i,n):
    j=-((-forecast(i,F(low+n,D))*D)//1)-low
    verify(0<=j<N);return j
J,K=[[idx(i,n) for n in range(N)] for i in [0,1]]
u=[0]*N;v=[int((low+n)*1000>=3735*D) for n in range(N)]
for _ in range(220):
    u,v=[7*u[l]+v[l] for l in J],[7*v[l]+u[l] for l in K]
q=F(u[-1]+v[-1],2*8**220)
verify(q<F('.112') and bias-1330*(q+F(50,210)**2)>50)
from pathlib import Path
csv=Path('../ks_path/forecast/forecast.csv').read_text().splitlines()
verify(max(int(s.split(',')[-1]) for s in csv[1:] if 2107<=int(s.split(',')[0])<=2110)<=310000)
verify(F(310000,42140000)<F('.0074') and upper+F(1330*(14800-1330),16)<2930**2)
print('backward probability ceiling in millionths',-(-q*10**6//1))
y=F('1.01')**25*F('42.20')**9*F(16,15)**16
verify(y>((F('42.20')+F('.9485'))/F('.95475')-F('.975')*F('42.20'))**25)
