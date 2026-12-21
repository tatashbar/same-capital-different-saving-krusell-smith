from offset import *
import offset
s=offset.s=1100
V=s*s*(1+k*k)/2
assert w>s*L
cap=7800000+V-term(cross,hiB,hiG)
bias=(V-term(Q('3.698149057834'),loB,loG)/2)/s
print('raw cap, bias floor',-(-cap//1),bias//1)
assert cap<7420000 and bias>307
T,U=logbracket(Q('42.20'))
x=Q('3.741')
assert (1-g)*x+g*hiG+s*k/10**6<T
assert (g*(hiG-T)*10**6+s*k)<1330
assert b*(logbracket(Q('37.385'))[1]-loB)<Q('.0011')
assert logbracket(Q('42.14'))[1]<x
lines=(Path('../ks_path/forecast/forecast.csv')).read_text().splitlines()
assert all(int(lines[j-1799].split(',')[3])<Q('.0074')*42140000 for j in range(2107,2111))
D=10**4
# A rounded upper process. Two equal regime masses before division by 2.
from collections import defaultdict
Y={(39400,i):1 for i in range(2)}
for n in range(220):
    Z1=defaultdict(int)
    for (q,i),mass in Y.items():
        m=q+[b,g][i]*(D*[hiB,hiG][i]-q)+D*s*[Q(1),k][i]/10**6
        j=-(-m//1)
        Z1[j,i]+=7*mass
        Z1[j,1-i]+=mass
    Y=Z1
prob=Q(sum(v for (q,i),v in Y.items() if i and q>=37350),2*8**220)
assert sum(Y.values())==2*8**220 and prob<Q('.112')
bound=prob+(Q(50,6000)/b)**2
gain=bias-1330*bound
up=cap+Q(1330*(2*7400-1330),16)
print('tail upper millionths, projected bias lower, squared cap upper',-(-prob*10**6//1),gain//1,-(-up//1))
assert gain>50 and up<2930**2
a=Q('42.2')
y=(a+Q('.00068')+Q('.9485'))/Q('.95475')-Q('.975')*a
assert y**25<Q('1.01')**25*a**9*Q(16,15)**16
assert cap+Q(1330*(2*7400-1330),16)<8500641
