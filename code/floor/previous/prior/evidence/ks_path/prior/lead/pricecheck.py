from fractions import Fraction as Q
def out(k,j,up=0):
 v=Q(k)**9*Q([99,101][j],100)**25*Q(16,15)**(16*j)
 s=10**14
 l,h=0,10*s
 while h-l>1:
    a=(l+h)//2
    if a**25*v.denominator<=v.numerator*s**25:l=a
    else:h=a
 assert Q(l,s)**25<=v<Q(h,s)**25
 return Q(l+up,s)
def R(k,j,up=0):return Q('.975')+Q('.36')*out(k,j,up)/k
def p(k,j):return Q('.95475')*(Q('.975')*k+out(k,j))-Q(['.9375','.9485'][j])
def test(item,v):
 print(item,'margin in billionths rounded down',v*10**9//1)
 if v<=0:raise ArithmeticError(item)
lo,hi=map(Q,['36.23','43.65'])
test('return floor',R(hi,0)-Q('1.0067'))
test('extra good floor',p(Q('43.02'),1)-Q('42.98'))
for i in (0,1):
 test('shock '+str(i)+' displacement spread',min(p(x,i)-x for x in (lo,hi))+Q('.29')-Q(['.0104','.226'][i])-Q('.0003'))
 test('shock '+str(i)+' short rise',min(p(x,i)-x for x in (lo,Q('37.398')))+Q('.06')-Q(['.0104','.226'][i])-Q('.0003'))
for cap,t,target in [(330,295,310),(310,285,300)]:
 u=Q(0)
 for a in range(4220,4350):
    x=Q(a,100)
    u=max(u,t,R(x,0,1)*(8*t-7*(t+Q('.64')*out(x,1))/R(x,1,1))-Q('.64')*out(x,0))
 test('pass from '+str(cap)+' to '+str(target),target-u-Q('13.5'))
r=Q('1.0067')
test('sum of cumulative deviations',Q('13.5')-26*(Q('.46')+Q('.0003')*r/(r-1)))
test('truncated reversal',Q('13.5')-26*Q('.45')-100/r**620)
