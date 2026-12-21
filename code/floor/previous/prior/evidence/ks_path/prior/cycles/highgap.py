from check import Q, pr, B
e=Q('.000006')
l=Q('41.73')
h=Q('42.2')
def p(x,j):return Q('.95475')*(Q('.975')*x+pr(x,j)[0])-Q(['.9375','.9485'][j])
assert B*pr(l-e,1)[3]<Q('.9997')
assert pr(h+e,0)[5]<3 and pr(h+e,1)[5]<3
assert l+Q('.226')<Q('41.98')<p(h,0)-2*e
assert p(h,1)-2*e>h
assert pr(Q('36.23'),1)[3]*Q('.95475')<1
assert Q('.64')*(pr(Q('36.23'),0)[3]-Q('.975'))/Q('36.23')<Q('.0007')
M=10**9
N=8*10**6
assert Q(44,1)/(1+M*Q('.0003'))<Q('.001')
loss=Q('.001')+Q('.0007')*e*44*N/2+Q(100+44*(5000+12*10000),N)
slack=Q('37.397')-e-Q('35.8241')-loss
assert slack>Q('.14')
print('Mean margin exceeds',slack)
assert l+Q('.226')<Q('41.97')
assert p(h+Q('.226'),0)-(h+Q('.226'))>-Q('.23')
assert B*pr(l-Q('.226'),1)[3]<1
assert h-l+2*Q('.226')==Q('.922')
print('Gap cycle bounds passed.')
