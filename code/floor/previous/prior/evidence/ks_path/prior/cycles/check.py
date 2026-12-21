from fractions import Fraction as Q
B=Q('.99')
def pr(k,j):
 k=Q(k);z=Q(99+2*j,100);l=Q(15+j,15)
 Y=(z**25*k**9*l**16)
 low,high=0,100*10**9
 while high-low>1:
  mid=(high+low)//2
  if Q(mid,10**9)**25<=Y:low=mid
  else:high=mid
 yl,yh=Q(low,10**9),Q(high,10**9)
 return (yl,yh,Q('.975')+Q('.36')*yl/k,Q('.975')+Q('.36')*yh/k,Q(32,45)*yl/l,Q(32,45)*yh/l)
def verify():
 a,h=Q('36.23'),Q(120)
 for j in [0,1]:
  ra=pr(a,j)[3]
  assert ra<Q('1.015') and pr(h,j)[2]>B
  assert pr(a,j)[4]>Q('2.5') and pr(h,j)[5]<4
  assert Q('.64')*(ra-Q('.975'))/a<Q('.0007')*B
  assert Q('.36')/a<Q('.01')
 # Upper tangent at 70 evaluated at the two endpoints.
 v=pr(70,1)
 for k in (a,h):assert v[1]-Q('1.75')+(v[2 if k<70 else 3]-1)*(k-70)<Q('3.12')
 assert B*(Q('.0693')+Q('.0007'))==Q('.0693')
 print('Log sensitivity <= .0793')
 print('Two-cycle coefficient', Q('.0007')*120+Q('.04')+Q('.27')*Q('3.12'))
 assert Q('.0007')*120+Q('.04')+Q('.27')*Q('3.12')<1
 for j in (0,1):
  assert B*pr(Q('42.2'),j)[3]<1
 assert Q('.95475')*(Q('.975')*Q('42.2')+pr(Q('42.2'),1)[0])-Q('.9485')>Q('42.2')
 assert Q('.875')/(B*Q('1.015'))>Q('.86')
 assert Q('.009')/Q('1.86')<Q('.005')
 assert 26*(1-1/Q('1.015'))+Q('3.25')<2*(1+Q('.875')/Q('1.015'))
 assert Q('253.488799')-Q('.005')>Q('253.48')
 assert 99*Q('.04')*Q('.005')<Q('.02')
 assert 8-Q(7)/Q('1.015')<Q('1.11')
 assert Q('257.408371')-Q('1.015')*(Q('1.11')*Q('.02')+7*Q('.01'))>Q('257.3')
 assert Q('257.30')-Q('3.9')>253
 assert Q('253.48')-Q('3.9')>249
 assert Q('.99')*pr(a,0)[4]+Q('2.398662')-Q('2.853')>Q('2.08')
 assert (1-B)*Q('1.015')*100+Q('.01')*(Q('2.75')+Q('285.3'))<4
 def d(x):return Q('.005')*(Q('.0007')*x+Q('.04')+Q('.28')*Q('.01')*(Q('1.015')*x+Q('2.75')+Q('285.3')))
 assert d(100)<Q('.01') and d(100)/(100-80)<Q('.001')
 assert Q('.999')*Q('2.08')>2
 assert Q('.999')*Q('36.23')>Q('31.015066')
 assert (B*pr(a,0)[3]-1)*80<Q('.098662')
 print('Low bad two-cycle estimates passed.')
 for j in (0,1):
  r=pr(a,j)[3]
  assert Q('.64')*(r-Q('.975'))<Q('.026')
  assert Q('.36')*pr(a,j)[5]/a<Q('.026')
 assert B**100<Q('.5')
 assert Q('.026')*(2+10/a)<Q('.06')
 for r,h in enumerate([Q('3.7'),Q('1.5'),Q('1.05')],1):
  assert Q('.0793')*(h+Q(84,10000))<Q('.08')*h
  assert Q('.08')*h*Q('3.12')*r<1
  if r==1:ratio=Q('.052')+Q('.08')*h*Q('3.12')
  else:
   assert Q('3.12')*r*h<10
   ratio=(B*Q('1.015'))**2*r*h*(Q('.06')+Q('.08')*Q('3.12'))
  assert ratio<1
  print('Finite amplification, word length',r,'factor',h,'contradiction coefficient',ratio)
if __name__=='__main__':verify()
