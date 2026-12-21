from cash import *
import sys
assert Q(".366")/Q("6.1") <= Q(".95")*Q(".064")
u=Q(".366")*(Q(7,36)+Q(".0016"))
assert 1+u/(2*(1-u))<1/Q(".95")
n=120
grid=[S*i//1000 for i in range(1,30)]
while grid[-1]<100*S:grid.append(round(grid[-1]*Q('1.012')))
print(151,len(grid),n)
print(8400,1000,640)
print(*grid)
for row in open('cash.dat'):
 s=row.split(); print(len(s)//2,*s)
for i in range(151):
 k=Q(i+360,10)
 for j in range(2):
  for d in [0,Q('.366')]:
   v=min(Q(51),p(k,j)+d)
   l=min(149,int(v*10)-360)
   t=Q(360+l,10);u=t+Q(1,10)
   w=rnd((v**8-t**8)/(u**8-t**8)*S)
   print(l,w,*[price(v,z,True)[0] for z in [0,1]],*[price(v,z)[1] for z in [0,1]])
