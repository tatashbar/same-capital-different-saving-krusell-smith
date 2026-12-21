from common import *
from functools import lru_cache
from pathlib import Path
coef=[
[26873585912566,459879577426,-1984730557,26293260,-418270,5167],
[27084741763535,460901460774,-1995895607,26482204,-421735,5214]]
eps=Q('.00001')
cut=[Q(2123,S),Q(1382,S)]
def V(x,i,s):
 return s*eps+Q(sum(w*(x-36)**j for j,w in enumerate(coef[i])),10**13)
def Qij(i,j):return Q(7 if i==j else 1,8)
def check():
 for i in range(2):
  need(abs(V(36,i,0))<Q('2.72'))
  diff=sum(abs(w)*j*9**(j-1) for j,w in enumerate(coef[i]) if j>1)
  need(coef[i][1]-diff>=4*10**11 and coef[i][1]+diff<51*10**10)
  need(sum(abs(w)*j*(j-1)*9**(j-2) for j,w in enumerate(coef[i]) if j>1)<6*10**9)
  need(Q('1.014')>Q(price(36,i,True)[0],S)>Q(price(45,i)[0],S)>1)
  need(V(45,i,1)<Q('3.2') and V(36,i,-1)>Q('2.6'))
  need(F(36,i,False)-V(36,i,1)>36 and F(45,i,True)-V(45,i,-1)<45)
  mins=[]
  need(V(36,i,1)+Q(".009")<F(36,i,0))
  for m in range(901):
   k=Q(3600+m,100)
   mins.append(Q('.04525')*F(k,i,False)+Q(['.9375','.9485'][i])-V(k,i,1))
   need(Q(".04525")*F(k,i,1)+Q([".9375",".9485"][i])-V(k,i,1)<Q(".014"))
   for s in (-1,1):
    x=F(k,i,s>0)-V(k,i,s)
    h=sum(Qij(i,j)*V(x,j,s)*S/(beta*price(x,j,s<0)[0]) for j in range(2))-cut[i]
    mins.append(s*(V(k,i,s)-h))
  print('Residual at grid nodes lower bound x10^10',i,rnd(min(mins)*10**10))
  need(min(mins)>Q('.01')*Q('.01')**2/8)
  print('Corner lower and upper scaled x10^13',int(V(36,i,-1)*10**13),int(V(36,i,1)*10**13))
if __name__=='__main__':check()
def upper_input():
 levels=[Q(7200+i,200) for i in range(1801)]
 # project proxy successor to a common ceiling list, truncate list only if closed
 n=0; targets=[]
 for x in levels:
  target=[bisect_right(levels,F(x,j,1)-V(x,j,-1)) for j in (0,1)]
  if max(target)>=len(levels): raise ValueError
  targets.append(target)
  if max(target)<len(targets):break
 levels=levels[:len(targets)]
 print('Last capital upper level',levels[-1])
 step=[(1,500),(3,200),(6,100),(15,50),(40,20),(120,10),(300,2)]
 grid=[0]
 for x,t in step:
  grid+=list(range(grid[-1]+S//t,x*S+1,S//t))
 with open('limit.in','w') as f:
  print(len(levels),len(grid),220,file=f)
  print(*grid,file=f)
  for k,t in zip(levels,targets):
   print(*t,*[price(k,j)[0] for j in range(2)],*[price(k,j,True)[1] for j in range(2)],file=f)
if __name__=='__main__':upper_input()
