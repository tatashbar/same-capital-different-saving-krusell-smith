from fractions import Fraction as F
from pathlib import Path
from csv import reader
S=10**8
H=[[3086039386405,386476108944,-11665537651,1115200847,-136638177,19624045,-2806123],[3108067579326,387250267245,-11725861499,1122473200,-137471681,19862327,-2990069]]
def base(k,i):
  v=F(99+2*i,100)**25*(k**9)*F(16,15)**(16*i)
  l,h=0,10*S
  while h-l>1:
    x=(l+h)//2
    if x**25<=v*S**25:l=x
    else:h=x
  assert l**25<=v*S**25<h**25
  c=sum(F(m,10**12)*((k-45)/9)**a for a,m in enumerate(H[i]))
  return (F(39,40)*k*S+l-c*S)//1-10
def go():
  for n,row in enumerate(reader(open('improved.csv'))):
    if n<12 or n>715:continue
    h,r,b,g=map(int,row);assert h==n+1799 and r==h+1
    for i,s in enumerate([b,g]):
      print(*[v for k in [F(h,50),F(h+1,50)] for v in [base(k,i),int(k*S)+s*100]])
if __name__=='__main__':go()
