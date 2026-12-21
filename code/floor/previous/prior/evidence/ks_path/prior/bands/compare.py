from common import *
from csv import reader
names=['all','cap','broad','broad-cap','strong','strong-cap']
def radii(mode):
 d=200 if mode=='fine' else 100
 with open(mode+'/bands.csv') as f:
  r=reader(f);next(r);rows=list(r)
 ans=[]
 for j in range(6):
  val,k,i=max((Q((int(x[3])-int(x[4+j]))*d,2*S*int(x[0])),Q(int(x[0]),d),x[2]) for x in rows)
  need(k==36 and i=='B')
  ans.append(val)
 return ans
print('class   base/main/fine numerators over 7200000000  | base main fine limit-lower limit-upper | realised-refinement maximum-total-gain  in percent/percentage points')
def fmt(x,up=True):
 n=rnd(x*10**8,up);return '%d.%06d'%(n//10**6,n%10**6)
for name,b,m,f,x in zip(names,radii('base'),radii('main'),radii('fine'),[1291203,925342,411170,407290,232018,231002]):
 lo=Q(x,10**8)
 print(name,*[int(a*7200000000) for a in (b,m,f)],' | ',*[fmt(a) for a in (b,m,f,lo,f)],' | ',fmt(m-f,False),fmt(m-lo))
