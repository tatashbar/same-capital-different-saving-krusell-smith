from fractions import Fraction as Q
from math import factorial
from pathlib import Path
def need(z):
 if not z:raise ArithmeticError()
home=Path(__file__).resolve().parent
S=10**19
G=10**14
M=Q('3.710060')
def lo(x):return x.numerator//x.denominator
def high(x):return -lo(-x)
def logmid(t):
 def small(t):
  w=(t-1)/(t+1);need(abs(w)<=Q(1,3))
  return 2*sum(w**i/i for i in range(1,43,2))
 if t>=32: x=small(t/32)+5*small(Q(2))
 else:x=small(t)
 return Q(lo(x*S),S)
need(12*Q(1,3)**43/43/(1-Q(1,9))<Q(1,S))
def sec(z,n):
 a,b=0,2*S
 while b-a>1:
  c=(a+b)//2
  if c**n*z.denominator<=S**n*z.numerator:a=c
  else:b=c
 need(Q(a,S)**n<=z<Q(a+1,S)**n)
 return Q(a,S)
P=[[3086039386405,386476108944,-11665537651,1115200847,-136638177,19624045,-2806123],
[3108067579326,387250267245,-11725861499,1122473200,-137471681,19862327,-2990069]]
def bands():
 A=(Q('.99')**25,Q('1.01')**25*Q(16,15)**16)
 csv=(home.parent/'ks_path/forecast/forecast.csv').read_text().splitlines()
 need(len(csv)>=746)
 out=[]
 for t in range(1811,2545):
  j,b,*d=map(int,csv[t-1799].split(','))
  need(j==t and b==t+1)
  l,h=Q(j,50),Q(b,50)
  X=[(logmid(k)-Q('3.76')+Q(z*2,S))/Q('.18') for k,z in [(l,-1),(h,1)]]
  for i in (0,1):
   y=sec(A[i]*h**-16,25)
   poly=lambda k:sum(Q(a,10**12)*((k-45)/9)**n for n,a in enumerate(P[i]))
   need(-Q('.64')*y-Q('.039')+poly(h)/l<0)
   lower=Q('.975')+y-poly(h)/h
   upper=max(1+Q(d[i],10**6)/k for k in [l,h])
   U=[(logmid(k)+Q(z*2,S))/Q('.02') for k,z in [(lower,-1),(upper,1)]]
   out.append((i,*[z for a,b in (X,U) for z in [lo(G*a),high(G*b)]]))
 return out

class Pol(dict):
 def __add__(self,b):
  z=Pol(self)
  for p,q in cv(b).items():z[p]=z.get(p,0)+q
  return z
 __radd__=__add__
 def __neg__(self):return self*(-1)
 def __sub__(self,b):return self+-cv(b)
 def __rsub__(self,b):return cv(b)+-self
 def __mul__(self,b):
  z=Pol()
  for (h,k),v in self.items():
   for (i,j),u in cv(b).items():
    p=(i+h,j+k)
    z[p]=z.get(p,0)+u*v
  return z
 __rmul__=__mul__
 def __truediv__(self,b):return self*Q(1,b)
def cv(z):return z if isinstance(z,Pol) else Pol({(0,0):Q(z)})
def pp(x,coefs):
 y=cv(0)
 for a in reversed(coefs):y=y*x+a
 return y
def exp(x,n):return pp(x,[Q(1,factorial(j)) for j in range(n+1)])
def tail(x,n):
 x=Q(x)
 return x**(n+1)/(factorial(n+1)*(1-x/(n+2)))
need(tail("2.41",40)<Q(1,S) and tail(".1152",11)<Q(1,S) and tail(".02",9)<Q(1,S))
need(Q(2859)/Q("3.366388")<850 and Q(3583,1601)<Q("2.239"))
def model(i,V,L,w,label,B):
 X,U=Pol({(1,0):Q(1)}),Pol({(0,1):Q(1)})
 x=Q('3.76')+Q('.18')*X;u=Q('.02')*U;Y=X+U/9
 A=[Q('.99'),sec(Q('1.01')**25*Q(16,15)**16,25)][i]
 p=-Q('.64')*Q('3.76')
 s0=Q(lo(S*A*sum(p**k/factorial(k) for k in range(41))),S)
 s=s0*exp(-Q('.1152')*X,11)
 R=Q('.99')*(Q('.975')+Q('.36')*s)
 N=Q('.975')+s
 f=exp(u,9)
 g=exp(-u,9)
 t=logmid([Q('36.61'),Q('42.46')][i])
 e=u-([Q('.035'),Q('.037')][i]*(t-x) if label=='fits' else 0)
 sign=-1 if label=='low' else 1
 D=sign*10**6*e*e+w*(M-x)-B
 D+=pp(Y,[Q(7*a+b,8) for a,b in zip(V[i],V[1-i])])-pp(X,V[i])
 return R*D + (N-f)*pp(X,L) - R*(N*g-1)*pp(Y,L)
def center(z,a,b):
 need(-G<=a<=b<=G)
 p=a+b;d=b-a
 out=[z[-1]]
 for v in reversed(z[:-1]):
  out=[v+out[0]*p//(2*G)]+[(y*p+x*d)//(2*G) for x,y in zip(out,out[1:])]+[out[-1]*d//(2*G)]
 return out
def max1(z):
 a,b,c=z[:3]
 r=abs(b)+c
 if 2*c<-abs(b):r=-((-b*b)//(-4*c))
 return a+r+sum(map(abs,z[3:]))
def arr(f):
 n=max(h for h,k in f);m=max(k for h,k in f)
 need(max(n,m)<=40)
 return [[lo(Q(f.get((h,k),0))*S) for h in range(n+1)] for k in range(m+1)]
def test(f,x,y,u,v,depth=0):
 z=[center(t,x,y) for t in f]
 z=[center(t,u,v) for t in zip(*z)]
 def evalx(k):return max1([sum(q*k**j for j,q in enumerate(row)) for row in zip(*z)])
 mx=max(evalx(-1),evalx(1))+sum(j*(j-1)*sum(map(abs,row))//2 for j,row in enumerate(z))
 if mx<=-10**13 or depth>=5:return mx
 if depth%4!=3:
  h=(u+v)//2
  return max(test(f,x,y,u,h,depth+1),test(f,x,y,h,v,depth+1))
 h=(x+y)//2
 return max(test(f,x,h,u,v,depth+1),test(f,h,y,u,v,depth+1))
def run(cells,label,goal):
 src=(home/(label+'.txt')).read_text().splitlines()
 w=Q(int(src[0]),10**6)
 V=[list(Q(int(q),10**6) for q in r.split()) for r in src[1:]]
 L=V.pop();L[0]+=1
 print('coefficient sums',*[int(sum(map(abs,z))) for z in V+[L]],flush=True)
 need(len(V)==2 and 0<w<500 and all(sum(map(abs,z))<3000000 for z in V+[L]))
 need(len(L)==len(V[0])==len(V[1])<=9)
 for k in range(-1000,1000):
  z=center([lo(-S*t) for t in L],k*(G//1000),(k+1)*(G//1000))
  need(max1(z)<-S//100)
 f=[arr(model(i,V,L,w,label,Q(goal))) for i in range(2)]
 mx=max(test(f[i],x,y,u,v) for i,x,y,u,v in cells)
 print(label,goal,'max times 10^9 up',-((-mx)//(S//10**9)),flush=True)
 need(mx<=-10**13)
 adjust=Q(goal)+w*(Q("3.698149057834")-M)
 cap={"fits":2859**2,"hold":3583**2,"low":-1601**2}[label]
 need(10**6*adjust<=cap)
 print("adjusted signed squared ppm, up",high(10**6*adjust))
if __name__=='__main__':
 cells=bands()
 for label,b in [('fits','11.56'),('hold','14.8996'),('low','-1.5129')]:run(cells,label,b)
