from cash import *
import numpy as np,csv
from pathlib import Path
Qmax=Q('6.1')
def table():
 c=[]
 for line in open('gain.dat'):
  m=np.fromstring(line,dtype=np.int64,sep=' ').reshape((-1,3))
  assert (m>=0).all() and np.max(m)<150*S and (m[0]==0).all() and np.all(np.diff(m[:,0])>0)
  c.append(m)
 assert len(c)==151*4
 return c
def lookup(m,x):
  t=m[:,0]
  z=np.searchsorted(t,x,side='right')-1
  assert z.min()>=0 and z.max()+1<len(t)
  y=m[z,1:];v=m[z+1,1:]
  w1=(t[z+1]-x)[:,None];w2=(x-t[z])[:,None]
  assert 0<=w1.min() and 0<=w2.min() and (w1+w2).max()<8*S and np.maximum(y,v).max()<6*S
  return (y*w1+v*w2)//(w1+w2)
def run():
 d=np.load('dist.npy')
 c=table()
 d=(d+9999)//10000
 d=np.diff(d,axis=2,prepend=0)
 assert d.min()>=0 and (d.sum(axis=2)==S).all()
 ix=np.arange(4001)
 maxD=0
 gmin=Q(1)
 bands=[list(map(int,r))for r in list(csv.reader(open('improved.csv')))[1:]]
 with open('credit.csv','w') as f:
  print('h,j,B,gamma',file=f)
  for h in range(1811,2515):
    l=Q(h,50);u=Q(h+1,50)
    idx=int((Q('50.3')-u)*20)
    k=(h-1800)//5
    t=Q(k+360,10);assert t<=l<=u<=t+Q('.1')
    w=rnd((l**8-t**8)/((t+Q('.1'))**8-t**8)*S)
    assert bands[h-1800][:2]==[h,h+1]
    for j in (0,1):
      z=u+Q(bands[h-1800][j+2],10**6)-p(u,j)
      assert z<Q('.366')
      maxD=max(maxD,z)
      r=price(u,j)[0];y=price(l,j)[1]
      m=(Q('.10'),Q('.04'))[j]
      a=H(u,j)-Q(r,100*S)*u
      b=Q(0)
      for e in (0,1):
        v=2*j+e
        x=r*ix//200+e*y
        left=lookup(c[4*k+v],x)
        right=lookup(c[4*k+v+4],x)
        lev=((S-w)*left+w*right)//S
        lev[:,0]-=(r*ix+19999)//20000
        assert np.abs(lev).max()<6*S
        val=d[idx,v]@lev
        assert val[1]>0
        sh=m if not e else 1-m
        a-=sh*Q(int(val[0]),S*S)
        b+=sh*Q(int(val[1]),S*S)
      a+=b*Q('.94')**120
      b/=Qmax
      assert a>0 and b>0
      gmin=min(gmin,b)
      print(h,j,rnd(a*S,True),rnd(b*S),sep=',',file=f)
      if h in [1811,1850,1900,2000,2100,2200,2300,2400,2500]: print(h,j,rnd(a*S,True),rnd(b*S))
 print('Maximum d up in 1e-8',rnd(maxD*S,True),'minimum gamma down in 1e-8',rnd(gmin*S))
if __name__=='__main__':run()
