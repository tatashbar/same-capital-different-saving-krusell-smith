from pathlib import Path
from itertools import product
fees=[-150,-100,-50,-25,-10,-5,0,5,10,25,50,100,150]
def load(file,fine=False):
 rows=[list(map(int,s.split())) for s in Path(file).read_text().splitlines()]
 keys=product(range(1811,2100 if fine else 2515),fees[:4] if fine else fees,[0,1])
 for (h,t,i),row in zip(keys,rows,strict=True):
    assert row[:3]==[h,i,t] and len(row)==28
 return rows
def merge():
 a=load('mesh.txt')
 n=0
 for row in load('fine.txt',True):
    h,i,t=row[:3]
    old=a[(h-1811)*26+2*fees.index(t)+i]
    assert old[:3]==row[:3]
    for j in range(3,28):
       if old[j]>row[j]:
          old[j]=row[j]
          n+=1
 print('Additional fine mesh nodes and improvements',289*8*25,n)
 return a
def convexify(x):
 for _ in range(100):
   changed=False
   for d in [1,5]:
     for n in range(25):
       if 0<n//d%5<4:
          a=(x[n-d]+x[n+d]+1)//2
          if a<x[n]:
             x[n]=a; changed=True
   if not changed:break
 h=[v+(n//5-2)**2+(n%5-2)**2 for n,v in enumerate(x)]
 assert all(h[n-d]+h[n+d]>=2*h[n] for d in [1,5] for n in range(25) if 0<n//d%5<4)
 return h
def run(a,outfile):
 mx=my=mz=0;gain=0
 with open(outfile,'w')as out:
  for row in a:
    raw=row[3:]
    h=convexify(raw[:])
    gain+=sum(1 for u,v in zip(h,raw)if u<v)
    mx=max(mx,4*max(abs(h[n]-h[n-d]) for d in [1,5] for n in range(25) if n//d%5))
    my=max(my,16*max(abs(h[n]-h[n-1]-h[n-5]+h[n-6]) for n in range(25) if n%5 and n//5))
    mz=max(mz,max(h)-min(h))
    print(*row[:3],*[v+2500 for v in h],file=out)
 print('Mesh rows and values',len(a),len(a)*25)
 print('Largest absolute partials in 1e-10, first and mixed',mx,my)
 print('Largest row range in 1e-10',mz)
 print('Nodes strictly improved during convexification',gain)
 assert mx<=750000000 and my<=6000000000
if __name__=='__main__':
 for s in open('grid.dat'):
   lo,hi,lo2,hi2=map(int,s.split());assert min(hi-lo,hi2-lo2)>16*10**6
 run(merge(),'upper.txt')
