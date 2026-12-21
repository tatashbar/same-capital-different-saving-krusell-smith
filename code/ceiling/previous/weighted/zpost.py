from pathlib import Path
from itertools import product
a=[list(map(int,s.split())) for s in Path('z.out').read_text().splitlines()]
b=[list(map(int,s.split())) for s in Path('upper.txt').read_text().splitlines()]
assert len(b)==704*2*13
done=0
with open('zupper.txt','w')as f:
 for (h,t,i),row in zip(product(range(1811,2515),[-150,-100,-50,-25,-10,-5,0,5,10,25,50,100,150],[0,1]),b,strict=True):
  assert row[:3]==[h,i,t] and len(row)==7
  if t>50 or (t>5 and h<2050) or (t==-150 and h>=2150):
   gamma=(8 if h<2025 else 4) if i else (4 if h<2050 else 5)
   print(h,i,t,*[d+87500*61*gamma for d in row[3:]],file=f)
  else:
   c=a[done];done+=1
   assert c[:3]==[h,i,t] and len(c)==7
   assert max(c[3:])-min(c[3:])<10**9
   print(h,i,t,*[d+2500 for d in c[3:]],file=f)
assert done==len(a)
print('Checked',done,'binned triples and',len(b)-done,'uniform triples.')
print('Largest binned corner range in units 1e-10',max(max(r[3:])-min(r[3:]) for r in a))
