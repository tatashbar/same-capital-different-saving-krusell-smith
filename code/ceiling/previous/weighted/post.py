from pathlib import Path
from itertools import product
a=[list(map(int,s.split())) for s in Path('main.txt').read_text().splitlines()]
assert len(a)==704*2*13
for (h,t,i),row in zip(product(range(1811,2515),[-150,-100,-50,-25,-10,-5,0,5,10,25,50,100,150],[0,1]),a,strict=True):
 assert row[:3]==[h,i,t] and len(row)==7
 assert max(row[3:])-min(row[3:])<10**9
for s in open('grid.dat'):
 lo,hi,lo2,hi2=map(int,s.split());assert min(hi-lo,hi2-lo2)>16*10**6
with open('upper.txt','w') as out,open('plain.txt','w')as out1:
 for h,i,t,*row in a:
  print(h,i,t,*[d+2500 for d in row],file=out)
  print(h,i,t,max(row),file=out1)
print('Checked',len(a),'stock-regime-coefficient triples and',4*len(a),'drift values.')
print('Largest corner range in units 1e-10',max(max(r[3:])-min(r[3:]) for r in a))
