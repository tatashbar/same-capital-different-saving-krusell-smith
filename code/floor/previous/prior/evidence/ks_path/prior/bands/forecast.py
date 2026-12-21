"""python3 forecast.py 39 B broad-cap main"""
from common import Q, F, S, need, rnd
from pathlib import Path
import csv,sys
classes=['all','cap','broad','broad-cap','strong','strong-cap']
def band(k,state,group,case='main'):
 need(36<=k<=45 and state in ('B','G') and group in classes and case in ('main','base','fine'))
 d=200 if case=='fine' else 100
 with (Path(__file__).parent/case/'bands.csv').open() as f:
  rows=csv.reader(f);next(rows)
  hits=[v for v in rows if int(v[0])<=d*k<=int(v[1]) and v[2]==state]
 lo=Q(max(int(v[4+classes.index(group)]) for v in hits),S)
 hi=Q(min(int(v[3]) for v in hits),S)
 need(0<lo<=hi)
 return lo,hi
if __name__=='__main__':
 k=Q(sys.argv[1]); i=int(sys.argv[2]=='G')
 a,b=band(k,*sys.argv[2:]);fl,fu=F(k,i,False),F(k,i,True)
 print('Consumption in',a,b)
 print('Capital in',fl-b,fu-a)
 print('Exact forecast is F_i(K) minus',(a+b)/2)
 print('Exact radius as fraction of current capital',(b-a)/(2*k))
 print('Exact radius scaled by 1e8 and rounded up',rnd((b-a)*10**8/(2*k),True))
