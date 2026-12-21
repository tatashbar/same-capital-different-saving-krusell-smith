"""Supplement to K-S. Verify rational margins in the interval predecessor argument.
Requires archived R common.py and the existing verified fine or direct bands table.
"""
import sys
from pathlib import Path
import csv
P=Path(__file__).resolve().parent.parent/'ks_complete'
if not P.is_dir():P=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(P/'archive/reversals'))
sys.dont_write_bytecode=True
from common import Q, F, price, beta, S, need
def gap(name,val):
    need(val>0)
    print(name, 'margin lower bound in billionths', val*10**9//1)
def p(k,i):
    return Q('.95475')*F(Q(k),i,False)-Q(['.9375','.9485'][i])
def rho(k,i):
    return beta*Q(price(Q(k),i,True)[0],S)
for j in (0,1):gap("Truncation ceiling "+str(j),Q("43.8")-Q(".95475")*F(Q("43.8"),j,True)+Q([".9375",".9485"][j]))
for m in ('base','fine'):
    units={'base':100,'fine':200}[m]
    with open(P/('bands/'+m+'/bands.csv')) as h:
        rows=csv.reader(h);next(rows)
        L=[Q(int(x[4]),S) for x in rows if x[2]=='G' and int(x[0])<=41*units<=int(x[1])]
    need(len(L)==2)
    gap(m+' consumption at 41',min(L)-Q('2.04'))
gap('Good ceiling at 41',Q('41.95')+Q('2.04')-F(Q(41),1,True))
gap('Good floor at 42.2',p('42.2',1)-Q('42.2'))
gap('Bad floor at 42.2',p('42.2',0)-Q('41.98'))
gap('Bad upper below 43.8',Q('43.8')-beta*F(41,0,True))
gap('Good displacement 41',p('41',1)-41-Q('.035'))
gap('Good displacement 41.2',p('41.2',1)-Q('41.2')-Q('.035'))
a,b,c=map(Q,('.9981','1.0001','.99998'))
gap('Bad rate',a-rho('41',0))
gap('Low good rate',b-rho('41',1))
gap('High good rate',c-rho('41.2',1))
gap('No-bad case',Q('.9996')-b**6*c**58)
gap('Bad case',Q('.9996')-a*b**12)
gap('Initial step in bootstrapping',Q('41.2')-41-Q('5')*Q('.035'))
gap('End of bootstrapping',41+Q('6')*Q('.035')-Q('41.2'))
