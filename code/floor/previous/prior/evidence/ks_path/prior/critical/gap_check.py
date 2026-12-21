"""Rational checks on the conditional consumption comparison and perturbed drift."""
import sys
from pathlib import Path
sys.dont_write_bytecode=True
P=Path(__file__).resolve().parent.parent/'ks_complete'
if not P.is_dir():P=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(P/'archive/reversals'))
from common import Q, F, price, beta, S, need
def gap(name,val):
    need(val>0)
    print(name,'margin lower bound in billionths', val*10**9//1)
def R(k,i,up=True):return Q(price(Q(k),i,up)[0],S)
def y(k,i,up=True):return Q(price(Q(k),i,up)[1],S)
for i in range(2):
    gap('return below 1.014', Q('1.014')-R('36.23',i))
    gap('return above .99', R('120',i,False)-Q('.99'))
    gap('wage below 4.2',Q('4.2')-y('120',i))
    gap('wage/return first four steps',Q('2.9')-y('46.4',i)/Q('.99'))
    gap('wage/return remaining steps',Q('3.5')-y('82.4',i)/Q('.99'))
for x in (Q('36.23'),Q(120)):
    slope=R('41',1,x>41)
    gap('tangent stock increment below 3',3+x-beta*(F(41,1,True)+slope*(x-41)))
t=Q('.01')/(1-beta**40)
gap('cash coefficient',Q('.031')-t*Q('1.014'))
gap('wage coefficient',Q('6.3')-t*Q('4.2')*sum(Q('.99')**(-n) for n in range(40)))
gap('small-asset ratio constant',1100-(Q('.031')*100+Q('6.3'))/Q('.0099'))
gap('large-asset ratio constant',1100-Q('4.25')-Q('1.0425')*Q('.68')*1100/Q('.896'))
gap('geometric factor',Q('.71')-Q('1.0425')*Q('.68'))
a=Q(200);h=[]
for n in range(16):
    h.append(Q('2.9' if n<4 else '3.5')/a)
    a=Q('.959')*a-Q('6.3')
gap('final asset',a-27)
lam=[[Q(5,9),Q(7,30)],[Q(65,96),Q(11,36)]]
d=[1100/a]*2
for b in reversed(h):
    d=[b+(1+b)*max(lam[i][j]*d[j] for j in range(2)) for i in range(2)]
gap('ratio coefficient',9-200*d[0])
gap('bad return cap',Q('1.011')-R('36.23',0))
gap('bad wage floor',y('36.23',0,False)-Q('2.56'))
gap('top wealth contradiction',Q('2.56')-Q('2.34')-9*(Q('.011')+Q('2.34')/200))
eps=Q('.0000074')
gap('excess return bound',1+eps-beta*R('37.385',0))
ms=[Q(int(x),10**6) for x in (P/'archive/reversals/potential.txt').read_text().splitlines()[-1].split()]
gap('potential derivative allowance',5000-max(ms)-24*Q('.3'))
gap('perturbed drift margin',Q('37.385')-Q('35.8241')-eps*5000*Q('37.398'))
