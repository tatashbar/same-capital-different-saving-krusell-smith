"""Exact broad lower bound from age and mean constraints. CLI: b,g,z,p as fractions."""
from fractions import Fraction as Q
import sys
def lower(b,g,z,p):
    assert Q('.034')<=b<=Q('.036') and Q('.037')<=g<=Q('.039')
    assert Q('3.740')<=z<=Q('3.800')
    L=Q('.004805')-Q('.0152')*(z-Q('3.740'))+Q('.040')*(b-Q('.034'))-Q('.062')*(g-Q('.039'))
    U=Q('.005525')+Q('.0065')*(z-Q('3.740'))+Q('.074')*(b-Q('.036'))-Q('.062')*(g-Q('.037'))
    def value(x,a,A):
        return (Q('31.3')+10**6*x*(Q(a) if x>=0 else Q(A)))/Q('.626')
    low=value(L-p,'.116','.133875')
    high=value(p-U,'.144','.191')
    D=b+g+6*b*g
    c=D/(1+3*g)
    ml=p-c*(z-Q('3.670900481'))
    mh=c*(z-Q('3.73056'))-p
    mean=max(ml,mh)*500000
    # Pointwise chain certificates.
    chain=Q(0)
    for d1,Z,mse in [('.039','3.74052',2500),('.038','3.74154',2514),('.037','3.74289',2501)]:
        if g<=Q(d1) and z<=Q(Z):chain=max(chain,Q(mse))
    bscore=Q(0)
    for d0,Z,mse in [('.034','3.58929',2513),('.035','3.59177',2510),('.036','3.59443',2510)]:
        if b>=Q(d0) and z-p/b<=Q(Z):bscore=max(bscore,Q(mse))
    from math import isqrt
    return max(Q(0),low,high,mean,Q(isqrt(int((chain+bscore)*10**12)),10**6))
if __name__=='__main__':
    if len(sys.argv)==5:print('RMSE floor in thousandths of a log ppm',lower(*map(Q,sys.argv[1:]))*1000//1)
    else:
        print('Rows in thousandths of log z, columns in ppm of spread. Entries in ppm down.')
        for b,g in [(35,37),(35,38)]:
            print('b,g in thousandths',b,g)
            sp=[4500,4700,4800,4900,5000,5100,5190,5250,5300,5400,5500,5600,5700,5900]
            print('z',*sp)
            for z in (3741,3743,3745,3748,3750,3755,3760,3765,3770,3775,3780,3785,3790,3795,3800):
                print(z,*[lower(Q(b,1000),Q(g,1000),Q(z,1000),Q(p,10**6))//1 for p in sp])
