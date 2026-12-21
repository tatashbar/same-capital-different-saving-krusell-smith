from screen import lower
from history import Q,score
pvals=[4800,4900,5000,5100,5190,5250,5300,5400,5500]
for g in [Q('.037'),Q('.038')]:
 b=Q('.035')
 print('Slope complements',b,g,'Spreads in ppm',*pvals,flush=True)
 for k in [3742,3745,3748,3750,3755,3760,3765,3770,3775,3780]:
    z=Q(k,1000)
    def test(n):
        p=Q(n,10**6)
        direct=lower(b,g,z,p)*1000//1
        if direct>=50000:return direct
        return max(direct,score(b,g,z,p))
    print(k,*[test(s) for s in pvals],flush=True)
