from common import *
import subprocess
from pathlib import Path
m0=Q('36.23')
M0=Q('43.65')
lower=[Q('230'),Q('232')]
def H(z,u,cap):return lower[z]+(Q(cap)-lower[z])*u/16
def check(cap):
    s=Path('t'+str(cap)).read_text()
    g=(M0-m0)/7
    vals=[int(H(z,u,cap)*S) for z in range(2) for u in range(17)]
    for k in [m0+j*g for j in range(8)]:
        vals.extend(price(k,z,True)[0] for z in range(2))
        vals.extend(price(k,z)[1] for z in range(2))
        def pv(z,u):
            return ((1-alpha)*output_bounds(k,z)[1]+H(z,u,cap))*S/price(k,z)[0]
        for i in range(2):
            for b in range(17):
                for a in range(17):
                    q=Q(7 if i==0 else 1,8)
                    value=q*pv(0,b)+(1-q)*pv(1,a)+Q('.012')*g*g/8
                    active=min(H(0,b+1,cap)-230,H(1,a+1,cap)-232)>=Q("3.24")*max(0,k-g-m0)-Q(".01")
                    vals.append(rnd(value*S,True) if active else 0)
    print('cap',cap,flush=True)
    return subprocess.run(['./check'],input=s+' '+' '.join(map(str,vals)),text=True).returncode
