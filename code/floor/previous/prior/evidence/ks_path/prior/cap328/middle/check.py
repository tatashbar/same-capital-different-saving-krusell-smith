from common import *
import subprocess
from pathlib import Path
m0=Q('36.58')
M0=Q('43.65')
lower=[Q('231.5'),Q('233.3')]
def H(z,u,cap):return lower[z]+(Q(cap)-lower[z])*u/20
def check(cap):
    s=Path('t'+str(cap)).read_text()
    g=(M0-m0)/5
    vals=[int(H(z,u,cap)*S) for z in range(2) for u in range(21)]
    for k in [m0+j*g for j in range(6)]:
        vals.extend(price(k,z,True)[0] for z in range(2))
        vals.extend(price(k,z)[1] for z in range(2))
        def pv(z,u):
            return ((1-alpha)*output_bounds(k,z)[1]+H(z,u,cap))*S/price(k,z)[0]
        for i in range(2):
            for b in range(21):
                for a in range(21):
                    q=Q(7 if i==0 else 1,8)
                    value=q*pv(0,b)+(1-q)*pv(1,a)+Q('.012')*g*g/8
                    vals.append(rnd(value*S,True))
    print('cap',cap,flush=True)
    return subprocess.run(['./check'],input=s+' '+' '.join(map(str,vals)),text=True).returncode
