"""Call with b,g,z,spread in unscaled log units (slope complements first)."""
from fractions import Fraction as Q
from pathlib import Path
from screen import lower
from rare import rare
import sys,importlib.util
home=Path(__file__).resolve().parent
p=home.parent.parent/'screen.py' if home.parent.name=='evidence' else home.parent/'ks_histories/screen.py'
if not p.exists():p=home.parent/'ks_histories/screen.py'
spec=importlib.util.spec_from_file_location('prior',p)
prior=importlib.util.module_from_spec(spec);spec.loader.exec_module(prior)
def combined(b,g,z,p):
    v=lower(b,g,z,p)
    c=(b+g+6*b*g)/(1+3*g)
    v=max(v,500000*(c*(z-Q('3.698149057834'))-p))
    if prior.classify(b*z-p,1-b,g*z,1-g)!='Undecided':v=max(v,Q(50))
    return v
def rows():
    for line in (home/'table.txt').read_text().splitlines():
        f=line.split()
        if f[0]=='Slope':
            b,g=map(Q,f[2:4]);ps=list(map(int,f[7:]))
        else:
            n,*vals=map(int,f)
            assert len(vals)==len(ps)
            for k,v in zip(ps,vals):
                z,p=Q(n,1000),Q(k,10**6)
                w=max(Q(v,1000),combined(b,g,z,p))
                if w==0:w=rare(b,g,z,p)
                yield b,g,z,p,Q(w*10**12//1,10**12)
def query(b,g,z,p):
    best=combined(b,g,z,p)
    if best==0:best=rare(b,g,z,p)
    def apply(B,G,Z,P,L):
        dev=max(abs((r-s)*(Z-x)+r*(z-Z)-(p-P)*(i==0)) for i,(r,s) in enumerate([(b,B),(g,G)]) for x in [Q('3.58'),Q('3.94')])
        return L-10**6*dev
    for row in rows():best=max(best,apply(*row))
    for P,L in [('.005188436020','3.366388'),('.005190','3.254796')]:
        best=max(best,apply(Q('.035'),Q('.037'),Q('3.748562456275'),Q(P),Q(L)-Q('.000001')))
    return best
if __name__=='__main__':
    if len(sys.argv)==5:print('log ppm times 10^12, downward',query(*map(Q,sys.argv[1:]))*10**12//1)
    else:
        data=list(rows())
        print('b*1000,g*1000,z*1000,spread_ppm,lower_ppm_times_10^12')
        for b,g,z,p,v in data:print(b*1000,g*1000,z*1000,p*10**6,v*10**12//1,sep=',')
