import sys
sys.path.insert(0,'../ks_path/forecast')
from build import *
from pathlib import Path
def logup(t):
    z=(t-1)/(t+1)
    need(0<=z<=Q(1,3))
    return 2*sum(z**(2*i+1)/(2*i+1) for i in range(12))+2*z**25/(25*(1-z*z))
def ln(k):
    return 5*logup(Q(2))+logup(k/32)
templates={'768':('3.768','.005707'),'765':('3.765','.0056875'),'775':('3.775','.005820'),'770':('3.770','.005860')}
tag=next((v for v in templates if v in sys.argv),'770')
Z,spread=map(Q,templates[tag])
def target(k,i,z=Z,p=spread):
    D=min(Q(r,1000)*(z-ln(k)) for r in [[34,36],[37,39]][i])-(1-i)*p
    if tag in ('765','768'):
        need(p==Q('.005525')+Q('.0065')*(z-Q('3.74')))
        if i==0:
            D=min(Q(r,1000)*(z-ln(k))-p-Q('.074')*(Q(r,1000)-Q('.036')) for r in (34,36))
        return max(36,k*(1+D+D**2/2+D**3/6))
    return max(36,k*(1+D))
def data():
    lev=[Q(t,200) for t in range(7200,10181)]
    grid=[S*i//1000 for i in range(1,30)]
    while grid[-1]<200*S:grid.append(round(grid[-1]*Q('1.035')))
    inp=[len(lev),len(grid),1250,*grid]
    for k in lev:
        js=[bisect_right(lev,target(k,i))-1 for i in (0,1)]
        need(min(js)>=0)
        inp.extend([*js,*[price(k,i,True)[0] for i in range(2)],*[price(k,i)[1] for i in range(2)]])
    rows=inp[3+len(grid):]
    for j in range(2):
        need(rows[j::6]==sorted(rows[j::6]))
        need(price(Q("50.9"),j)[0]>S)
        need(64*(price(36,j,True)[0]-97500000)<Q("2.5")*S)
    need(ln(Q("50.9")/36*32)-5*logup(Q(2))<Q(".35"))
    return lev,inp
def cash():
    lev,inp=data()
    with TemporaryDirectory(dir='.') as w:
        ex=w+'/floor'
        run(['g++','-std=c++17','-O3','-fopenmp','-fsanitize=undefined','-fno-sanitize-recover=all','solve.cpp','-o',ex],check=True)
        return run([ex],input=' '.join(map(str,inp))+'\n',text=True,stdout=-1,check=True).stdout
