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
Z=Q('3.805' if '--805' in sys.argv else '3.800')
name='cash_low.dat' if '--805' in sys.argv else 'cash_800.dat'
def target(k,i,z=Z,p=Q('.006080')):
    D=min(Q(r,1000)*(z-ln(k)) for r in [[34,36],[37,39]][i])-(1-i)*p
    return max(36,k*(1+D))
def data():
    lev=[Q(t,50) for t in range(1800,2546)]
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
        need(64*(price(36,j,True)[0]-97500000)<Q("2.6")*S)
    need(ln(Q("50.9")/36*32)-5*logup(Q(2))<Q(".35"))
    return lev,inp
def cash():
    lev,inp=data()
    with TemporaryDirectory(dir='.') as w:
        ex=w+'/floor'
        run(['g++','-std=c++17','-O3','-fopenmp','-fsanitize=undefined','-fno-sanitize-recover=all','../ks_path/forecast/floor.cpp','-o',ex],check=True)
        return run([ex],input=' '.join(map(str,inp))+'\n',text=True,stdout=-1,check=True).stdout
if __name__=='__main__':
    Path(name).write_text(cash())
