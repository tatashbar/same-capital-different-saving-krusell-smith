import sys
sys.path.insert(0,'../ks_path/forecast')
from build import *
from pathlib import Path
def cash():
    lev=[Q(t,50) for t in range(1800,2651)]
    grid=[S*i//1000 for i in range(1,30)]
    while grid[-1]<200*S:grid.append(round(grid[-1]*Q('1.035')))
    inp=[len(lev),len(grid),1250,*grid]
    for k in lev:
        js=[bisect_right(lev,pp(k,i))-1 for i in (0,1)]
        need(min(js)>=0)
        inp.extend([*js,*[price(k,i,True)[0] for i in range(2)],*[price(k,i)[1] for i in range(2)]])
    with TemporaryDirectory(dir='.') as w:
        ex=w+'/floor'
        run(['g++','-std=c++17','-O3','-fopenmp','-fsanitize=undefined','-fno-sanitize-recover=all','../ks_path/forecast/floor.cpp','-o',ex],check=True)
        return run([ex],input=' '.join(map(str,inp))+'\n',text=True,stdout=-1,check=True).stdout
if __name__=='__main__':
    Path('cash.dat').write_text(cash())
