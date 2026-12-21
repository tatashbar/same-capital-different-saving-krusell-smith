from pathlib import Path
import sys
sys.path.insert(0,'../ks_path/forecast')
from build import *
table=[[3086039386405,386476108944,-11665537651,1115200847,-136638177,19624045,-2806123],[3108067579326,387250267245,-11725861499,1122473200,-137471681,19862327,-2990069]]
def H(k,i):
    return sum(a*((k-45)/9)**j for j,a in enumerate(table[i]))/10**12
def floor(k,i):
    return F(k,i,False)-H(k,i)
def data():
    lev=[Q(t,200) for t in range(7200,10181)]
    grid=[S*i//1000 for i in range(1,30)]
    while grid[-1]<200*S:grid.append(round(grid[-1]*Q('1.035')))
    inp=[len(lev),len(grid),1250,*grid]
    for k in lev:
        js=[bisect_right(lev,floor(k,i))-1 for i in (0,1)]
        need(min(js)>=0)
        inp.extend([*js,*[price(k,i,True)[0] for i in range(2)],*[price(k,i)[1] for i in range(2)]])
    return inp
def cash():
    inp=data()
    with TemporaryDirectory(dir='.') as w:
        ex=w+'/floor'
        run(['g++','-std=c++17','-O3','-fopenmp','-fsanitize=undefined','-fno-sanitize-recover=all','../wh_upper/solve.cpp','-o',ex],check=True)
        return run([ex],input=' '.join(map(str,inp))+'\n',text=True,stdout=-1,check=True).stdout
if __name__=='__main__':
    a=cash().splitlines()
    need(len(a)==2981*4)
    Path('cash.dat').write_text(''.join(l+'\n' for j,l in enumerate(a) if j%16<4))
