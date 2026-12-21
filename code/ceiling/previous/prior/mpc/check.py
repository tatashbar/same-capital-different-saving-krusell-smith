"""Run from this directory. Python 3.10+, g++ with UBSan. No third-party Python packages."""
from fractions import Fraction as F
from subprocess import run
from tempfile import TemporaryDirectory
from pathlib import Path
import os

S=10**8
def price(k,j,U):
    l=(F(1),F(16,15))[j]
    z=F(99+2*j,100)
    y25=z**25*k**9*l**16
    a,b=0,10*S
    if b**25<=y25*S**25:raise ArithmeticError()
    while b-a>1:
        c=(a+b)//2
        if c**25<y25*S**25:a=c
        else:b=c
    Y=(a,b)[int(U)]
    def rd(v):return int(v)+int(U)
    return rd(F(39,40)*S+F(9,25)*Y/k),rd(F(32,45)*Y/l)

def main():
    os.chdir(Path(__file__).resolve().parent)
    with TemporaryDirectory(dir='.') as tmp:
        def make(name,inp):
            exe=str(Path(tmp).resolve()/name)
            run(['g++','-O3','-std=c++17','-fsanitize=undefined','-fno-sanitize-recover=all',name+'.cpp','-o',exe],check=True)
            return run([exe],input=' '.join(map(str,inp))+'\n',check=True,text=True,stdout=-1).stdout
        grid=[S*i//1000 for i in range(1,30)]
        while grid[-1]<600*S:grid.append(round(grid[-1]*F('1.015')))
        k=F('36.23')
        floor=make('floor',[1,len(grid),1300,*grid,0,0,*[price(k,j,True)[0] for j in [0,1]],*[price(k,j,False)[1] for j in [0,1]]])
        inp=[]
        if len(floor.splitlines())!=4:raise ArithmeticError()
        for line in floor.splitlines():
            v=list(map(int,line.split()))
            if len(v)%2:raise ArithmeticError()
            inp.extend([len(v)//2,*v])
        for j in (0,1):
            if price(F("50.9"),j,False)[0]<100380000 or price(F("50.9"),j,True)[1]>289800000:raise ArithmeticError()
        levels=[k]
        while levels[-1]<F('50.9'):levels.append(min(F('50.9'),levels[-1]+F('.45')))
        inp.extend([len(levels)-1])
        for l,h in zip(levels,levels[1:]):
            for j in [0,1]:
                inp.extend([price(h,j,False)[0],price(l,j,True)[0],price(l,j,False)[1],price(h,j,True)[1]])
        print(make('mpc',inp),end='')
if __name__=='__main__': main()
