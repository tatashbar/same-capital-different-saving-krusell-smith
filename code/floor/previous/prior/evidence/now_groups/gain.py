from pathlib import Path
from fractions import Fraction as Q
from math import isqrt
from tempfile import TemporaryDirectory
from subprocess import run
here=Path(__file__).resolve().parent
def need(v):
    if not v:raise ArithmeticError()
with TemporaryDirectory(dir=here) as folder:
    exe=folder+'/gain'
    run(['g++','-O3','-std=c++17','-fsanitize=undefined','-fno-sanitize-recover=all',str(here/'gain.cpp'),'-o',exe],check=True)
    for row in (here.parent/'mid_lead'/'checked.txt').read_text().splitlines():
        t=row.split()
        if t[0] not in ('a','b'):continue
        name=t[0]
        G,C,F=map(Q,t[1:4])
        with (here.parent/'mid_lead'/(name+'.txt')).open() as f:
            gain,hi=map(int,run([exe],stdin=f,capture_output=True,text=True,check=True).stdout.split())
        v=G+Q(gain,10**9)
        print(name,'drift interval',gain,hi,'original lower',G,'new lower',v,'RMSE and MAE floors in millionths of ppm',isqrt(v*v*10**12//C),v*10**6//F)
