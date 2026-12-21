from aggregate import N,make
from subprocess import run
from pathlib import Path
from sys import argv
phase=argv[1]
needN=2 if phase=='fine' else 1
if N!=needN or phase not in ['base','main','fine']:raise ValueError
make([0,0] if phase=='base' else [2123,1382])
with open('floors.in') as src,open('floors.out','w') as out:
 run(['./floor'],stdin=src,stdout=out,check=True)
