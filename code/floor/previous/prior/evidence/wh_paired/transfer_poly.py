"""Stronger tests conditional on the proof using transferred losses."""
import verify as v
from fractions import Fraction as Q
import sys
import pathlib
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]))
import wh_households.transfer as h
assert h.out==[[61643,20461],[71877,21275]]
v.L=[[v.I(x*10**5) for x in row] for row in h.out]
v.p=[[3086039386405,386476108944,-11665537651,1115200847,-136638177,19624045,-2806123],
     [3108067579326,387250267245,-11725861499,1122473200,-137471681,19862327,-2990069]]
assert sum(abs(x-y) for x,y in zip(*v.p))<3*10**10
assert v.p[1][0]-v.p[0][0]-sum(abs(x-y) for x,y in zip(v.p[0][1:],v.p[1][1:]))>=15*10**9
v.certify()
v.setup()

ch=v.ch
assert sum((ch.offset+j)*a for h in ch.M for j,a in enumerate(h))*10**9 > 3670900481*ch.GRID*ch.DEN
for i,dl,dh,z,min1,min2 in [
    (1,37,39,374052,22,2500),
    (1,37,38,374154,27,2514),
    (1,37,37,374289,33,2501),
    (0,34,36,358929,33,2513),
    (0,35,36,359177,27,2510),
    (0,36,36,359443,22,2510)]:
    mae,mse=ch.score(i,dl,dh,z*10**7)
    print(i,dl,dh,z,mae,mse)
    assert mae>=min1 and mse>=min2
