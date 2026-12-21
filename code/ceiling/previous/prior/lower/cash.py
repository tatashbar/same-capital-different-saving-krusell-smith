"""Exact lower policies at stock knots. Run python3 cash.py."""
from common import *
from subprocess import run
from pathlib import Path
from tempfile import TemporaryDirectory
from os import environ
# wh_paired/transfer_poly.py (H)
table=[[3086039386405,386476108944,-11665537651,1115200847,-136638177,19624045,-2806123],[3108067579326,387250267245,-11725861499,1122473200,-137471681,19862327,-2990069]]
def H(k,i):
    return sum(a*((k-45)/9)**j for j,a in enumerate(table[i]))/10**12
def p(k,i):
    return F(k,i,False)-H(k,i)
def verify_shape():
    for i,row in enumerate(table):
        need(p(Q(36),i)>=36 and p(Q(51),i)+Q(1,S)<=51)
        need(price(51,i)[0]>S and price(36,i,True)[0]<102000000)
        need(output_bounds(Q(36),i)[0]>Q('3.59'))
        need(abs(2*row[2])+sum(j*(j-1)*abs(row[j]) for j in range(3,7))<81*500000000)
        t=sum(j*abs(row[j]) for j in range(2,7))
        need(row[1]-t>9*39000000000 and row[1]+t<9*48000000000)
        need(H(Q(36),i)<Q('2.71'))
    k=Q(36)
    u=Q('.64')*Q('3.59')-Q('2.71')+k*Q('.039')+15*min(0,Q('.64')*Q('.36')*Q('3.59')/51-Q('.0005')*51)
    need(u>Q('.84'))
    need(7*u/51**2>Q('.0005')/Q('.95')+2*Q('.0008'))
    print('shape margins, numerator floor',u,'curvature margin',7*u/51**2-Q('.0005')/Q('.95')-2*Q('.0008'))
def data():
    verify_shape()
    lev=[Q(t,10) for t in range(360,511)]
    grid=[S*i//1000 for i in range(1,30)]
    while grid[-1]<250*S:grid.append(round(grid[-1]*Q('1.012')))
    inp=[len(lev),len(grid),*grid]
    for stride,it in ((5,750),(1,600)):
        inp.extend([stride,it])
        for k in lev[::stride]:
            for i in range(2):
                q=p(k,i)
                j=(bisect_right(lev[::stride],q)-1)*stride
                need(0<=j<j+stride<len(lev))
                w=rnd((q**8-lev[j]**8)/(lev[j+stride]**8-lev[j]**8)*S)
                inp.extend([j,w,*[price(q,h,True)[0] for h in (0,1)],*[price(q,h)[1] for h in (0,1)]])
    return inp
def cash():
    inp=data()
    with TemporaryDirectory(dir='.') as w:
        ex=w+'/floor'
        run(['g++','-std=c++17','-O3','-fopenmp','-fsanitize=undefined','-fno-sanitize-recover=all','floor.cpp','-o',ex],check=True)
        with open('cash.dat','w') as f:
            run([ex],input=' '.join(map(str,inp))+'\n',text=True,stdout=f,check=True,env=dict(environ,OMP_NUM_THREADS=environ.get('OMP_NUM_THREADS','3')))
if __name__=='__main__':
    cash()
