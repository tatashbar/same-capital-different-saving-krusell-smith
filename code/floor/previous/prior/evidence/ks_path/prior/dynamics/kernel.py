from common import *
from subprocess import run
from functools import lru_cache
from pathlib import Path
from tempfile import TemporaryDirectory
from os import environ
from fractions import Fraction
from bisect import bisect_left
from collections import defaultdict
from itertools import product
from operator import add
def pp(k,i):return (1-b)*F(k,i,0)-u[i]
def ix(x):return rnd(x*S)
def xx(x):return Q(x,S)
def dec(x,n=6,up=False):
    v=rnd(Q(x)*10**n,up)
    return str(v//10**n)+'.'+str(v%10**n).zfill(n)
class Line:
    def __init__(self,pts):
        self.x,self.y=zip(*pts)
        X,Y=self.x,self.y
        need(X[0]==Y[0]==0)
        self.m=[Q(y-p,x-r) for x,y,r,p in zip(X[1:],Y[1:],X,Y)]
    def lowercheck(self):
        need(self.m==sorted(self.m,reverse=True) and min(self.m)>=Q(1,100) and max(self.m)<=1)
    def down(self,x):
        i=bisect_right(self.x,x)-1
        if i>=len(self.m):return self.y[i]+(x-self.x[i])//100
        return self.y[i]+(x-self.x[i])*(self.y[i+1]-self.y[i])//(self.x[i+1]-self.x[i])
    def low(self,x):
        i=bisect_right(self.x,x)-1
        return self.y[i]+(x-self.x[i])*(self.m[i] if i<len(self.m) else Q(1,100))
    def upper(self,x):
        i=bisect_right(self.x,x)-1
        t=self.y[i]+x-self.x[i]
        return t if i==len(self.m) else min(t,self.y[i+1])
def build():
    for i in (0,1):poly(i)
    need(Q('1.052591')**25<A[1]**25*L[1]**16<Q('1.052592')**25)
    need(beta*d>1-b and min(pp(36,i) for i in range(2))>36 and F(400,1,1)<400)
    with TemporaryDirectory(dir='.') as work:
        def make(name,inp):
            ex=f'{work}/{name}'
            run(['g++','-std=c++17','-O3','-fopenmp','-fsanitize=undefined','-fno-sanitize-recover=all',name+'.cpp','-o',ex],check=True)
            return run([ex],input=inp,text=True,stdout=-1,check=True).stdout.splitlines()
        lev=[Q(i,20) for i in range(720,901)]
        grid=[S*i//1000 for i in range(1,30)]
        while grid[-1]<200*S:grid.append(round(grid[-1]*Q('1.045')))
        inp=[len(lev),len(grid),5000,*grid]
        for k in lev:
            js=[bisect_right(lev,pp(k,i))-1 for i in (0,1)]
            need(min(js)>=0)
            inp.extend([*js,*[price(k,i,True)[0] for i in range(2)],*[price(k,i)[1] for i in range(2)]])
        rows=make('floor',' '.join(map(str,inp))+'\n')
        need(len(rows)==len(lev)*4)
        def parse(s):
            v=iter(map(int,s.split()))
            w=Line(list(zip(v,v)));w.lowercheck();return w
        low=[list(map(parse,rows[j:j+4])) for j in range(0,len(rows),4)]
        # A constant upper barrier. K' <= .99 F(K) already, but the employed floor strengthens this.
        h=Q(120)
        for i in (0,1):
            r,w=price(h-4,i)
            need(xx(low[-1][2*i+1].down(w))*[Q('.9'),Q('.96')][i] > (beta*d-1)*h+(1-Q('.01')*alpha)*output_bounds(h,i)[1])
            need(beta*F(h-4,i,True)<h)
        grid=[i*S//500 for i in range(3001)]+[i*S//100 for i in range(601,2001)]+[i*S//10 for i in range(201,1001)]+[i*S for i in range(101,301)]
        inp=[len(grid),*[price(h,i)[0] for i in range(2)],*[price(h,i,True)[1] for i in range(2)],*grid]
        rows=make('upper',' '.join(map(str,inp))+'\n')
        print('Upper stabilization',rows[0])
        columns=list(zip(*[list(map(int,l.split())) for l in rows[1:]]))
        upp=[Line([(x+y,y) for x,y in zip(columns[0],row)]) for row in columns[1:]]
    return lev,low,upp
if __name__=='__main__':
    k,l,w=build()
