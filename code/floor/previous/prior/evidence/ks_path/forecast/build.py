from polynomial import *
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
def pp(k,i):return F(k,i,False)-V(k,i)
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
    certify()
    with TemporaryDirectory(dir='.') as work:
        def make(name,inp):
            ex=f'{work}/{name}'
            run(['g++','-std=c++17','-O3','-fopenmp','-fsanitize=undefined','-fno-sanitize-recover=all',name+'.cpp','-o',ex],check=True)
            return run([ex],input=inp,text=True,stdout=-1,check=True).stdout.splitlines()
        lev=[Q(t,50) for t in range(1800,2651)]
        grid=[S*i//1000 for i in range(1,30)]
        while grid[-1]<200*S:grid.append(round(grid[-1]*Q('1.035')))
        inp=[len(lev),len(grid),1250,*grid]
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
        return lev,low
def upper(h):
    with TemporaryDirectory(dir=".") as work:
        def make(name,inp):
            ex=f"{work}/{name}"
            run(["g++","-std=c++17","-O3","-fsanitize=undefined","-fno-sanitize-recover=all",name+".cpp","-o",ex],check=True)
            return run([ex],input=inp,text=True,stdout=-1,check=True).stdout.splitlines()

        grid=[i*S//500 for i in range(3001)]+[i*S//100 for i in range(601,2001)]+[i*S//10 for i in range(201,1001)]+[i*S//5 for i in range(501,1201)]
        inp=[len(grid),*[price(h,i)[0] for i in range(2)],*[price(h,i,True)[1] for i in range(2)],*grid]
        rows=make('upper',' '.join(map(str,inp))+'\n')
        print('Upper stabilization',rows[0])
        columns=list(zip(*[list(map(int,l.split())) for l in rows[1:]]))
        upp=[Line([(x+y,y) for x,y in zip(columns[0],row)]) for row in columns[1:]]
    return upp
