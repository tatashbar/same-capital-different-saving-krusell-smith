"""Exact bounds for a bad fixed point below the critical stock. Run with Python 3.10+."""
from check import *
from bisect import bisect_right

def rate(k,j,up=False):return Q(price(k,j,up)[0],S)
def pay(k,j,up=False):return Q(price(k,j,up)[1],S)
def earn(k,j,up=False):return (1-alpha)*output_bounds(Q(k),j)[up]
def curves(cap,z,cut):
    with open('t'+str(cap)) as f:
        n,d,g=map(int,f.readline().split())
        a=list(map(int,f.readline().split()))
        allc=[list(map(int,l.split())) for l in f]
    need(len(a)==n and len(allc)==4*(d+1) and all(len(t)==n for t in allc))
    h=[H(z,j,cap) for j in range(d+1)]
    j=bisect_right(h,cut)-1
    need(0<=j<d)
    r=(cut-h[j])/(h[j+1]-h[j])
    out=[]
    for e in range(2):
        v=allc[(2*z+e)*(d+1):(2*z+e+1)*(d+1)]
        L=[min([rnd((1-r)*row[j]+r*row[j+1]),*row[j+1:]]) for row in zip(*v)]
        need(all(0<=cx<=x for x,cx in zip(a,L)))
        out.append(L)
    return a,out
import subprocess
def build():
    n=0
    with open('inputs','w') as f:
        for big in range(16):
            for j in range(3623,3660):
                k=Q(j,100);t=k+Q(1,100)
                h=99*pay(k,0)-Q('.30')+100*max(0,beta*rate(t,0)-1)*([k, 68, 82, 94, 98, 102, 106, 110, 114, 118, 122, 126, 130, 138, 146, 160][big])
                q=8*h-7*(h+earn(t,0,1))/rate(t,0)
                need(q>0)
                g=q*rate(t,1)-earn(t,1,1)
                need(255<h<328 and 256<g<328)
                a,cb=curves(328,0,h);x,cg=curves(328,1,g)
                need(a==x)
                print(j,big,len(a),*[price(k,i,1)[0] for i in (0,1)],*[price(k,i)[1] for i in (0,1)],price(t,0,1)[1],file=f)
                print(*a,file=f)
                for row in cb+cg:
                    print(*row,file=f)
                n+=1
    need(n==592)
if __name__=='__main__':build()
