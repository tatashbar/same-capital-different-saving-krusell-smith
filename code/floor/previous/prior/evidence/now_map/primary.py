import sys,subprocess
from pathlib import Path
from tempfile import TemporaryDirectory
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent/'ks_path/run'))
from common import *
import numpy as np
def gcurve(exe,mb,mg,spacing=100,b=35,g=38,it=125):
 grid=[S*i//1000 for i in range(1,30)]+[round(S*Q('.030')*Q('1.027')**i) for i in range(505)]
 levels=[36*spacing]+list(range(int(mb*spacing),int(mg*spacing)+1))
 pow1000=[k**1000 for k in levels]
 inp=[len(levels),len(grid),it,900,*grid]
 for k in levels:
    dest=[bisect_right(pow1000,min(k**(1000-r)*a**r,pow1000[-1]))-1 for r,a in ((b,levels[1]),(g,levels[-1]))] if k!=levels[0] else [0,0]
    l=Q(k,spacing)
    inp.extend([*dest,*[price(l,j,True)[0] for j in range(2)],*[price(l,j)[1] for j in range(2)]])
 out=subprocess.run([exe],input=' '.join(map(str,inp))+'\n',stdout=-1,text=True,check=True)
 return out.stdout.splitlines(),[mg]
DIV=4;LIMIT=400;XMAX=DIV*LIMIT;H=S//DIV;L=10**6
xx=np.arange(XMAX+1,dtype=np.int64)
def sav(row,x):
 X,Y=np.fromstring(row,sep=' ',dtype=np.int64).reshape(-1,2).T
 need(X[0]==Y[0]==0 and np.all(np.diff(X)>0) and np.all(np.diff(Y)<=np.diff(X)) and np.all(np.diff(Y)*100>=np.diff(X)))
 ids=np.searchsorted(X,x,side='right')-1
 R=np.minimum(ids+1,len(Y)-1)
 dl=Y[R]-Y[ids];dx=x-X[ids];l=X[R]-X[ids]
 need(int(dl.max())*int(dx.max())<2**62)
 c1=Y[ids]+np.where(l==0,dx//100,dl*dx//np.maximum(1,l))
 return x-c1
def savings(data,cap):
    lines,levels=data
    r=price(levels[0],1,True)[0];w=price(cap,1,True)[1]
    need(r<2*S and w<5*S and len(lines)==4)
    maximum=np.array([sav(lines[e+2],(xx*r+DIV-1)//DIV+w*e) for e in range(2)])
    need(maximum.min()>=0 and maximum.max()<410*S)
    return maximum,r
def update(V,slope,arr,t):
    y,r=arr
    need(0<=slope<=4*L and V.min()>=0 and V.max()<1000*L)
    val=np.zeros_like(V)
    for e,(a,b) in enumerate(t):
        p=(V[0]*a+V[1]*(b-a)+b-1)//b
        j=np.minimum(y[e]//H,XMAX-1)
        u=np.minimum(y[e],LIMIT*S)-j*H
        z=np.maximum(0,y[e]-LIMIT*S)
        val[e]=(p[j]*(H-u)+p[j+1]*u+H-1)//H+(z*slope+S-1)//S
    return val,(slope*99*r+100*S-1)//(100*S)
def test(exe,mb,mg,cap,b,g,it,n):
    mb,mg,cap=map(Q,(mb,mg,cap))
    data=gcurve(exe,mb,mg,100,b,g,it)
    arr=savings(data,cap)
    V=np.tile(xx*(L//DIV),(2,1));s=L
    for j in range(n):
        V,s=update(V,s,arr,[(1,3),(1,36)])
    maximum=(int(max(V[:,0]))+s*cap)/L
    need(maximum<mg)
    print('terminal', mb,mg,cap,b,g,it,n,'V0,D in millionths',V[:,0],s,'upper',maximum,'margin',mg-maximum,flush=True)
if __name__=='__main__':
    with TemporaryDirectory(dir=ROOT) as tmp:
        exe=Path(tmp)/'run'
        subprocess.run(['g++','-std=c++17','-O3','-fopenmp','-fsanitize=undefined','-fno-sanitize-recover=all',ROOT/'gcurve.cpp','-o',exe],check=True)
        test(exe,'36.93','42.73','42.95',35,38,300,2640)
        test(exe,'37.10','42.54','43.32',36,37,800,5500)
