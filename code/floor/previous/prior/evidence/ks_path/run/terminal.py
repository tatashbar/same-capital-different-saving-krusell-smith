from bands import *
import numpy as np

DIV=4;LIMIT=400;XMAX=DIV*LIMIT;H=S//DIV;L=10**6
xx=np.arange(XMAX+1,dtype=np.int64)
def savings(z):
    kl,kh,cap,step,it=data(0)
    count=1+int((cap-kl)//step)
    x=xx
    maximum=np.zeros((2,len(x)),dtype=np.int64)
    with open(f'out0') as f:
        lines=f.readlines()
    need(len(lines)==4*count)
    for i in (range(count) if not z else range(int((kh-kl)//step)-1,count)):
        k=kl+i*step
        qu=k+step if i<count-1 else Q('43.55')
        r=price(k,z,True)[0];w=price(qu,z,True)[1]
        if z:need(99*r<=100*S)
        for e in range(2):
            X,Y=np.fromstring(lines[4*i+2*z+e],sep=' ',dtype=np.int64).reshape(-1,2).T
            need(X[0]==Y[0]==0 and np.all(np.diff(X)>0) and np.all(np.diff(Y)<=np.diff(X)) and np.all(np.diff(Y)*100>=np.diff(X)))
            x1=(x*r+DIV-1)//DIV+w*e
            ids=np.searchsorted(X,x1,side='right')-1
            R=np.minimum(ids+1,len(Y)-1)
            dl=Y[R]-Y[ids];dx=x1-X[ids];l=X[R]-X[ids]
            need(int(dl.max())*int(dx.max())<2**62)
            c1=Y[ids]+np.where(l==0,dx//100,dl*dx//np.maximum(1,l))
            maximum[e]=np.maximum(maximum[e],x1-c1)
    need(np.diff(maximum).min()>=0 and np.max(maximum)<410*S)
    print(z,maximum[:,-1]-LIMIT*S);return maximum,price(kl if not z else kh-step,z,True)[0]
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
for k in (Q('36.23'),Q('42.2')):
    need(Q('.95475')*F(k,1,False)-Q('.9485')>k)
b,g,cap,m= (3000,6501,Q('43.55'),Q('37.304')) if LIMIT==400 else (15000,8001,Q('43.8'),Q('37.385'))
arr=[savings(z) for z in range(2)]
V=np.tile(xx*(L//DIV),(2,1)); s=L
for _ in range(b):V,s=update(V,s,arr[0],[(3,5),(2,45)])
print('At start of recession, zero and final knot, slope',V[:,0],V[:,-1],s)
V,s=update(V,s,arr[1],[(3,4),(7,96)])
for _ in range(g-1):V,s=update(V,s,arr[1],[(1,3),(1,36)])
print('At start of expansion block, zero and final knot, slope',V[:,0],V[:,-1],s)
bound=(int(max(V[:,0]))+s*cap)/L
need(bound<m)
print('B and G counts',b,g,'upper mean',bound,'margin',m-bound)
