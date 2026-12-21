from bands import *
import numpy as np

def savings(n):
    kl,kh,cap,step,it=data(n)
    z=int(n>0)
    count=1+int((kh-kl)//step)
    x=np.arange(1601,dtype=np.int64)*(S//8)
    maximum=np.zeros((2,len(x)),dtype=np.int64)
    with open(f'out{n}') as f:
        lines=f.readlines()
    need(len(lines)==4*count)
    for i in (range(count) if not z else [count-1]):
        k=kl+i*step
        qu=k+step if i<count-1 else cap
        r=price(k,z,True)[0];w=price(qu,z,True)[1]
        if z:need(99*r<=100*S)
        for e in range(2):
            X,Y=np.fromstring(lines[4*i+2*z+e],sep=' ',dtype=np.int64).reshape(-1,2).T
            need(X[0]==Y[0]==0 and np.all(np.diff(X)>0) and np.all(np.diff(Y)<=np.diff(X)) and np.all(np.diff(Y)*100>=np.diff(X)))
            x1=np.minimum((x//(S//8)*r+7)//8,(x*100+98)//99)+w*e
            ids=np.searchsorted(X,x1,side='right')-1
            R=np.minimum(ids+1,len(Y)-1)
            dl=Y[R]-Y[ids];dx=x1-X[ids];l=X[R]-X[ids]
            need(int(dl.max())*int(dx.max())<2**62)
            c1=Y[ids]+np.where(l==0,dx//100,dl*dx//np.maximum(1,l))
            maximum[e]=np.maximum(maximum[e],x1-c1)
    need(np.diff(maximum).min()>=0 and np.diff(maximum).max()<=S//8)
    return maximum
