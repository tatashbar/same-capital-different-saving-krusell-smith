from common import *
import numpy as np
def Eulergrid():
    l=3739700000
    h=4350000000
    step=2500
    a=np.arange(l,h+step,step,dtype=np.int64)
    # Return and output bounds are certified by exact integer comparisons.
    v=np.empty((len(a),2),dtype=np.int64)
    for i in range(2):
        w=A[i]**25*L[i]**16*S**16
        fac,den=w.numerator,w.denominator
        y=floor_root(Q(fac*l**9,den*S**25))
        for j,x in enumerate(a.tolist()):
            if j:y+=9*y*step//(25*(x-step))
            p=fac*x**9
            while den*y**25>p:y-=1
            while den*(y+1)**25<=p:y+=1
            need(den*y**25<=p<den*(y+1)**25)
            v[j,i]=y
    F0=a[:,None]*39//40+v
    F1=(a[:,None]*39+39)//40+v+1
    R=S*39//40+((S*9//25)*v)//a[:,None]
    low=np.maximum(l,(95475*F0)//100000-np.array([93750000,94850000],dtype=np.int64))
    # Upper C in each capital cell using last valid lower bound and upper cash.
    for t in range(100):
        C=F1[1:]-low[:-1]
        need(C.min()>0 and C.max()<4*S)
        D=(C*(S*100)+99*R[1:]-1)//(99*R[1:])
        Z=a[1:,None]+(7*D+D[:,::-1]+7)//8
        for i in range(2):
            A0=np.maximum.accumulate(Z[:,i])
            args=np.searchsorted(A0,F0[:,i],side='left')
            low[:,i]=np.maximum(low[:,i],a[args])
    return a,low
if __name__=='__main__':
    a,low=Eulergrid()
    print(low[:20000:2000])
