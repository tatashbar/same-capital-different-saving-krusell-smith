from common import *
import numpy as np
def verify(bottom="36.23",start="37.4",end="43"):
    lo,hi=Q(start),Q(end)
    N=int((hi-lo)*1000)
    need(N>0 and N==(hi-lo)*1000)
    grid=[lo+(hi-lo)*i/N for i in range(N+1)]
    D0=10**6
    rates=np.array([[price(k,j)[0] for j in range(2)] for k in grid],dtype=np.int64).repeat(2,axis=1)
    pay=np.array([[0,(price(k,0,True)[1]+99)//100,0,(price(k,1,True)[1]+99)//100] for k in grid],dtype=np.int64)
    i=np.arange(N+1,dtype=np.int64)
    dest=((96608*i+99999)//100000,N-(961*(N-i))//1000)
    mat=np.array(W,dtype=np.int64).T
    need(rates.min()>S and rates.max()<2*S and pay.min()==0 and pay.max()<4*D0 and D==11520)
    def bound(H):
        need(H.max()<500*D0 and H.min()>=0)
        aux=((H+pay)*S+rates-1)//rates
        z=(aux@mat+D-1)//D
        return np.column_stack([z[dest[j],2*j:2*j+2] for j in range(2)])
    H=np.zeros_like(pay)
    for t in range(1800):H=bound(H)
    for delta in (1000,2000,5000,10000):
        U=H+delta
        if np.all(U>=bound(U)): break
    need(np.all(U>=bound(U)) and np.all(np.diff(U,axis=0)>=0))
    print('Grid',bottom,start,end,'employed PV upper in millionths',U[0,1],'global max',U.max(),flush=True)
    print("Gap lower in millionths",rnd((Q(99*price(bottom,0)[1],S)-Q(int(U[0,1]),D0))*D0),flush=True)
    need(Q(99*price(bottom,0)[1],S)-Q(int(U[0,1]),D0)>Q(".1") and U.max()<300*D0)
if __name__=='__main__':
 for a,l in [('36.23','36.85'),('36.75','37.40')]:verify(a,l,'43.64')
