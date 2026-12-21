"""Exact stationary one-sided comparisons. Run with numpy and ks_path beside now_free."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'ks_path'/'endpoint'))
from common import *
import numpy as np
low,top=Q('36.23'),Q('37.385')
r=lambda k,j,up=False: beta*Q(price(k,j,up)[0],S)
net=lambda k,j,up=False: F(k,j,up)-k
def scalars():
    need(price('50.9',0)[0]>S)
    need(Q('50.9')*Q('.0000078')<Q('.0004'))
    need(Q('.966')*Q('.012')+Q('.0004')<Q('.012'))
    for j in range(2):
        need(1<r(top,j) and r(low,j,True)<Q('1.003'))
    need(r(low,0,True)<Q('1.001'))
    need(net(low,0)>Q('2.6') and net(top,0,True)<3)
    need(Q('.36')*Q('.64')*(F(top,0,False)-Q('.975')*top)/top**2*beta>Q('.00058'))
    need(Q('.011')>r(low,0,True)/beta-1)
    need(r(top,1)/beta-1>Q('.012'))
    need(Q('.95475')*F(top,1,False)-Q('.9485')>top)
    need(Q('.95475')*r(low,1,True)/beta<1)
    # A'=(7/(8*rho_B)-1)*(R_B-1)-7*N_B*rho'_B/(8*rho_B^2)
    #    + derivative of (.04525*F_G+.9485)/(8*rho_G)
    need((7/(8*Q('1.001'))-1)*Q('.011')+Q('.04525')/(8*Q('1.003'))>0)
    # B'= (R_G-1) - rho_G*(8-7/rho_B)*(R_B-1)
    #     - rho'_G*(8-7/rho_B)*N_B - 7*rho_G*rho'_B*N_B/rho_B^2
    need(Q('.012')-Q('1.003')*(8-7/Q('1.001'))*Q('.011')+7*Q('.00058')*Q('2.6')/Q('1.001')**2>Q('.010'))
    k=top
    A=(7/(8*r(k,0))-1)*net(k,0)+(Q('.04525')*F(k,1,True)+Q('.9485'))/(8*r(k,1))
    B=net(k,1,True)-r(k,1)*(8-7/r(k,0))*net(k,0)
    need(A*8*Q('1.001')/7<Q('.008'))
    need(B<Q('.2244'))
    need(Q('.010')*low>Q('.2244'))
    need(Q('.966')*(1+Q('.2244')/top)<Q('.9718'))
    need(Q('.966')*(1+Q('.008')/low)<1)
    need(Q('.966')*Q('.034')/top>Q('.00068')*(1+8/low)*(1+Q('.034')*8/low))
    need(Q('.9718')-Q('.00034')*8>Q('.966'))
    need(r(top+Q('.012'),0)>Q('1.0000001'))
    print('vB+d and vG upper billionths:',rnd(A*8*Q('1.001')/7*10**9,True),rnd(B*10**9,True),flush=True)
def main():
    scalars()
    # At index i, k <= m + .012 + i/1000. Normalize by y_B(m).
    D0=10**7
    b=Q('.012')
    N=7900
    dest=[[],[]]
    rates=[]; pay=[]
    for i in range(N+1):
        u=b+Q(i,1000)
        dest[0].append(max(0,rnd((Q('.966')*u+Q('.0004')-b)*1000,True)))
        dest[1].append(rnd((Q('.2248')+Q('.9718')*u-Q('.00034')*u*u-b)*1000,True))
        rates.append([price(top+u,j)[0] for j in (0,1)])
        pay.append([0,0,0,0])
        for j in range(2):
            ratio=Q(price(low+u,j,True)[1],price(low,0)[1])
            pay[-1][2*j+1]=rnd(ratio*D0,True)
    need(all(0<=k<=N for a in dest for k in a))
    rates=np.array(rates,dtype=np.int64).repeat(2,axis=1)
    pay=np.array(pay,dtype=np.int64)
    mat=np.array(W,dtype=np.int64).T
    need(rates.min()>S and rates.max()<2*S and pay.min()==0 and pay.max()<2*D0 and D==11520)
    def bound(H):
        need(H.max()<200*D0 and H.min()>=0)
        aux=((H+pay)*S+rates-1)//rates
        z=(aux@mat+D-1)//D
        return np.column_stack([z[dest[j],2*j:2*j+2] for j in range(2)])
    dest=np.array(dest)
    H=np.full_like(pay,100*D0)
    for t in range(1600):H=bound(H)
    U=H+5000
    need(np.all(U>=bound(U)))
    print('employed B PV upper, maximum, residual slack, normalized x10^7:',U[0,1],U.max(),(U-bound(U)).min(),flush=True)
    need(U[0,1]<Q('98.95')*D0 and U.max()<130*D0)
    need(2*S<price(low,0)[1] and price(top,0,True)[1]<3*S)
if __name__=='__main__':main()
