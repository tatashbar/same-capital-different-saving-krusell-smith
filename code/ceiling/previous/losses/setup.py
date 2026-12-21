from band import *
import conditioned as t
def save():
    lev,moves,caps=t.determine('improved.csv',H=Q('50.3'),steps=220,D=200)
    A=t.conditional(lev,moves,T=220)
    T=np.minimum.accumulate(moves[:,::-1,:],axis=1)[:,::-1,:]
    floor=[[F(k,i,False)-t.V(k,i) for k in lev]for i in range(2)]
    c=tables()
    X=np.arange(4001,dtype=np.int64)
    with open('profiles.bin','wb') as f:
      for h in range(1811,2515):
        l,hi=Q(h,50),Q(h+1,50)
        j=max([0]+[z for z,a in enumerate(lev) if a>=hi])
        cnt=[]
        for v in range(4):
            p=max([0]+[z for z,a in enumerate(floor[v//2]) if a>=hi])
            q=T[v,p]
            need(np.all(np.diff(q)>=0))
            y=np.bincount(q,weights=None,minlength=4001)
            pos=np.cumsum(y)
            ca=A[p,v]
            need(np.min(ca)>=0 and np.max(ca)<=10**12)
            val=np.diff((np.r_[0,ca][pos]+9999)//10000,prepend=0)
            need(val.min()>=0 and val.sum()==S)
            cnt.append(val)
        payload=[np.array(cnt,dtype=np.int64).ravel()]
        for i in range(2):
            r=price(hi,i)[0]
            y=price(l,i)[1]
            ut=price(l,i,True)[0]
            k=min(149,h//5-360)
            x=Q(360+k,10)
            need(x<=l<hi<=x+Q(1,10))
            w=rnd((l**8-x**8)/((x+Q(1,10))**8-x**8)*S)
            g=[]
            for e in [0,1]:
                v=2*i+e
                cash=r*X//200+e*y
                ca=h_interp(c[4*k+v],cash)
                cb=h_interp(c[4*k+4+v],cash)
                need(ca.max()<5*S and cb.max()<5*S)
                g.append(((S-w)*ca+w*cb)//S)
            u=caps[2*i,j]
            delta=rnd([Q('.04940'),Q('.03902')][i]*Q(floor_root((l/36)**9),S)*S)
            payload.extend([[h,i,r,y,ut,delta,rnd(H(hi,i)*10**10,True)],*g,u])
        np.concatenate(payload).astype('=i8').tofile(f)
if __name__=='__main__':save()
