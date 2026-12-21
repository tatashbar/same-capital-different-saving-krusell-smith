from tilt import table as readbonus,lookup
from band import *
def gain_profiles():
    c=readbonus()
    assert Q('.94')**120< Q('0.0006')
    X=np.arange(4001,dtype=np.int64)
    with open('bonuses.bin','wb') as f:
      for h in range(1811,2515):
        l,hi=Q(h,50),Q(h+1,50)
        for i in range(2):
            r=price(hi,i)[0]
            y=price(l,i)[1]
            k=min(149,h//5-360)
            x=Q(360+k,10)
            need(x<=l<hi<=x+Q(1,10))
            w=rnd((l**8-x**8)/((x+Q(1,10))**8-x**8)*S)
            for e in [0,1]:
                v=2*i+e
                cash=r*X//200+e*y
                ca=lookup(c[4*k+v],cash)
                cb=lookup(c[4*k+4+v],cash)
                need(ca.max()<6*S and cb.max()<6*S)
                res=((S-w)*ca+w*cb)//S
                res.T.astype('=i8').tofile(f)
if __name__=='__main__':gain_profiles()
