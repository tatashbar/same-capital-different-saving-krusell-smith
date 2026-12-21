"""Evaluate a rational version of the band forecast. Usage: python3 predict.py 40 G"""
import csv,sys
from pathlib import Path
from polynomial import V
from common import Q,F,need
def dec(x,direction=0,digits=8):
    den=10**digits
    a=x*den
    n=(a//1 if direction<0 else -(-a//1) if direction>0 else round(a))
    return f"{n//den}.{n%den:0{digits}d}"
def bounds(k,i,row):
    a,b,*jumps=map(int,row)
    l,h=Q(a,50),Q(b,50)
    need(l<=k<=h)
    def endpoint(x):
        return F(x,i,False)-V(x,i)-Q('0.0000001')
    L=((h-k)*endpoint(l)+(k-l)*endpoint(h))/(h-l)
    U=k+Q(jumps[i],10**6)
    q=2*L*U/(L+U)
    error=(U-L)/(U+L)
    need(0<L<=q<=U and 0<=error<=Q('0.004383'))
    return L,U,q,error
def read():
    with Path(__file__).with_name('forecast.csv').open() as f:
        s=csv.reader(f); next(s)
        return list(s)
def predict(k,i):
    if not Q('36.23')<k<=Q('50.9') or i not in (0,1):
        raise ValueError("Use 36.23 < K <= 50.9 and regime B or G.")
    row=read()[min(k*50//1,2544)-1800]
    return bounds(k,i,row)
if __name__=='__main__':
    if sys.argv[1:]==['--check']:
        rows=read()
        need(len(rows)==745)
        for n,row in enumerate(rows):
            for i in (0,1):
                for v in range(3): bounds(Q(3600+2*n+v,100),i,row)
        print('All 745 cells passed both endpoint and midpoint checks in both regimes.')
    elif len(sys.argv)==3 and sys.argv[2].upper() in ('B','G'):
        k=Q(sys.argv[1]);regime=sys.argv[2].upper()
        l,h,q,e=predict(k,int(regime=='G'))
        print('Conditional on this input occurring in the stationary model')
        print('Regime',regime,'and current capital',k)
        print('Next capital in',dec(l,-1),'to',dec(h,1))
        print('Forecast',dec(q),'(display rounded)')
        print('Exact forecast',q)
        print('Relative error ceiling in percent',dec(100*e,1))
    else:
        sys.exit('Use python3 predict.py 40 G or python3 predict.py --check')
