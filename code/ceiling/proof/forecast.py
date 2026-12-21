"""Convenience implementation in double precision. The proof uses exact input integers."""
from pathlib import Path
from math import exp, floor
HCOEF = (
    (3086039386405, 386476108944, -11665537651, 1115200847, -136638177, 19624045, -2806123),
    (3108067579326, 387250267245, -11725861499, 1122473200, -137471681, 19862327, -2990069),
)
GCOEF = [list(map(int,r.split())) for r in Path(__file__).with_name('adjusted.txt').read_text().splitlines()[13:15]]
def forecast(k, regime):
    """Return the fitted and adjusted forecasts of next capital for current regime B or G."""
    if not 36.23 < k <= 50.3 or regime not in ('B','G'):
        raise ValueError('Use 36.23 < K <= 50.30 and B or G.')
    j = int(regime == 'G')
    fitted = k*((36.61,42.46)[j]/k)**(.035,.037)[j]
    df = (len(GCOEF[j])-3)//15
    m = floor(df*(k-36))
    t = df*(k-36)-m
    a = 1-t
    w = (a**3,4-6*t*t+3*t**3,4-6*a*a+3*a**3,t**3)
    g = sum(GCOEF[j][m+r]*w[r] for r in range(4))/60_000_000
    h = sum(c*((k-45)/9)**i for i,c in enumerate(HCOEF[j]))/10**12
    p = .975*k + (.99,1.01)[j]*k**.36*(1,16/15)[j]**.64 - h
    return fitted, p*exp(g/1000)

if __name__ == '__main__':
    print('capital regime fitted adjusted')
    for k in (36.24,40,42,45,50.30):
        for j in 'BG':
            a,b=forecast(k,j)
            print(f'{k:.2f} {j} {a:.8f} {b:.8f}')
