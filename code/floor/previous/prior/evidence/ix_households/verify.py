from pathlib import Path
import sys
root=Path(__file__).resolve().parent.parent/'ks_path'
sys.path.insert(0,str(root/'forecast'))
from build import *
H=Q('50.9')
lo=Q(36)
def curves():
    with TemporaryDirectory(dir='.') as work:
        def make(name,inp):
            ex=f'{work}/{name}'
            path=root/('forecast' if name=='floor' else 'price')/(name+'.cpp')
            run(['g++','-std=c++17','-O3','-fsanitize=undefined','-fno-sanitize-recover=all',str(path),'-o',ex],check=True)
            return run([ex],input=' '.join(map(str,inp))+'\n',text=True,stdout=-1,check=True).stdout.splitlines()
        grid=[S*i//1000 for i in range(1,30)]
        while grid[-1]<200*S:grid.append(round(grid[-1]*Q('1.035')))
        inp=[1,len(grid),1250,*grid,0,0,*[price(lo,i,True)[0] for i in range(2)],*[price(lo,i)[1] for i in range(2)]]
        def parse(s):
            v=iter(map(int,s.split()))
            w=Line(list(zip(v,v)));w.lowercheck();return w
        low=list(map(parse,make('floor',inp)))
        grid=[i*S//500 for i in range(3001)]+[i*S//100 for i in range(601,2001)]+[i*S//10 for i in range(201,1001)]+[i*S//5 for i in range(501,1201)]
        inp=[len(grid),*[price(H,i)[0] for i in range(2)],*[price(H,i,True)[1] for i in range(2)],*grid]
        rows=make('upper',inp)
        cols=list(zip(*[list(map(int,l.split())) for l in rows[1:]]))
        return low,[Line([(x+y,y) for x,y in zip(cols[0],row)]) for row in cols[1:]]
low,up=curves()
for i in (0,1):
    r=price(H,i)[0]
    R=price(lo,i,True)[0]
    y=price(H,i,True)[1]
    need(r>S and R<ix(Q('1.014')) and price(lo,i)[1]>ix(Q('2.549')) and y<ix(Q('2.9')))
    M=max(up[2*i+1].upper((R*(a+1)+99)//100+y)-low[2*i].down(r*a//100) for a in range(20000))
    print("asset <= 200, regime",i,"spread ceiling in units 1e-8",M)
    need(M<ix(Q('2.37')))
    need(y-M>0)
m=(Q(1,10),Q(1,25))
lam=[]
for i in range(2):
    row=[]
    for j in range(2):
        tr=Q(7 if i==j else 1,8)
        p,q=(P[2*i+e][2*j]/tr for e in range(2))
        need(m[i]*p+(1-m[i])*q==m[j])
        reverse=m[i]*p/m[j]-m[i]*(1-p)/(1-m[j])
        need(0<reverse<=Q('.75') and reverse*Q('1.004')<Q('.76'))
        row.append(p-q)
    lam.append(row)
a=[Q(200)]
for t in range(16):a.append(Q('.959')*a[-1]-Q('6.3'))
need(a[-1]>27)
D=[Q(1100)/a[-1]]*2
for aa in a[:-1][::-1]:
    D=[Q('2.9')/aa+(1+Q('2.9')/aa)*max(x*y for x,y in zip(p,D)) for p in lam]
need(max(D)<Q('.05') and max(D)*(Q('.031')*200+Q('6.3'))<Q('.625'))
print("asset >= 200, max ratio excess times 1e8, rounded up",rnd(max(D)*S,True))
need(Q('2.549')-Q('2.37')>Q('.17'))
scale=Q('.37')
margin=Q(1)
for n in range(3600,5090):
    l,t=Q(n,100),Q(n+1,100)
    w=output_bounds(l/36,0)[0]/A[0]
    den=b*F(t,1,1)+u[1]-Q('.48')*Q('.0387')*w
    need(den>0)
    margin=min(margin,w**2/den-scale)
need(margin>0)
print('scale margin, billionths down',rnd(margin*10**9))
h=(610000,528500) # billionths
for i in range(2):
    J=0
    for j,D0 in enumerate([Q('.0488'),Q('.0387')]):
        tr=Q(7 if i==j else 1,8)
        p,q=(P[2*i+e][2*j]/tr for e in range(2))
        v0,v1=p*(1-p),q*(1-q)
        need(v0>v1)
        v=m[i]*v0+(1-m[i])*v1
        nudge=(m[i]*v0*(2*p-1)+(1-m[i])*v1*(2*q-1))/v
        need(nudge<=-Q('.48'))
        loss=rnd(scale*D0**2*v*10**9)
        print(i,j,"conditional loss floor in billionths",loss)
        val=h[j]+loss-Q('.057')*h[i]
        need(val>0)
        J+=tr*Q('1.004')/val
    need(1/J>h[i])
    print(i,"bias test margin in billionths down",rnd(1/J-h[i]))
need(sum(h)==1138500 and sum(x*x for x in h)>2*570700**2)
