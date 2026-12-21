from common import *
import subprocess
from pathlib import Path
knots=[Q(s) for s in '42 43 44 46 49 55 65 85 115 120'.split()]
def grid():
    lev=knots[:-1].copy()+[Q("36.23")+Q(i,20) for i in range(116)]
    for a,b,c in [(42,55,5),(55,85,2),(85,120,1)]:
        lev.extend(a+Q(i)/c for i in range(int((b-a)*c)))
    return sorted(set(lev))
def make():
    lev=grid()
    a=[S*i//1000 for i in range(1,30)]+[round(S*Q('.030')*Q('1.045')**i) for i in range(320)]
    with open('high.in','w') as f:
        print(len(lev),len(a),1050,file=f)
        print(*a,file=f)
        for k in lev:
            js=[max(0,bisect_right(lev,Q('.95475')*F(k,j,0)-Q(['.9375','.9485'][j]))-1) for j in range(2)]
            print(*js,*[price(k,j,True)[0] for j in range(2)],*[price(k,j)[1] for j in range(2)],file=f)
    with open('high.in') as f,open('high.out','w') as out:subprocess.run(['./lower'],stdin=f,stdout=out,check=True)
def savings():
    lines=Path('high.out').read_text().splitlines()
    lev=grid()
    need(len(lines)==4*len(lev))
    for a,b in zip(knots,knots[1:]):
        k=lev.index(a)
        r=price(a,0,True)[0];w=price(b*Q("1.0024"),0,True)[1]
        need(99*r<100*S)
        s=[]
        for e in (0,1):
            v=list(map(int,lines[4*k+e].split()));X,Y=v[::2],v[1::2]
            row=[]
            for i in range(1601):
                x=(r*i+7)//8+w*e
                t=bisect_right(X,x)-1
                c=Y[t]+((x-X[t])//100 if t==len(X)-1 else (Y[t+1]-Y[t])*(x-X[t])//(X[t+1]-X[t]))
                row.append(x-c)
            need(all(0<=v-u<=S//8 for u,v in zip(row,row[1:])))
            s.append(row)
        yield a,s
def verify():
    cf=Path('freecoef').read_text().splitlines()
    need(len(cf)==len(knots)-1)
    T=[[Q(3,5),Q(2,5)],[Q(2,45),Q(43,45)]]
    for n,(k,s) in enumerate(savings()):
        B,l,r,w=[Q(int(x),10**6) for x in cf[n].split()]
        need(min(B,l,r,w)>=0)
        def V(j,x):return B*x*x+(l,r)[j]*x+w*j
        best=Q(0)
        for i in range(2):
            for t,u in enumerate(s[i]):
                a=Q(t,8);y=Q(u,S)
                v=a+sum(T[i][j]*V(j,y) for j in range(2))-V(i,a)+B/256
                best=max(best,v)
            need(1+2*B*(Q(s[i][-1],S)-200)+sum(T[i][j]*(l,r)[j] for j in range(2))-(l,r)[i]<0)
        print('Unrestricted floor bad-run band',n,'drift upper millionths',rnd(best*10**6,True))
        need(best<42)
if __name__=='__main__':
    make()
    verify()
