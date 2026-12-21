"""Directed shares in parts per million, conditional on the public history."""
from conditioned import *

def share_bounds(filename='forecast.csv',H=Q('50.9'),D=200):
    lev,moves,caps=determine(filename,H,D=D)
    c=conditional(lev,moves)
    from average import average
    average(lev,moves,c,filename)
    bounds=[(Q(int(a),50),Q(int(b),50),int(u),int(v)) for a,b,u,v in list(csv.reader(open(filename)))[1:]]
    print("Regime, cutoff, population ppm, wealth ppm, consumption ppm, unemployed CDF ppm, employed CDF ppm")
    for i in range(2):
        top={}
        slack=[]
        for k,(l,h) in enumerate(zip(lev[1:]+[m],lev)):
            r=Q(price(h,i)[0],S)
            amax=max((d,e)[i] for a,b,d,e in bounds if a<h and b>=l)
            C=output_bounds(l,i)[0]-h/40-Q(amax,10**6)
            need(C>0)
            slack.append(C)
            for b in (Q('.5'),1,2,3,4,5,6,7,8,9,10,11,12,13,15,18,20,25,30,35):
                n=min(int(D*b),20*D)
                need(int(D*b)==D*b)
                prob=[Q(int(c[k,v,n-1]),Z) if b<=20 else Q(1) for v in (2*i,2*i+1)]
                p=[prob[t]*mass[2*i+t] for t in (0,1)]
                M=sum(p)
                if b<18: M=min(M,(18+Q('37.1')-l)/(18-b))
                cons=[Q(int(caps[v,k,n]),S)*max(1,Q(b,20)) for v in (2*i,2*i+1)]
                A=b*M
                U=min(sum(x*y for x,y in zip(p,cons)),M*max(cons))
                R=(r*(l-A)+Q(price(l,i)[1],S)*(mass[2*i+1]-p[1]))/100
                need(M>=0 and l>A and R>0)
                out=[M,A/l,min(U/C,U/(U+R)),*prob]
                top[b]=[max(a,d) for a,d in zip(top.get(b,[Q(0)]*5),out)]
        for b,row in top.items():print('BG'[i],b,*[rnd(x*10**6,True) for x in row])
        print('BG'[i],'consumption lower bound in millionths:',rnd(min(slack)*10**6))
if __name__=='__main__':
    print('Prior increments and 50.9')
    share_bounds()
    print('Refined increments and 50.3')
    share_bounds('improved.csv',Q('50.3'))
