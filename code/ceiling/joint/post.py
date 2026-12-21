from itertools import product
from fractions import Fraction as F
from pathlib import Path
def checkloss(path,threshold=F('.09')):
 a=b=F(0); lines=[(a,b)]
 for _ in range(13):
    a,b=F('.8')*F('1.02762')*(1+a),F('.8')*(F('.03853')*(1+a)+b)
    lines.append((a,b))
 l=max(a*threshold-b for a,b in lines)
 M=threshold+l
 low=F(1)
 for r in open(path):
    h,i,j,t,v,g=map(int,r.split())
    if h<2100:
       E=F( [[54826,18563],[63790,19292]][i][j],10**9)
       assert min(g,t)>=0
       low=min(low,E-F(t,1000)*threshold-(v+g*M)/10**10)
 assert low>0
 print('Loss-floor clearance at .09 in 1e-10 units',low*10**10//1)
def main():
 raw=[list(map(int,t.split())) for t in open('joint.raw')]
 keys=product(range(1811,2100),(-10,-5,0,5,10,25),range(1,9),range(2))
 width=0
 with open('upper.txt','w') as out:
    for r,(h,t,u,i) in zip(raw,keys,strict=True):
       assert len(r)==8 and r[:4]==[h,i,t,u]
       w=max(r[4:])-min(r[4:])
       assert w<10**8
       width=max(w,width)
       print(*r[:4],*[a+250+23000+4500*u for a in r[4:]],file=out)
 blocks=0
 for row in open("grid.dat"):
    a,b,c,d=map(int,row.split())
    assert min(b-a,d-c)>16*10**6
    blocks+=1
 assert blocks==1408
 print('Joint bounds',len(raw),'corners',len(raw)*4,'largest range in 1e-10 units',width)
 checkloss("gain_loss.txt")
if __name__=='__main__': main()
