from fractions import Fraction as F
from sys import argv
S=10**8;D=4
def allmax(A):
 return [max(abs(a) for a in u)for u in zip(*A)]
def run(prior,grid,pot):
 f=open(prior); g=open(grid)
 for h in range(1811,2100):
  for i in range(2):
    lo,L1,hi,H1=map(int,g.readline().split());b=hi-lo
    assert F('.94')<=F(50*b,S)<=F('1.01') and 50*(H1-L1)==S
    for t,aa,bb in ((h,lo,L1),(h+1,hi,H1)):
     assert 36*S<=aa<=bb<=44*S and max(abs(50*aa-t*S),abs(50*bb-t*S))<=50*S
    hh,ii,r,y,l,z=map(int,f.readline().split())
    assert (hh,ii)==(h,i)
    assert F(r,S)<=F('1.015') and F(l,S)>=F('1.003') and F(y,S)<=F(3)
    for e in range(2):
     z0=list(map(int,f.readline().split()))
     n=200*D+1;G=z0[:n];A=z0[n:]
     if h==1811 and i==0 and e==0:
      low=[[10**20]*n,[10**20]*n];cap=[[-1]*n,[-1]*n];cmin=[[10**20]*n,[10**20]*n];cmax=[[-1]*n,[-1]*n]
     assert len(G)==len(A)==n
     for t,(a,c) in enumerate(zip(A,G)):
      low[e][t]=min(low[e][t],a); cap[e][t]=max(cap[e][t],c)
      cmin[e][t]=min(cmin[e][t],t*l+D*(z*e-c))
      cmax[e][t]=max(cmax[e][t],t*r+D*(y*e-a))

 P=[list(map(int,line.split())) for line in open(pot)]
 U=[[F(x,S)for x in row[4::5]]+[F(0)]*(3-len(row[4::5])) for row in P]
 M=F(0);G=F(0)
 for e in range(2):
  for t in range(200*D):
    A=U[t//D:(t+1+D-1)//D+1]
    B=U[low[e][t]//S:(cap[e][t+1]+S-1)//S+1]
    r=F('1.015'); u=F('.0008');v=F('.000037'); x=F(t+1,D)
    q1=F('.06')
    a0,a1,a2=allmax(A)
    b0,b1,b2=allmax(B)
    d0,d1,d2=allmax([[a-b for a,b in zip(l,m)]for l in A for m in B])
    U0=a0+4*a1+16*a2; U1=a1+8*a2
    N=F('.008')*U0+F('1.011')*(d0+4*d1+16*d2+b1+8*b2)
    N1=u*U0+F('.008')*U1+F('1.011')*(d1+8*d2+q1*(b1+8*b2)+2*b2)
    N2=v*U0+2*u*U1+r*2*a2
    c=[F(min(k[t:t+2]),D*S)for k in cmin]
    C=[F(max(k[t:t+2]),D*S)for k in cmax]
    assert c[0]>=0 and (t==0 or c[0]>0) and c[1]>0
    v1=u*x;v2=v*x
    w1=max(F('.030'),v1);w2=max(F('.00055'),v2)
    if not e and not t:
     assert not N+N1+N2
     m=c[1]
    else:m=c[e]
    H=N2/m+(2*N1*w1+N*w2)/(m*m)+2*N*w1**2/m**3+F('.025')*w2
    if H>M:M=H
    if e or t>=200*D:continue
    for p in [F('0.6'),F(2,45),F(1,4),F(1,60),F(3,4),F(7,96),F(1,3),F(1,36)]:
     q=1-p;z=q*c[0]+p*c[1]
     E=p*v2+max(q*v2,(1/q-q)*F(".00055"))+2*p*q*min((v1*max(C[1]-c[0],C[0]-c[1])+F(".03")*C[0])**2/z**3,max(v1/p,w1/q)**2/z)
     if E>G:G=E
 assert M<F('.046') and G<F('.009')
 print('Verified curvature bounds in millionths',int(M*10**6)+1,int(G*10**6)+1)
if __name__=='__main__':run(*argv[1:])
