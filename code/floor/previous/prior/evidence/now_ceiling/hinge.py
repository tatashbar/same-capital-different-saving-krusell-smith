import sys
sys.path.insert(0,'../mid_ratio')
import check as p
from check import Q,need,S,G,cv,Pol,pp,high,lo,arr,test,center,max1
data=[(h,j,Q(z,10**10)) for h,j,z in (map(int,row.split()) for row in open('../mid_mean/alt/out'))]
need(len(data)==1468)
X,U=Pol({(1,0):Q(1)}),Pol({(0,1):Q(1)})
Y=X+U/9
def polynomials(i,V,L,K,w,goal,label):
    x=Q('3.76')+Q('.18')*X;u=Q('.02')*U
    A=[Q('.99'),p.sec(Q('1.01')**25*Q(16,15)**16,25)][i]
    z=-Q('.64')*Q('3.76')
    s0=Q(lo(S*A*sum(z**k/p.factorial(k) for k in range(41))),S)
    s=s0*p.exp(-Q('.1152')*X,11)
    R=Q('.99')*(Q('.975')+Q('.36')*s)
    N=Q('.975')+s
    f=p.exp(u,9); g=p.exp(-u,9)
    t=p.logmid([Q('36.61'),Q('42.46')][i])
    e=u-([Q('.035'),Q('.037')][i]*(t-x) if label=='fit' else 0)
    D=10**6*e*e-Q(goal)
    D+=pp(Y,[Q(7*a+b,8) for a,b in zip(V[i],V[1-i])])-pp(X,V[i])
    d=R*D+(N-f)*pp(X,L)-R*(N*g-1)*pp(Y,L)
    def hinge(x):return Q('.065')-Q('.0045')*x
    c=(N-f-R*hinge(X))*pp(X,K)
    h=-R*(N*g-1-hinge(Y))*pp(Y,K)
    return [[arr(d+a*c+b*h) for b in [0,1]] for a in [0,1]],R
def one(f,x,y,u,v):
    z=[center(t,x,y) for t in f]
    z=[center(t,u,v) for t in zip(*z)]
    m0=[sum(row) for row in zip(*z)]
    m1=[sum(row[::2])-sum(row[1::2]) for row in zip(*z)]
    rem=sum(j*(j-1)*sum(map(abs,row))//2 for j,row in enumerate(z))
    return max(max1(m0),max1(m1))+rem
nodes=[0]*32
def test_pair(f,x,y,u,v,depth=0):
    nodes[depth]+=1
    a=one(f[0],x,y,u,v)
    if a<=-10**13:return a
    b=one(f[1],x,y,u,v)
    m=min(a,b)
    if m<=-10**13 or depth>=21:return m
    if (v-u)*5>y-x:
        h=(u+v)//2
        return max(test_pair(f,x,y,u,h,depth+1),test_pair(f,x,y,h,v,depth+1))
    h=(x+y)//2
    return max(test_pair(f,x,h,u,v,depth+1),test_pair(f,h,y,u,v,depth+1))
def run(name,goal,label='fit'):
    txt=open(name+'.txt').read().splitlines()
    w=Q(int(txt[0]),10**6);need(0<w<500)
    V=[list(Q(int(z),10**6) for z in l.split()) for l in txt[1:]]
    K=V.pop();L=V.pop()
    need(len(V)==2 and len(L)==len(K)==len(V[0])==len(V[1])==9)
    need(all(sum(map(abs,z))<10**7 for z in V+[L,K]))
    for vec in (L,K):
        z=[lo(-S*t) for t in vec]
        n=5000
        e=max(max1(center(z,k*(G//n),(k+1)*(G//n))) for k in range(-n,n))
        print('min',-e,flush=True)
        need(e<-S//100)
    fs=[polynomials(i,V,L,K,w,goal,label) for i in [0,1]]
    mx=-100*S
    for m,(i,x,y,u,v) in enumerate(p.bands()):
        h,j,d=data[m]
        need(i==j==m%2 and h==1811+m//2 and abs(d)<1)
        for pair in fs[i][0]:
            a=[]
            for poly in pair:
                top=poly[0].copy()
                for (deg,s),z in fs[i][1].items():
                    need(s==0)
                    top[deg]+=lo(S*w*d*z)
                a.append([top]+poly[1:])
            b=test_pair(a,x,y,u,v)
            mx=max(mx,b)
            if mx>=-10**13:
                print('fail',m,mx,nodes,flush=True)
                return False
    print(name,goal,'max',high(Q(mx*10**9,S)),'nodes',nodes,flush=True)
    need(mx < -10**13)
    return True
if __name__=='__main__':
 need(run('kink',Q('7.8')))
