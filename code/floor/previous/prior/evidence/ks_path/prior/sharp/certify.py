from build import *
def margin(name,v):
    print(name,'margin in billionths rounded down',v*10**9//1,flush=True)
    need(v>0)
def cap(k,c):
    for i in range(2):
        rhs=sum(Q(7 if j==i else 1,8)*(Q('.64')*output_bounds(k,j)[1]+c[j])/xx(price(k,j)[0]) for j in range(2))
        margin('Payroll at '+str(k)+' regime '+str(i),c[i]-rhs)
m,a,b,top,g=map(Q,['36.23','43.30','43.33','43.47','43.25'])
cap(b,[320,Q('318.577')])
cap(top,[324,Q('322.55')])
margin('Budget residual',Q('3.34')-(324+3+Q('2.76'))/99)
lev,low,U=build()
need(lev[-1]==a)
L=low[-1]
def lower(k,i):
    r,y=price(k,i)
    return k*xx(r)/100+[Q('.9'),Q('.96')][i]*xx(low[0][2*i+1].down(y))
margin('Bad predecessor',b-F(Q('42.2'),0,True)+lower(36,0))
r=[price(top,i)[0] for i in range(2)]
R=[price(a,i,True)[0] for i in range(2)]
y=[price(a,i)[1] for i in range(2)]
Y=[price(top,i,True)[1] for i in range(2)]
def box(l,h):
 return [(xx(L[v].down(l*r[v//2]//1000+y[v//2]*(v%2)))/(beta*xx(R[v//2])),xx(U[v].upper((h*R[v//2]+999)//1000+Y[v//2]*(v%2)))/(beta*xx(r[v//2]))) for v in range(4)]
def grid():
 return list(range(0,1000,10))+list(range(1000,5000,25))+list(range(5000,20000,100))+list(range(20000,100000,500))+list(range(100000,160001,1000))
edges=grid()
loss=[[],[]]
for t,h in zip(edges,edges[1:]+[None]):
    boxes=box(t,h) if h else [(x,Q(160,99)+Q('3.34')) for x,_ in box(t,t)]
    need(all(0<=x<=y for x,y in boxes))
    vs=list(product(*boxes))
    for j in (0,1):
        row=P[2+j]
        def D(v):
            return sum(p*x for p,x in zip(row,v))-(1/sum(p/x for p,x in zip(row,v)) if min(v)>0 else Q(0))
        loss[j].append(max(rnd(D(v)*10**9,True) for v in vs))
for row in loss:
    for i in range(len(row)-2,-1,-1):row[i]=max(row[i],row[i+1])
mass=list(map(Q,['.1','.9','.04','.96']))
rev=[[mass[i]*P[i][j]/mass[j]*8/(7 if i//2==j//2 else 1) for i in range(4)] for j in range(4)]
need(all(row[k]+row[k+1]==1 for row in rev for k in (0,2)))
N=1200
Z=10**12
moves=[]
for v in range(4):
    vals=[]
    for k in range(N+1):
        X=min(r)*k//100+(v%2)*price(m,v//2)[1]
        vals.append(min(N,(X-U[v].upper(X))//(S//100)))
    need(vals==sorted(vals) and vals[0]>=0)
    moves.append(vals)
look=[[bisect_right(v,x) for x in range(N+1)] for v in moves]
F0=[[Z]*(N+1) for j in range(4)]
for _ in range(100):
    T=[]
    for v in range(4):
        p=[0]+F0[v]
        T.append([p[k] for k in look[v]])
    def mix(j,v):
        h=rev[j][v]
        u,w=h.numerator,h.denominator
        return [(u*x+(w-u)*y+w-1)//w for x,y in zip(T[v],T[v+1])]
    F0=[list(map(max,mix(j,0),mix(j,2))) for j in range(4)]
    need(all(row==sorted(row) and row[-1]==Z for row in F0))
total=Q(0)
for j in (2,3):
    v=F0[j]
    d=Q(sum((p-q)*loss[j-2][bisect_right(edges,k*10)-1] for k,p,q in zip(moves[j],v,[0]+v)),Z*10**9)
    print('loss ceiling in millionths',j,rnd(d*10**6,True))
    total+=mass[j]*d
margin('Loss below .04',Q('.04')-total)
C=sum(Q(1 if j==0 else 7,8)*(F(b,j,0)-b)/(beta*xx(price(b,j,True)[0])) for j in range(2))
margin('Maximum stock contradiction',C-Q('.04')-F(g,1,1)+b)
