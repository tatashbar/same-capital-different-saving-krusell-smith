from kernel import *
def counter(lev,low,upp):
    k=Q(39);l=7*k/9
    r,y=[xx(n) for n in price(k,0)]
    R,Y=[xx(n) for n in price(k,0,1)]
    floors=low[lev.index(k)]
    eta=Q(1,10**12)
    a=l+(k-l)/eta
    T=400
    need(min(pp(k,0),k)>36 and F(k,0,True)<45)
    need(max(price(120,j,True)[1] for j in [0,1])<6*S)
    kap=(1-beta)/(1-beta**T)
    pv=6*sum(d**(-t) for t in range(1,T))
    x=r*a+y
    rich=(1-kap)*x-kap*pv
    lower=[xx(floors[e].down(ix(r*l+e*y))) for e in (0,1)]
    sU=R*l-lower[0];sE=R*l+Y-lower[1]
    gap=Q('.7')*eta*rich-(Q('.17')+Q('.7')*eta)*sE-Q('.03')*sU
    print('Top violation, lower consumption ordinary U E',*[dec(x,7) for x in lower])
    print('Upper saving ordinary U E',dec(sU,7,1),dec(sE,7,1),'rich mass saving >=',dec(eta*rich,7),'surplus >=',dec(gap,7))
    need(gap>0)
    ta=k/20
    poor=R*ta-xx(floors[0].down(ix(r*ta)))
    print('Poor U saving <=',dec(poor,7,1),'threshold >=',dec(pp(k,0)/20,7))
    need(poor<pp(k,0)/20)
    print('Conditional employment floors')
    w=min(price(36,i)[1] for i in [0,1])
    rho=min(price(120,i)[0] for i in [0,1])
    aa=0
    masses=[(Q('.1'),Q('.9')),(Q('.04'),Q('.96'))]
    probs=[min(masses[i][1]*P[2*i+1][2*j+e]/(masses[j][e]*Q(7 if i==j else 1,8)) for i in range(2) for j in range(2)) for e in range(2)]
    print(probs)
    ss=Q(0); past=0
    for t in range(1,11):
        x=rho*aa//S+w
        aa=min(x-upp[e].upper(x) for e in (1,3))
        nu=min(sum(u*y for u,y in zip(v,probs)) for v in masses)*probs[1]**(t-1)
        ss+=xx(aa-past)*max(nu-Q('.1'),0)
        print(t,dec(xx(aa),7),dec(nu,7),dec(1-ss/120,7,1))
        need(aa>=past)
        past=aa
def levels(kind,k):
    if kind=='all':return [0]*100
    q={'broad':[(0,0),(5,5),(10,10),(25,25),(50,50),(75,75)],'strong':[(0,0),(1,5),(5,15),(10,25),(25,40),(50,65),(75,85)]}
    return [ix(max(Q(m,100)*k for j,m in q[kind] if l>=j)) for l in range(100)]
def step(lev,low,upp,l,h,Z,D,i):
    need(len(Z)==100 and sorted(Z)==Z and l>=36*S and h<=120*S and l<=h)
    L,H=xx(l),xx(h)
    r=price(H,i)[0]
    R=price(L,i,1)[0]
    y=price(L,i)[1]
    Y=price(H,i,1)[1]
    u=(10,4)[i]
    F0,F1=low[bisect_right(lev,L)-1][2*i:2*i+2]
    vals={}
    for a in set(Z+[10*D]):
        x=Q(r*a,S)
        vals[a]=F0.low(x)-x/100,F1.low(x+y)-x/100
    from collections import Counter
    counts=Counter(Z)
    offsets=[vals[x][1]-vals[x][0] for x in [Z[0],Z[4],Z[9],Z[24],Z[49],Z[74],Z[89],Z[-1],10*D]]
    def lowerC(delta):
        def hv(a):return min(vals[a][0]+delta,vals[a][1])
        baseline=(sum(n*hv(a) for a,n in counts.items())-u*delta)/100
        top=10*D;z=Z[89]
        if top>z:
            rem=max(0,l-D-Q(sum(Z[:90]),100))
            baseline+=rem*(hv(top)-hv(z))/(top-z)
        return baseline
    residual=max(lowerC(s) for s in set(offsets))
    ceiling=(beta*d*H+(1-Q('.01')*alpha)*output_bounds(H,i)[1])*S-residual
    nh=min(120*S,rnd(ceiling,1))
    nl=ix(pp(L,i))
    nD=min(nh,rnd(beta*R*D/S+Q(Y-F1.down(Y),10),1))
    out=[]
    def save(a,e):
        x=r*a//S+e*y
        return x-upp[2*i+e].upper(x)
    for j,a in enumerate(Z):
        out.append(max(min(save(a,0),save(a,1)),save(Z[j-u],1) if j>=u else 0))
    return nl,nh,out,nD
def future(lev,low,upp,kind,cap,k=Q(39),horizons=(1,2,4,8,12,20,40),initial=0):
    l=h=ix(k)
    need(l==k*S)
    Z=levels(kind,k)
    D=(l*3+9)//10 if cap else l
    for t in range(1,max(horizons)+1):
        options=[initial] if t==1 else [0,1]
        v=[step(lev,low,upp,l,h,Z,D,i) for i in options]
        l=min(p[0] for p in v);h=max(p[1] for p in v)
        Z=list(map(min,zip(*[p[2] for p in v])))
        D=max(p[3] for p in v)
        need(36*S<=l<=h<=120*S and min(Z)>=0 and sorted(Z)==Z)
        if t in horizons:yield t,l,h
def run(tables):
    counter(*tables)
    import csv
    with open('certified.csv','w') as f:
        c=csv.writer(f)
        c.writerow(['K','current_regime','lower_profile','top_cap','quarters','low_x1e8','high_x1e8','midpoint_x2e8','radius_x2e8','radius_pct_initial_rounded_up'])
        for k in (36,39,45):
            for i in (0,1):
                for kind,cap in product(('all','broad','strong'),(False,True)):
                    errors=[]
                    for t,l,h in future(*tables,kind,cap,Q(k),initial=i):
                        err=dec(50*xx(h-l)/k,4,1)
                        c.writerow([k,'BG'[i],kind,int(cap),t,l,h,l+h,h-l,err])
                        errors.append(err)
                    if k==39:print('BG'[i],kind,'cap' if cap else 'uncapped',*errors)
if __name__=='__main__':run(build())
